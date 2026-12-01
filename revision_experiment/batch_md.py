#!/usr/bin/env python3
"""Print or execute the finite prespecified GPU queue, one task per GPU."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import json
import os
from pathlib import Path
from queue import Queue, Empty
import shlex
import subprocess
from threading import Event
import time

from workflow import HERE, accepted_config_hashes, compatible_benchmarks, load_work, read_json, require, sha, timestamp, write_json


def dispatch(commands, gpus, runner=subprocess.run, deadline=None):
    """One sequential worker per GPU, shared finite queue, stop pending work on error."""
    pending, stop = Queue(), Event()
    for command in commands:
        pending.put(command)
    def worker(gpu):
        while not stop.is_set():
            if deadline is not None and time.time() >= deadline:
                stop.set()
                raise TimeoutError("Queue wall budget exhausted; pending jobs were not started")
            try:
                command = pending.get_nowait()
            except Empty:
                return
            try:
                print(f"APC_GPU={gpu} {shlex.join(command)}", flush=True)
                env = {**os.environ, "APC_GPU": str(gpu)}
                if deadline is not None:
                    env["APC_DEADLINE_UNIX"] = str(deadline)
                runner(command, check=True, env=env)
            except BaseException:
                stop.set()
                raise
            finally:
                pending.task_done()
    with ThreadPoolExecutor(max_workers=len(gpus)) as pool:
        futures = [pool.submit(worker, gpu) for gpu in gpus]
        for future in futures:
            future.result()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=("prepare", "benchmark", "run"))
    p.add_argument("--work", required=True)
    p.add_argument("--execute", action="store_true", help="Without this option, print commands only")
    p.add_argument("--gpus", default=os.environ.get("APC_GPU", "0"), help="One GPU, or comma-separated devices for production, e.g.0,1")
    p.add_argument("--max-wall-hours", type=float, help="Compute budget; cannot exceed the configured72h ceiling")
    a = p.parse_args()
    gpus = a.gpus.split(",")
    require(all(g.isdigit() for g in gpus) and len(set(gpus)) == len(gpus), "GPU indices must be distinct nonnegative integers")
    require(a.stage == "run" or len(gpus) == 1, "Preparation and technical checks run on one GPU at a time")
    work, cfg, manifest = load_work(a)
    accepted = accepted_config_hashes(work)
    benchmarks = compatible_benchmarks(work)
    plan = read_json(work / "plan.json")
    require(plan["config_sha256"] == manifest["config_sha256"], "Plan is stale")
    require(all(x["profile"] == "dbox" and not x["includes_V590M"] for x in plan["md"]), "Wrong scope in queue")
    seen, commands = set(), []
    for task in plan["md"]:
        key = (task["reference"], task["pair"])
        if a.stage in ("prepare", "benchmark"):
            if key in seen:
                continue
            seen.add(key)
            if a.stage == "prepare":
                dest = work / "md_prepared" / key[0] / key[1] / "prepared.json"
            else:
                previous = [r for r in benchmarks if (r["reference"], r["pair"]) == key]
                if any(r.get("minimization_max_iterations") == 1500 for r in previous):
                    print(json.dumps({"skipped_verified_benchmark": key}), flush=True)
                    continue
                dest = work / "md_runs" / key[0] / key[1] / "seed1101/benchmark-standard-min/run.json"
        else:
            dest = work / "md_runs" / key[0] / key[1] / f"seed{task['seed']}" / "production/run.json"
        if dest.exists():
            state = read_json(dest)
            if a.stage == "prepare" and state.get("config_sha256") in accepted:
                for name, hash_key in (("system.xml", "system_sha256"), ("solvated.pdb", "solvated_sha256"), ("solute.pdb", "solute_sha256"), ("atom_map.json", "atom_map_sha256")):
                    require(sha(dest.parent / name) == state[hash_key], f"Changed prepared file: {name}")
                print(json.dumps({"skipped_prepared": key}), flush=True)
                continue
            if a.stage == "run" and state.get("state") == "complete":
                require(state.get("config_sha256") == manifest["config_sha256"], "Completed run belongs to another protocol")
                print(json.dumps({"skipped_completed": str(dest)}), flush=True)
                continue
            raise ValueError(f"Incomplete or incompatible existing output: {dest}; inspect/resume explicitly")
        command = ["bash", str(HERE / "run_gpu.sh"), a.stage, "--work", str(work), "--reference", task["reference"], "--pair", task["pair"]]
        if a.stage == "run":
            command += ["--seed", str(task["seed"])]
        elif a.stage == "benchmark":
            command += ["--ns", "0.002", "--label", "benchmark-standard-min"]
        commands.append(command)
    if not a.execute:
        for command in commands:
            print(shlex.join(command), flush=True)
        return
    if not commands:
        print(json.dumps({"pending_tasks": 0, "state": "nothing_to_start"}), flush=True)
        return
    # One queue per workspace prevents two independent dispatchers duplicating jobs.
    with (work / ".queue.lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if a.stage == "run":
            from md_gpu import check_gpu
            for gpu in gpus:
                check_gpu(gpu)
            hours = cfg["md"]["queue_wall_hours"] if a.max_wall_hours is None else a.max_wall_hours
            require(0 < hours <= cfg["md"]["queue_wall_hours"], "Queue budget exceeds prespecified limit")
            deadline = time.time() + hours * 3600
            prior_path = work / "queue_status.json"
            prior = read_json(prior_path) if prior_path.exists() else None
            if prior and prior.get("config_sha256") == manifest["config_sha256"]:
                deadline = min(deadline, prior["deadline_unix"])
                require(deadline > time.time(), "Original wall budget expired; restarting cannot reset it")
            state = {"state": "running", "started_at": timestamp(), "deadline_unix": deadline, "max_wall_hours": hours, "config_sha256": manifest["config_sha256"], "gpus": gpus, "queued_tasks": len(commands), "production_ns": cfg["md"]["production_ns"]}
            state["first_started_at"] = prior.get("first_started_at", prior["started_at"]) if prior else state["started_at"]
            write_json(work / "queue_status.json", state)
            try:
                dispatch(commands, gpus, deadline=deadline)
                state.update(state="complete", finished_at=timestamp())
            except BaseException as exc:
                state.update(state="stopped", finished_at=timestamp(), error=str(exc))
                raise
            finally:
                write_json(work / "queue_status.json", state)
        else:
            dispatch(commands, gpus)


if __name__ == "__main__":
    main()
