#!/usr/bin/env python3
"""GPU local D-box sensitivity experiment, not an affinity or ZBR experiment."""
from __future__ import annotations

import argparse
import csv
import importlib.metadata
import json
import math
import os
from pathlib import Path
import random
import subprocess
import sys
import time

import numpy as np

from workflow import AA1, AA3, PAIRS, accepted_config_hashes, compatible_benchmarks, closest_image, code_fingerprint, kabsch, load_work, planned_input, read_json, require, sha, timestamp, variants, write_csv, write_json


class BudgetExpired(RuntimeError):
    pass


def check_budget():
    deadline = os.environ.get("APC_DEADLINE_UNIX")
    if deadline and time.time() >= float(deadline):
        raise BudgetExpired("Prespecified compute wall budget exhausted; checkpoint retained, pending jobs must stop")


def check_gpu(index):
    r = subprocess.run(["nvidia-smi", f"--id={index}", "--query-gpu=name,memory.used,utilization.gpu", "--format=csv,noheader,nounits"], capture_output=True, text=True, check=True)
    name, used, utilization = [x.strip() for x in r.stdout.strip().split(",")]
    require(float(used) < 1024 and float(utilization) < 20, f"GPU {index} is occupied ({used} MiB, {utilization}%); no job was stopped")
    return {"physical_index": index, "name": name, "initial_memory_used_MiB": float(used), "initial_utilization_percent": float(utilization)}


def gpu_snapshot(index):
    fields = ("temperature.gpu", "clocks.current.sm", "power.draw", "memory.used", "utilization.gpu")
    result = subprocess.run(["nvidia-smi", f"--id={index}", "--query-gpu=" + ",".join(fields), "--format=csv,noheader,nounits"], capture_output=True, text=True)
    try:
        require(result.returncode == 0, "No GPU telemetry")
        values = [float(x.strip()) for x in result.stdout.strip().split(",")]
        require(len(values) == len(fields), "Incomplete GPU telemetry")
        return dict(zip(("gpu_temperature_C", "gpu_sm_clock_MHz", "gpu_power_W", "gpu_memory_used_MiB", "gpu_utilization_percent"), values))
    except ValueError:
        return None


def set_native_ids(topology, config):
    """Restore stable native mapping after PDBFixer adds terminal caps."""
    chains = list(topology.chains())
    require(len(chains) == 2, "Solute must have exactly A and B chains")
    peptide = list(chains[0].residues())
    lo, hi = config["md"]["emi2_native_range"]
    require([r.name for r in peptide][0] == "ACE" and peptide[-1].name == "NME", "Peptide must have both neutral caps")
    require(len(peptide) == hi - lo + 3, "Unexpected capped peptide length")
    chains[0].id, chains[1].id = "A", "B"
    for i, r in enumerate(peptide):
        r.id = str(lo - 1 + i)
    receptor = list(chains[1].residues())
    b_lo, b_hi = config["md"]["cdc20_native_range"]
    require(receptor[0].name == "ACE", "Truncated Cdc20 needs neutral N cap")
    require(len(receptor) == b_hi - b_lo + 2, "Unexpected Cdc20 domain length")
    for i, r in enumerate(receptor):
        r.id = str(b_lo - 1 + i)


def topology_sequence(topology, chain):
    return "".join(AA1[r.name] for c in topology.chains() if c.id == chain for r in c.residues() if r.name in AA1)


def prepare(args):
    import openmm as mm
    from openmm import app, unit
    from pdbfixer import PDBFixer
    work, config, manifest = load_work(args)
    cfg = config["md"]
    ref = next(r for r in manifest["references"] if r["id"] == args.reference)
    require(args.pair in PAIRS, "Unknown pairing")
    dest = work / "md_prepared" / args.reference / args.pair
    require(not dest.exists() or not any(dest.iterdir()), "Prepared output already exists; validate it or use a separate work directory")
    dest.mkdir(parents=True, exist_ok=True)
    src = planned_input(work, args.reference, "dbox")
    require(src.exists(), "Run workflow.py plan first")
    # Stop on metals; the local profile must never silently keep zinc.
    raw = app.PDBFile(str(src))
    require(not any(a.element.symbol == "Zn" for a in raw.topology.atoms()), "Metal in local D-box input")
    fixer = PDBFixer(filename=str(src))
    targets = variants(config, args.pair, cfg["emi2_native_range"])
    mutations = {"A": [], "B": []}
    residues = {(r.chain.id, int(r.id)): r for r in fixer.topology.residues()}
    for (chain, n), target in targets.items():
        old = residues[(chain, n)].name
        if old != AA3[target]:
            mutations[chain].append(f"{old}-{n}-{AA3[target]}")
    for chain in "AB":
        if mutations[chain]:
            fixer.applyMutations(mutations[chain], chain)
    fixer.findMissingResidues()
    require(not fixer.missingResidues, "Unexpected missing residues; no loop or terminal protein sequence may be invented")
    n_peptide = len(list(list(fixer.topology.chains())[0].residues()))
    fixer.missingResidues = {(0, 0): ["ACE"], (0, n_peptide): ["NME"], (1, 0): ["ACE"]}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms(seed=cfg["preparation_seed"])
    set_native_ids(fixer.topology, config)
    lo, hi = cfg["emi2_native_range"]
    require(topology_sequence(fixer.topology, "A") == manifest["sequences"][args.pair[0]]["A"][lo - 535:hi - 534], "Wrong peptide sequence after mutation/capping")
    b_lo, b_hi = cfg["cdc20_native_range"]
    require(topology_sequence(fixer.topology, "B") == manifest["sequences"][args.pair[1]]["B"][b_lo - 1:b_hi], "Wrong Cdc20 sequence after mutation")
    ff = app.ForceField(*cfg["forcefields"])
    modeller = app.Modeller(fixer.topology, fixer.positions)
    random.seed(cfg["hydrogen_seed"])
    modeller.addHydrogens(ff, pH=7.0)
    with (dest / "solute.pdb").open("w") as f:
        app.PDBFile.writeFile(modeller.topology, modeller.positions, f, keepIds=True)
    # These atom indices precede solvent addition; modeller preserves them.
    protein_atoms = list(modeller.topology.atoms())
    keys = [{"chain": a.residue.chain.id, "residue": int(a.residue.id), "resname": a.residue.name, "atom": a.name, "element": a.element.symbol} for a in protein_atoms]
    random.seed(cfg["preparation_seed"])
    modeller.addSolvent(ff, model=cfg["water_model"], padding=cfg["padding_nm"] * unit.nanometer, ionicStrength=cfg["ionic_strength_M"] * unit.molar, neutralize=True)
    system = ff.createSystem(modeller.topology, nonbondedMethod=app.PME, nonbondedCutoff=cfg["nonbonded_cutoff_nm"] * unit.nanometer, constraints=app.HBonds, rigidWater=True)
    # Barostat and zero-strength equilibration restraint are part of every state.
    barostat = mm.MonteCarloBarostat(cfg["pressure_bar"] * unit.bar, cfg["temperature_K"] * unit.kelvin, 25)
    system.addForce(barostat)
    restraint = mm.CustomExternalForce(cfg["equilibration_restraint_expression"])
    restraint.addGlobalParameter("equil_k", 0.0)
    for p in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(p)
    pos = modeller.positions.value_in_unit(unit.nanometer)
    for i, a in enumerate(protein_atoms):
        if a.element.symbol != "H":
            restraint.addParticle(i, pos[i])
    system.addForce(restraint)
    (dest / "system.xml").write_text(mm.XmlSerializer.serialize(system))
    with (dest / "solvated.pdb").open("w") as f:
        app.PDBFile.writeFile(modeller.topology, modeller.positions, f, keepIds=True)
    write_json(dest / "atom_map.json", keys)
    metadata = {"created_at": timestamp(), "reference": args.reference, "pair": args.pair, "source_sha256": sha(src), "config_sha256": manifest["config_sha256"], "solute_sha256": sha(dest / "solute.pdb"), "system_sha256": sha(dest / "system.xml"), "solvated_sha256": sha(dest / "solvated.pdb"), "atom_map_sha256": sha(dest / "atom_map.json"), "protein_atoms": len(protein_atoms), "total_atoms": system.getNumParticles(), "caps": ["ACE", "NME"], "mutations": mutations, "scope": cfg["claim_scope"], "V590M_tested": False, "zinc_present": False, "production_launched": False, "packages": {name: importlib.metadata.version(name) for name in ("openmm", "pdbfixer", "numpy")}}
    metadata["code_sha256"] = code_fingerprint()
    metadata["native_ranges"] = {"A": cfg["emi2_native_range"], "B": cfg["cdc20_native_range"]}
    write_json(dest / "prepared.json", metadata)
    print(json.dumps({"prepared": str(dest), "atoms": system.getNumParticles(), "protein_atoms": len(protein_atoms), "caps": metadata["caps"]}))


class Geometry:
    def __init__(self, keys, reference_positions_nm, config):
        self.keys, self.cfg = keys, config["md"]
        self.reference = np.array(reference_positions_nm[:len(keys)]) * 10.0
        def ids(predicate):
            return np.array([i for i, a in enumerate(keys) if predicate(a)], dtype=int)
        lo, hi = self.cfg["alignment_cdc20_ca_range"]
        self.core = ids(lambda a: a["chain"] == "B" and lo <= a["residue"] <= hi and a["atom"] == "CA")
        lo, hi = self.cfg["dbox_native_range"]
        self.dbox = ids(lambda a: a["chain"] == "A" and lo <= a["residue"] <= hi and a["atom"] in ("N", "CA", "C", "O"))
        self.sidechain = ids(lambda a: a["chain"] == "A" and a["residue"] == 549 and a["element"] != "H" and a["atom"] not in ("N", "CA", "C", "O", "OXT"))
        self.partner = ids(lambda a: a["chain"] == "B" and a["element"] != "H")
        self.partner_variant = ids(lambda a: a["chain"] == "B" and a["residue"] == 291 and a["element"] != "H" and a["atom"] not in ("N", "CA", "C", "O", "OXT"))
        require(len(self.partner_variant) > 0, "Missing Cdc20 variant291 sidechain")
        self.peptide = ids(lambda a: a["chain"] == "A")
        self.dbox_heavy = ids(lambda a: a["chain"] == "A" and lo <= a["residue"] <= hi and a["element"] != "H")
        require(len(self.dbox) == 16 and len(self.core) >= 250, "Incomplete D-box or alignment domain")
        distance = np.linalg.norm(self.reference[self.dbox_heavy, None] - self.reference[self.partner][None, :], axis=2)
        hits = np.where(distance <= self.cfg["native_contact_cutoff_A"])
        self.native_pairs = [(self.dbox_heavy[i], self.partner[j]) for i, j in zip(*hits)]
        require(self.native_pairs, "No native D-box contacts in source")
        self.pocket = np.unique([j for _, j in self.native_pairs])

    def measure(self, positions_nm, box_nm):
        p = np.array(positions_nm[:len(self.keys)]) * 10.0
        box = np.asarray(box_nm) * 10.0
        # Use the D-box centre, not the flexible entire peptide centre, for imaging.
        delta = p[self.pocket].mean(0) - p[self.dbox].mean(0)
        p[self.peptide] += np.rint(delta @ np.linalg.inv(box)) @ box
        rotation, mc, rc = kabsch(p[self.core], self.reference[self.core])
        aligned = (p - mc) @ rotation + rc
        rmsd = float(np.sqrt(np.mean(np.sum((aligned[self.dbox] - self.reference[self.dbox])**2, axis=1))))
        core_rmsd = float(np.sqrt(np.mean(np.sum((aligned[self.core] - self.reference[self.core])**2, axis=1))))
        side_distance = float(np.min(np.linalg.norm(p[self.sidechain, None] - p[self.partner][None, :], axis=2)))
        retained = sum(np.linalg.norm(p[i] - p[j]) <= self.cfg["retained_contact_cutoff_A"] for i, j in self.native_pairs) / len(self.native_pairs)
        variant_distance = float(np.min(np.linalg.norm(p[self.sidechain, None] - p[self.partner_variant][None, :], axis=2)))
        out = {"dbox_pose_rmsd_A": rmsd, "cdc20_core_rmsd_A": core_rmsd, "site549_sidechain_min_A": side_distance, "variant549_to_291_sidechain_min_A": variant_distance, "native_atom_contact_fraction": float(retained)}
        for c in self.cfg["sidechain_cutoffs_A"]:
            out[f"site549_contact_le_{c:g}A"] = int(side_distance <= c)
        return out


class MetricsReporter:
    def __init__(self, directory, interval, geometry, system, cfg, start_step):
        self.directory, self.interval, self.geometry = directory, interval, geometry
        self.cfg, self.start_step = cfg, start_step
        self.file = (directory / "geometry.csv").open("w", newline="")
        self.writer = None
        self.telemetry = (directory / "gpu_telemetry.csv").open("w", newline="")
        self.telemetry_writer = None
        self.dof = 3 * system.getNumParticles() - system.getNumConstraints() - 3
    def describeNextReport(self, simulation):
        return {"steps": self.interval - simulation.currentStep % self.interval, "periodic": False, "include": ["positions", "energy"]}
    def report(self, simulation, state):
        from openmm import unit
        pos = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        box = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
        row = {"production_time_ps": (simulation.currentStep - self.start_step) * self.cfg["timestep_fs"] / 1000.0, **self.geometry.measure(pos, box)}
        row["potential_kj_mol"] = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        row["temperature_K"] = 2 * state.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole) / (self.dof * 0.00831446261815324)
        require(all(math.isfinite(float(v)) for v in row.values()), "Nonfinite trajectory metric")
        require(row["temperature_K"] < self.cfg["max_temperature_K"], "Temperature gate failed")
        if self.writer is None:
            self.writer = csv.DictWriter(self.file, fieldnames=list(row))
            self.writer.writeheader()
        self.writer.writerow(row)
        self.file.flush()
        simulation.saveCheckpoint(str(self.directory / "checkpoint.chk"))
        check_budget()
        sensor = gpu_snapshot(os.environ["CUDA_VISIBLE_DEVICES"])
        if sensor:
            telemetry_row = {"production_time_ps": row["production_time_ps"], **sensor}
            if self.telemetry_writer is None:
                self.telemetry_writer = csv.DictWriter(self.telemetry, fieldnames=list(telemetry_row))
                self.telemetry_writer.writeheader()
            self.telemetry_writer.writerow(telemetry_row)
            self.telemetry.flush()
    def close(self):
        self.file.close()
        self.telemetry.close()


def run(args):
    import openmm as mm
    from openmm import app, unit
    work, config, manifest = load_work(args)
    cfg = config["md"]
    check_budget()
    require(args.seed in cfg["velocity_seeds"], "Seed is not in prespecified velocity seeds")
    require(args.reference in cfg["reference_ids"], "Reference is not in prespecified GPU design")
    base = work / "md_prepared" / args.reference / args.pair
    prepared = read_json(base / "prepared.json")
    require(prepared["config_sha256"] in accepted_config_hashes(work), "Prepared under incompatible config")
    for file, key in (("system.xml", "system_sha256"), ("solvated.pdb", "solvated_sha256"), ("atom_map.json", "atom_map_sha256")):
        require(sha(base / file) == prepared[key], f"Prepared file changed: {file}")
    require(not prepared["zinc_present"] and not prepared["V590M_tested"], "Wrong scope for this GPU protocol")
    kind = "benchmark" if args.command == "benchmark" else "production"
    if kind == "production":
        successful = compatible_benchmarks(work)
        passed = {(r["reference"], r["pair"]) for r in successful if r.get("minimization_max_iterations") == 1500}
        required = {(ref, pair) for ref in cfg["reference_ids"] for pair in PAIRS}
        require(required <= passed, f"All eight same-config systems must pass standard-minimization GPU checks before production; missing {sorted(required - passed)}")
    duration = args.ns if kind == "benchmark" else cfg["production_ns"]
    require(duration > 0 and (kind != "benchmark" or duration <= 0.1), "Benchmark must be bounded to at most 0.1 ns")
    physical_gpu = os.environ.get("CUDA_VISIBLE_DEVICES")
    require(physical_gpu is not None and "," not in physical_gpu, "Set CUDA_VISIBLE_DEVICES to one physical GPU before Python starts; use run_gpu.sh")
    gpu = check_gpu(physical_gpu)
    label = getattr(args, "label", None) or kind
    require(all(c.isalnum() or c in "_-" for c in label), "Unsafe run label")
    directory = work / "md_runs" / args.reference / args.pair / f"seed{args.seed}" / label
    require(not directory.exists() or not any(directory.iterdir()), "Run directory exists; explicit restart belongs in a new run, not silent overwrite")
    directory.mkdir(parents=True, exist_ok=True)
    metadata = {"state": "initializing", "kind": kind, "started_at": timestamp(), "reference": args.reference, "pair": args.pair, "seed": args.seed, "requested_ns": duration, "prepared_sha256": sha(base / "prepared.json"), "config_sha256": manifest["config_sha256"], "gpu": gpu, "scope": cfg["claim_scope"], "V590M_tested": False, "is_affinity_estimate": False}
    metadata["code_sha256"] = code_fingerprint()
    metadata["gpu_at_start"] = gpu_snapshot(physical_gpu)
    write_json(directory / "run.json", metadata)
    reporter = None
    try:
        pdb = app.PDBFile(str(base / "solvated.pdb"))
        system = mm.XmlSerializer.deserialize((base / "system.xml").read_text())
        for force in system.getForces():
            if isinstance(force, mm.MonteCarloBarostat):
                force.setRandomNumberSeed(args.seed + 17)
        restraint = next(f for f in system.getForces() if isinstance(f, mm.CustomExternalForce))
        require(restraint.getEnergyFunction() == cfg["equilibration_restraint_expression"], "Unexpected restraint expression in prepared system")
        restraint.setForceGroup(31)
        integrator = mm.LangevinMiddleIntegrator(cfg["temperature_K"] * unit.kelvin, cfg["friction_per_ps"] / unit.picosecond, cfg["timestep_fs"] * unit.femtosecond)
        integrator.setRandomNumberSeed(args.seed)
        integrator.setConstraintTolerance(1e-5)
        platform = mm.Platform.getPlatformByName("CUDA")
        sim = app.Simulation(pdb.topology, system, integrator, platform, {"DeviceIndex": "0", "Precision": cfg["precision"]})
        sim.context.setPositions(pdb.positions)
        metadata["cuda_device"] = platform.getPropertyValue(sim.context, "DeviceName")
        metadata["state"] = "minimizing"
        write_json(directory / "run.json", metadata)
        sim.context.setParameter("equil_k", cfg["equilibration_restraint_kj_mol_nm2"])
        # A periodic image change must not create a fictitious restraint energy.
        initial_restraint = sim.context.getState(getEnergy=True, groups=1 << 31).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        metadata["initial_restraint_energy_kj_mol"] = initial_restraint
        require(math.isfinite(initial_restraint) and initial_restraint < 0.1, "Initial restraint energy is inconsistent with its reference; check periodic images/atom mapping")
        # Use the same preparation in technical probes and production.
        metadata["minimization_max_iterations"] = 1500
        sim.minimizeEnergy(maxIterations=metadata["minimization_max_iterations"])
        minimum = sim.context.getState(getEnergy=True, getPositions=True)
        metadata["minimized_potential_kj_mol"] = minimum.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        require(math.isfinite(metadata["minimized_potential_kj_mol"]), "Nonfinite minimized energy")
        solute_pdb = app.PDBFile(str(base / "solute.pdb"))
        n_solute = solute_pdb.topology.getNumAtoms()
        with (directory / "minimized_solute.pdb").open("w") as f:
            app.PDBFile.writeFile(solute_pdb.topology, minimum.getPositions()[:n_solute], f, keepIds=True)
        sim.context.setVelocitiesToTemperature(cfg["temperature_K"] * unit.kelvin, args.seed)
        # A benchmark validates integration/performance; it is not a short scientific trajectory.
        eq_ps = min(cfg["equilibration_ps"], 2.0) if kind == "benchmark" else cfg["equilibration_ps"]
        eq_steps = int(round(eq_ps * 1000 / cfg["timestep_fs"]))
        restrained_steps = int(eq_steps * cfg["restrained_fraction"])
        sim.step(restrained_steps)
        sim.context.setParameter("equil_k", 0.0)
        sim.step(eq_steps - restrained_steps)
        require(sim.context.getParameter("equil_k") == 0, "Production restraint was not released")
        metadata["equilibration_ps"] = eq_ps
        metadata["state"] = "running"
        write_json(directory / "run.json", metadata)
        keys = read_json(base / "atom_map.json")
        geometry = Geometry(keys, pdb.positions.value_in_unit(unit.nanometer), config)
        steps = int(round(duration * 1e6 / cfg["timestep_fs"]))
        report_steps = max(1, int(round(cfg["report_interval_ps"] * 1000 / cfg["timestep_fs"])))
        if kind == "benchmark":
            report_steps = max(1, min(report_steps, steps // 5))
        reporter = MetricsReporter(directory, report_steps, geometry, system, cfg, sim.currentStep)
        sim.reporters.append(reporter)
        sim.reporters.append(app.DCDReporter(str(directory / "protein.dcd"), report_steps, enforcePeriodicBox=False, atomSubset=list(range(len(keys)))))
        started = time.monotonic()
        sim.step(steps)
        elapsed = time.monotonic() - started
        state = sim.context.getState(getPositions=True, getEnergy=True)
        require(math.isfinite(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)), "Nonfinite final energy")
        sim.saveCheckpoint(str(directory / "checkpoint.chk"))
        (directory / "final_state.xml").write_text(mm.XmlSerializer.serialize(state))
        with (directory / "final_solute.pdb").open("w") as f:
            app.PDBFile.writeFile(solute_pdb.topology, state.getPositions()[:n_solute], f, keepIds=True)
        metadata.update(state="complete", finished_at=timestamp(), integration_wall_seconds=elapsed, integrated_ns=steps * cfg["timestep_fs"] / 1e6, ns_per_day=steps * cfg["timestep_fs"] / 1e6 / elapsed * 86400, restraint_in_production=0.0, biological_result_eligible=kind == "production")
        metadata["gpu_at_finish"] = gpu_snapshot(physical_gpu)
        write_json(directory / "run.json", metadata)
        print(json.dumps(metadata))
    except (Exception, KeyboardInterrupt) as exc:
        metadata.update(state="budget_exhausted" if isinstance(exc, BudgetExpired) else "interrupted" if isinstance(exc, KeyboardInterrupt) else "failed", error=str(exc), finished_at=timestamp(), biological_result_eligible=False)
        write_json(directory / "run.json", metadata)
        raise
    finally:
        if reporter:
            reporter.close()


def summarize(args):
    work, config, manifest = load_work(args)
    rows, failures, benchmarks = [], [], []
    for path in sorted((work / "md_runs").glob("*/*/seed*/*/run.json")):
        run = read_json(path)
        if run["kind"] == "benchmark":
            benchmarks.append(run)
            continue
        if run["state"] != "complete":
            failures.append({"path": str(path.relative_to(work)), "state": run["state"]})
            continue
        require(run["config_sha256"] == manifest["config_sha256"], "Cannot mix protocol revisions")
        with (path.parent / "geometry.csv").open() as f:
            frames = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
        require(frames, "No frames in completed run")
        cutoff = run["requested_ns"] * 1000 * config["md"]["analysis_discard_fraction"]
        frames = [f for f in frames if f["production_time_ps"] >= cutoff]
        require(frames, "No retained frames")
        row = {"reference": run["reference"], "pair": run["pair"], "seed": run["seed"], "ns": run["integrated_ns"], "retained_frames": len(frames)}
        for k in ("dbox_pose_rmsd_A", "cdc20_core_rmsd_A", "site549_sidechain_min_A", "variant549_to_291_sidechain_min_A", "native_atom_contact_fraction", *[f"site549_contact_le_{c:g}A" for c in config["md"]["sidechain_cutoffs_A"]]):
            values = [f[k] for f in frames]
            row.update({f"{k}_mean": float(np.mean(values)), f"{k}_median": float(np.median(values)), f"{k}_min": min(values), f"{k}_max": max(values)})
            midpoint = (cutoff + run["requested_ns"]*1000)/2
            early = [f[k] for f in frames if f["production_time_ps"] <= midpoint]
            late = [f[k] for f in frames if f["production_time_ps"] > midpoint]
            require(early and late, "Both retained analysis windows are required")
            row[f"{k}_late_minus_early_median"] = float(np.median(late)-np.median(early))
        rows.append(row)
    report = work / "reports"
    report.mkdir(exist_ok=True)
    if rows:
        write_csv(report / "md_per_trajectory.csv", rows)
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), constrained_layout=True)
        for ax, metric, ylabel in ((axes[0], "dbox_pose_rmsd_A_median", "D-box pose RMSD (Å)"), (axes[1], "native_atom_contact_fraction_mean", "Retained native atom contacts")):
            for i, pair in enumerate(PAIRS):
                for j, ref in enumerate(config["md"]["reference_ids"]):
                    subset = sorted([r for r in rows if r["pair"] == pair and r["reference"] == ref], key=lambda r: r["seed"])
                    xs = [i + (j - 0.5)*0.18 + (n-1)*0.025 for n in range(len(subset))]
                    ax.scatter(xs, [r[metric] for r in subset], alpha=0.8, color=("#4477AA", "#CC6677")[j], label=ref if i == 0 else None)
            ax.set_xticks(range(4), PAIRS)
            ax.set_ylabel(ylabel)
            ax.set_xlabel("Emi2 peptide / Cdc20 variant")
        axes[0].legend(title="Starting structure", fontsize=8, title_fontsize=8)
        fig.suptitle("Each point is one trajectory; local D-box model, not affinity")
        fig.savefig(report / "md_comparison.png", dpi=220)
        fig.savefig(report / "md_comparison.svg")
        plt.close(fig)
    planned = len(config["md"]["reference_ids"]) * 4 * len(config["md"]["velocity_seeds"])
    write_json(report / "md_status.json", {"completed_trajectories": len(rows), "planned_trajectories": planned, "failed_or_incomplete": failures, "benchmarks_excluded_from_science": len(benchmarks), "ready_for_manuscript_review": len(rows) == planned and not failures, "scope": config["md"]["claim_scope"], "no_framewise_significance_tests": True, "no_functional_equivalence_claim": True})
    print(json.dumps({"completed": len(rows), "planned": planned, "benchmarks": len(benchmarks), "failed": len(failures)}))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    for name, fn in (("prepare", prepare), ("benchmark", run), ("run", run), ("summarize", summarize)):
        a = sub.add_parser(name)
        a.add_argument("--work", required=True)
        if name != "summarize":
            a.add_argument("--reference", required=True)
            a.add_argument("--pair", choices=PAIRS, required=True)
        if name in ("benchmark", "run"):
            a.add_argument("--seed", type=int, default=1101)
        if name == "benchmark":
            a.add_argument("--ns", type=float, default=0.01)
            a.add_argument("--label", help="New technical attempt without overwriting previous failures")
        a.set_defaults(func=fn)
    args = p.parse_args()
    try:
        args.func(args)
    except (ValueError, FileNotFoundError, StopIteration) as exc:
        p.exit(2, f"STOP: {exc}\n")


if __name__ == "__main__":
    main()
