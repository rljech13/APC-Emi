#!/usr/bin/env python3
"""Read-only verification of prepared systems and measured project readiness."""
import argparse
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from Bio.PDB import PDBParser

from workflow import AA1, HERE, PAIRS, accepted_config_hashes, compatible_benchmarks, code_fingerprint, load_work, planned_input, read_json, require, sha, timestamp, write_json


def inspect_prepared(work, config, manifest, reference, pair):
    base = work / "md_prepared" / reference / pair
    if not (base / "prepared.json").exists():
        return {"reference": reference, "pair": pair, "state": "not_prepared"}
    metadata = read_json(base / "prepared.json")
    require(metadata["config_sha256"] in accepted_config_hashes(work), "Prepared config is incompatible")
    require(metadata["source_sha256"] == sha(planned_input(work, reference, "dbox")), "Prepared from another source")
    for name, field in (("system.xml", "system_sha256"), ("solute.pdb", "solute_sha256"), ("solvated.pdb", "solvated_sha256"), ("atom_map.json", "atom_map_sha256")):
        require(sha(base / name) == metadata[field], f"Prepared checksum failed: {base.name}/{name}")
    model = PDBParser(QUIET=True).get_structure("solute", base / "solute.pdb")[0]
    require(set(c.id for c in model) == {"A", "B"}, "Solute has unexpected chains")
    expected_caps = {"A": ("ACE", "NME"), "B": ("ACE", None)}
    for chain, allele, bounds in (("A", pair[0], config["md"]["emi2_native_range"]), ("B", pair[1], config["md"]["cdc20_native_range"])):
        residues = list(model[chain])
        left, right = expected_caps[chain]
        require(residues[0].resname == left, "Missing N-terminal cap")
        require(right is None or residues[-1].resname == right, "Missing C-terminal cap")
        lo, hi = bounds
        require(residues[0].id[1] == lo - 1, "Wrong cap residue numbering")
        native = [r for r in residues if r.resname in AA1]
        require([r.id[1] for r in native] == list(range(lo, hi + 1)), "Native numbering changed")
        offset = 535 if chain == "A" else 1
        observed = "".join(AA1[r.resname] for r in native)
        require(observed == manifest["sequences"][allele][chain][lo - offset:hi - offset + 1], "Wrong prepared allele sequence")
    require(not any(a.element == "ZN" for a in model.get_atoms()), "Metal in local profile")
    return {"reference": reference, "pair": pair, "state": "verified", "atoms": metadata["total_atoms"], "protein_atoms": metadata["protein_atoms"], "prepared_sha256": sha(base / "prepared.json"), "system_sha256": metadata["system_sha256"], "solute_sha256": metadata["solute_sha256"], "V590M_tested": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", required=True)
    args = parser.parse_args()
    work, config, manifest = load_work(args)
    systems = [inspect_prepared(work, config, manifest, ref, pair) for ref in config["md"]["reference_ids"] for pair in PAIRS]
    runs = []
    for p in sorted((work / "md_runs").glob("*/*/seed*/*/run.json")):
        record = read_json(p)
        record["relative_path"] = str(p.relative_to(work))
        runs.append(record)
    completed = compatible_benchmarks(work)
    for r in completed:
        r["relative_path"] = next(x["relative_path"] for x in runs if x["reference"] == r["reference"] and x["pair"] == r["pair"] and x["started_at"] == r["started_at"])
    standard_passes = {(r["reference"], r["pair"]) for r in completed if r.get("minimization_max_iterations") == 1500}
    plan = read_json(work / "plan.json")
    total_ns = plan["md_total_ns"]
    estimates = [{"benchmark": r["relative_path"], "measured_ns_per_day": r["ns_per_day"], "estimated_days_one_gpu_excluding_setup": total_ns / r["ns_per_day"], "estimated_days_two_equal_available_gpus_ideal": total_ns / r["ns_per_day"] / 2, "short_probe_estimate_only": True} for r in completed]
    reference_projection = []
    for ref in config["md"]["reference_ids"]:
        candidates = [r for r in completed if r["reference"] == ref]
        if candidates:
            # Prefer a longer probe; median resolves equal-duration probes.
            longest = max(r["integrated_ns"] for r in candidates)
            speeds = sorted(r["ns_per_day"] for r in candidates if r["integrated_ns"] == longest)
            speed = (speeds[(len(speeds)-1)//2] + speeds[len(speeds)//2]) / 2
            ns = sum(t["production_ns"] for t in plan["md"] if t["reference"] == ref)
            reference_projection.append({"reference": ref, "longest_probe_ns": longest, "ns_per_day": speed, "planned_ns": ns, "estimated_days_one_gpu": ns / speed})
    packages = {}
    for name in ("openmm", "OpenMM-CUDA-12", "pdbfixer", "numpy", "biopython", "matplotlib"):
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            packages[name] = None
    gpu = None
    if shutil.which("nvidia-smi"):
        p = subprocess.run(["nvidia-smi", "--query-gpu=index,name,driver_version,memory.total,memory.used,utilization.gpu", "--format=csv,noheader"], capture_output=True, text=True)
        gpu = p.stdout.strip() if p.returncode == 0 else p.stderr.strip()
    report = {"created_at": timestamp(), "config_sha256": manifest["config_sha256"], "code_sha256": {**code_fingerprint(), "preflight.py": sha(HERE / "preflight.py")}, "references": len(manifest["references"]), "prepared_systems": systems, "prepared_verified_count": sum(s["state"] == "verified" for s in systems), "packages_on_reporting_host": packages, "gpu_at_report_time": gpu, "runs": runs, "production_complete": sum(r["kind"] == "production" and r["state"] == "complete" for r in runs), "production_planned": len(plan["md"]), "production_total_ns": total_ns, "foldx_executable_on_path": shutil.which("foldx"), "foldx_real_execution_validated": False, "full_reference_zinc_gate_passes": sum(r["zinc"]["geometry_gate_passed"] for r in manifest["references"]), "full_reference_count": len(manifest["references"]), "cost_estimates": estimates, "scope": config["md"]["claim_scope"], "biological_conclusions_from_preflight": False}
    report.update(reporting_host_alias=os.environ.get("APC_HOST_LABEL", "unspecified"), python_version=sys.version, standard_minimization_benchmark_passes=[list(p) for p in sorted(standard_passes)], technical_preflight_complete=len(standard_passes) == len(systems) and all(s["state"] == "verified" for s in systems), reference_projection=reference_projection, total_estimated_days_one_gpu=sum(r["estimated_days_one_gpu"] for r in reference_projection) if len(reference_projection) == len(config["md"]["reference_ids"]) else None, projection_excludes_setup_contention_and_extensions=True)
    write_json(work / "reports/readiness.json", report)
    print(json.dumps({k: report[k] for k in ("prepared_verified_count", "production_complete", "production_planned", "foldx_executable_on_path", "cost_estimates")}))


if __name__ == "__main__":
    main()
