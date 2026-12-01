#!/usr/bin/env python3
"""Bounded GPU energy/force diagnostic; never a production trajectory."""
import argparse
from pathlib import Path
import time

import numpy as np
import openmm as mm
from openmm import app, unit

from md_gpu import check_gpu
from workflow import load_work, read_json, require, sha, timestamp, write_json
import os


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", required=True)
    p.add_argument("--reference", required=True)
    p.add_argument("--pair", required=True)
    a = p.parse_args()
    work, cfg, manifest = load_work(a)
    check_gpu(os.environ.get("CUDA_VISIBLE_DEVICES", "0"))
    source = work / "md_prepared" / a.reference / a.pair
    dest = work / "technical" / (a.reference + "_" + a.pair + "_force_diagnostic.json")
    require(not dest.exists(), "Diagnostic exists; inspect before a new attempt")
    pdb = app.PDBFile(str(source / "solvated.pdb"))
    system = mm.XmlSerializer.deserialize((source / "system.xml").read_text())
    for i, f in enumerate(system.getForces()):
        f.setForceGroup(i)
    integrator = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, .002 * unit.picosecond)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName("CUDA"), {"DeviceIndex": "0", "Precision": "mixed"})
    context.setPositions(pdb.positions)
    context.setParameter("equil_k", 250)
    atoms = list(pdb.topology.atoms())
    report = {"created_at": timestamp(), "config_sha256": manifest["config_sha256"], "prepared_sha256": sha(source / "prepared.json"), "diagnostic_script_sha256": sha(Path(__file__)), "stages": [], "biological_result_eligible": False}
    for count in [0, 200, 800, 2000]:
        t = time.monotonic()
        if count:
            mm.LocalEnergyMinimizer.minimize(context, tolerance=10, maxIterations=count)
        state = context.getState(getForces=True, getEnergy=True, getPositions=True)
        forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
        norms = np.linalg.norm(forces, axis=1)
        worst = np.argsort(norms)[-10:][::-1]
        stage = {"additional_minimization_iterations": count, "wall_seconds": time.monotonic()-t, "energy_kj_mol": state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole), "force_rms_kj_mol_nm": float(np.sqrt(np.mean(norms**2))), "worst_atoms": [{"index": int(i), "force": float(norms[i]), "chain": atoms[i].residue.chain.id, "residue": atoms[i].residue.id, "resname": atoms[i].residue.name, "atom": atoms[i].name} for i in worst], "energy_by_force": {f.__class__.__name__: context.getState(getEnergy=True, groups=1<<i).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) for i, f in enumerate(system.getForces())}}
        report["stages"].append(stage)
        write_json(dest, report)
        print(stage, flush=True)
        if count:
            (dest.parent / (dest.stem + "_state.xml")).write_text(mm.XmlSerializer.serialize(state))
        if count and stage["energy_kj_mol"] < 0 and stage["force_rms_kj_mol_nm"] < 100:
            break


if __name__ == "__main__":
    main()
