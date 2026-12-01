#!/usr/bin/env python3
"""Reproducible, explicitly scoped S1 revision experiment. See PROTOCOL.md.

No production simulation is launched by audit, export, plan, or report.
Original repository inputs are read-only. All generated files go to --work.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone

HERE = Path(__file__).resolve().parent
PAIRS = ("VV", "VN", "NV", "NN")
SAMPLING_FIELDS = ("production_ns", "velocity_seeds", "queue_wall_hours")
AA3 = dict(zip("ACDEFGHIKLMNPQRSTVWY", "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split()))
AA1 = {v: k for k, v in AA3.items()}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def code_fingerprint():
    return {name: sha(HERE / name) for name in ("workflow.py", "md_gpu.py", "batch_md.py", "run_gpu.sh")}


def digest_bytes(data):
    return hashlib.sha256(data).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n")
    temp.replace(path)


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_fasta(path):
    result, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split("|")[0].replace("chain", "")
            require(name not in result, f"Duplicate FASTA chain {name}")
            result[name] = ""
        elif line.strip():
            require(name is not None, "Sequence before FASTA header")
            result[name] += line.strip()
    return result


def variants(config, pair, native_range=None):
    """Natural target states, keyed by native chain/residue (not PDB offset)."""
    require(pair in PAIRS, f"Unknown pairing {pair}")
    result = {}
    for s in config["sites"]:
        if s["chain"] == "A" and native_range:
            if not native_range[0] <= s["native"] <= native_range[1]:
                continue
        allele = pair[0 if s["chain"] == "A" else 1]
        result[(s["chain"], s["native"])] = s[allele]
    return result


def validate_sequences(config, sequences):
    for allele in ("V", "N"):
        require(set(sequences[allele]) == {"A", "B", "C"}, "Unexpected chains")
        for chain in "ABC":
            expected = config["sequence_sha256"][f"{chain}_{allele}"]
            observed = digest_bytes(sequences[allele][chain].encode())
            require(observed == expected, f"Sequence checksum mismatch: {chain}_{allele}")
    for chain, length in (("A", 141), ("B", 454), ("C", 185)):
        require(len(sequences["V"][chain]) == len(sequences["N"][chain]) == length, "Unexpected length")
        observed = [(i + 1, a, b) for i, (a, b) in enumerate(zip(sequences["V"][chain], sequences["N"][chain])) if a != b]
        expected = [(s["local"], s["V"], s["N"]) for s in config["sites"] if s["chain"] == chain]
        require(observed == expected, f"Unexpected differences in chain {chain}: {observed}")


def load_structure(path):
    from Bio.PDB import MMCIFParser
    return MMCIFParser(QUIET=True).get_structure("source", str(path))[0]


def zinc_audit(model, config):
    import numpy as np
    fc = config["foldx"]
    metals = [a for a in model.get_atoms() if a.element == "ZN"]
    reports = []
    for z in metals:
        candidates = []
        for atom in model["A"].get_atoms():
            if not (atom.parent.resname == "CYS" and atom.name == "SG" or atom.parent.resname == "HIS" and atom.name in ("ND1", "NE2")):
                continue
            d = float(np.linalg.norm(atom.coord - z.coord))
            if d <= fc["zinc_ligand_search_A"]:
                candidates.append({"chain": "A", "native_residue": atom.parent.id[1] + 534, "atom": atom.name, "distance_A": d})
        candidates.sort(key=lambda x: x["distance_A"])
        lo, hi = fc["zinc_ligand_distance_A"]
        good = len(candidates) == 4 and all(lo <= a["distance_A"] <= hi for a in candidates)
        reports.append({"chain": z.parent.parent.id, "ligands": candidates, "geometry_gate_passed": good})
    return {"count": len(metals), "sites": reports, "geometry_gate_passed": len(metals) == fc["expected_zinc_count"] and all(r["geometry_gate_passed"] for r in reports), "interpretation": "Geometric screening only; passing is NOT validated zinc parameterization."}


def audit(args):
    config = read_json(args.config)
    repo, work = Path(args.repo).resolve(), Path(args.work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    for directory in (repo, repo / "Fasta", repo / "Fasta/AF3_inputs", repo / "AF3_results_S1"):
        require(not (directory / ".REMOTE_DATA.json").exists(), f"Archived data locator found: {directory}; use verified server originals instead")
    audit_path = (Path(args.audit_data).resolve() if args.audit_data else
                  Path(args.corpus).resolve() / config["source_audit"]["relative_path"] if args.corpus else
                  repo / "revision_analysis/inputs/audited_model_data.json")
    require(sha(audit_path) == config["source_audit"]["sha256"], "Corpus audit object checksum mismatch")
    data = read_json(audit_path)
    boundary_path = HERE / "domain_boundary.json"
    boundary = read_json(boundary_path)
    require(boundary["selected_domain"] == config["md"]["cdc20_native_range"], "Domain boundary/config disagreement")
    require(sha(repo / boundary["reference_relative"]) == boundary["reference_sha256"], "Experimental reference checksum failed")
    sequences = {a: read_fasta(repo / p) for a, p in config["fasta"].items()}
    validate_sequences(config, sequences)
    selected = []
    for m in data["models"]:
        if m["screen"] != "S1" or m["emi2"] != m["apc"] or m["sample"] != config["selection"]["sample"] or m["seed"] not in config["selection"]["seeds"]:
            continue
        allele = {"dval": "V", "dnai": "N"}[m["emi2"]]
        p = repo / m["CIF"]
        require(sha(p) == m["CIF_sha256"], f"CIF checksum mismatch: {m['CIF']}")
        model = load_structure(p)
        for ch in "ABC":
            observed = "".join(AA1[r.resname] for r in model[ch] if r.id[0] == " ")
            require(observed == sequences[allele][ch], f"Coordinates disagree with FASTA {m['model_key']}, chain {ch}")
        require(m["pair_AB"] >= 0.5, "Preselected parental reference does not recover interface")
        selected.append({"id": f"{allele}_seed{m['seed']}", "allele": allele, "seed": m["seed"], "sample": m["sample"], "source_relative": m["CIF"], "source_sha256": m["CIF_sha256"], "pair_AB": m["pair_AB"], "zinc": zinc_audit(model, config)})
    require(len(selected) == 6, f"Expected six prespecified references, got {len(selected)}")
    selected.sort(key=lambda x: x["id"])
    # Compact transfer pack contains the six exact needed CIFs, not a copied research tree.
    for ref in selected:
        dest = work / "sources" / (ref["id"] + ".cif")
        dest.parent.mkdir(exist_ok=True)
        if dest.exists():
            require(sha(dest) == ref["source_sha256"], f"Existing source was changed: {dest}")
        else:
            shutil.copyfile(repo / ref["source_relative"], dest)
    manifest = {"schema_version": 1, "created_at": timestamp(), "config_sha256": sha(args.config), "domain_boundary_sha256": sha(boundary_path), "source_audit_sha256": sha(audit_path), "sequences": sequences, "references": selected, "source_scope": "Existing selected S1 models; reconstructed gene support is not revalidated", "originals_modified": False}
    write_json(work / "manifest.json", manifest)
    shutil.copyfile(args.config, work / "config.json")
    reports = work / "reports"
    reports.mkdir(exist_ok=True)
    labels = {"dval": "V", "dnai": "N"}
    baseline = [{"pair": labels[m["emi2"]] + labels[m["apc"]], **{k: m[k] for k in ("seed", "sample", "pair_AB", "primary_ge_0_5", "Dbox_geometry_lt2", "Dbox_bb_RMSD_A", "d549_B_sidechain_A", "variant549_to_B291_sc_A", "CIF_sha256")}} for m in data["models"] if m["screen"] == "S1"]
    require(len(baseline) == 60, "Expected all60 saved S1 models")
    write_csv(reports / "existing_S1_all_models.csv", baseline)
    summary = [{"pair": labels[m["emi2"]] + labels[m["apc"]], **{k: m[k] for k in ("stored_models", "seeds", "above_0_5_models", "seeds_with_above_0_5", "score_median", "score_min", "score_max", "canonical_Dbox_models")}} for m in data["combinations"] if m["screen"] == "S1"]
    write_csv(reports / "existing_S1_four_pairs.csv", sorted(summary, key=lambda r: PAIRS.index(r["pair"])))
    print(json.dumps({"references": len(selected), "zinc_geometry_passes": sum(r["zinc"]["geometry_gate_passed"] for r in selected), "work": str(work)}))


def load_work(args):
    work = Path(args.work).resolve()
    config, manifest = read_json(work / "config.json"), read_json(work / "manifest.json")
    require(sha(work / "config.json") == manifest["config_sha256"], "Config changed after audit; regenerate an explicitly reviewed audit/plan")
    require(sha(HERE / "domain_boundary.json") == manifest["domain_boundary_sha256"], "Domain mapping changed after audit")
    for ref in manifest["references"]:
        require(sha(work / "sources" / (ref["id"] + ".cif")) == ref["source_sha256"], "Source checksum failed")
    return work, config, manifest


def sampling_only_change(previous, current):
    before, after = json.loads(json.dumps(previous)), json.loads(json.dumps(current))
    for key in SAMPLING_FIELDS:
        before["md"].pop(key, None)
        after["md"].pop(key, None)
    return before == after


def accepted_config_hashes(work):
    current = read_json(work / "config.json")
    hashes = {sha(work / "config.json")}
    path = work / "sampling_transition.json"
    if path.exists():
        transition = read_json(path)
        require(transition["new_config_sha256"] in hashes, "Sampling transition is stale")
        previous = work / transition["previous_config_relative"]
        require(sha(previous) == transition["previous_config_sha256"], "Previous configuration checksum failed")
        require(sampling_only_change(read_json(previous), current), "Physical settings changed; prepared systems cannot be reused by sampling transition")
        hashes.add(transition["previous_config_sha256"])
    return hashes


def compatible_benchmarks(work):
    hashes = accepted_config_hashes(work)
    successful = []
    for path in (work / "md_runs").glob("*/*/seed*/*/run.json"):
        r = read_json(path)
        if r["kind"] != "benchmark" or r["state"] != "complete" or r["config_sha256"] not in hashes:
            continue
        prepared = work / "md_prepared" / r["reference"] / r["pair"] / "prepared.json"
        if prepared.exists() and sha(prepared) == r["prepared_sha256"]:
            successful.append(r)
    return successful


def sampling_transition(args):
    work, config, manifest = load_work(args)
    previous = Path(args.previous_config).resolve()
    require(sampling_only_change(read_json(previous), config), "Only production duration, velocity seeds and queue wall budget may change")
    require(not any(read_json(p)["kind"] == "production" for p in (work / "md_runs").glob("*/*/seed*/*/run.json")), "Sampling transition must precede the first production run")
    h = sha(previous)
    dest = work / "technical/objects/sha256" / h[:2] / (h + ".json")
    if previous != dest:
        dest.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(previous, dest)
    write_json(work / "sampling_transition.json", {"created_at": timestamp(), "previous_config_relative": str(dest.relative_to(work)), "previous_config_sha256": h, "new_config_sha256": manifest["config_sha256"], "permitted_fields": list(SAMPLING_FIELDS), "reason": "User imposed4–5day total budget; reduce240ns to32ns before production. Physical inputs and technical checks reused after exact configuration comparison.", "physical_inputs_changed": False, "code_sha256": sha(Path(__file__))})
    accepted_config_hashes(work)
    print(json.dumps({"sampling_transition_verified": True, "physical_inputs_reused": True, "production_started": False}))


def export_pdb(source, dest, profile, config):
    from Bio.PDB import PDBIO, Select
    from copy import deepcopy
    model = deepcopy(load_structure(source))
    # All exported peptide residue numbers are native protein numbering.
    chain = model["A"]
    for residue in reversed(list(chain)):
        residue.id = (residue.id[0], residue.id[1] + 534, residue.id[2])
    lo, hi = config["md"]["emi2_native_range"]
    class Keep(Select):
        def accept_residue(self, r):
            ch = r.parent.id
            if ch == "A":
                return int(profile == "full" or lo <= r.id[1] <= hi)
            if ch == "B":
                b_lo, b_hi = config["md"]["cdc20_native_range"]
                return int(profile == "full" or b_lo <= r.id[1] <= b_hi)
            return int(profile == "full" and any(a.element == "ZN" for a in r))
    dest.parent.mkdir(parents=True, exist_ok=True)
    out = PDBIO()
    out.set_structure(model)
    out.save(str(dest), Keep())


def plan(args):
    work, config, manifest = load_work(args)
    sequence_dir = work / "sequences"
    sequence_dir.mkdir(exist_ok=True)
    for profile in ("full", "dbox"):
        fasta = []
        for pair in PAIRS:
            for chain, allele in (("A", pair[0]), ("B", pair[1])):
                bounds = ([535, 675] if chain == "A" else [1, 454]) if profile == "full" else config["md"]["emi2_native_range" if chain == "A" else "cdc20_native_range"]
                offset = 535 if chain == "A" else 1
                sequence = manifest["sequences"][allele][chain][bounds[0] - offset:bounds[1] - offset + 1]
                fasta.extend([f">{pair}_{chain} {'Emi2' if chain == 'A' else 'Cdc20'} native={bounds[0]}-{bounds[1]} caps_not_encoded", sequence])
        (sequence_dir / f"four_pairs_{profile}.fasta").write_text("\n".join(fasta) + "\n")
    rows, inputs = [], []
    for ref in manifest["references"]:
        for profile in ("full", "dbox"):
            path = work / "inputs" / profile / ref["id"] / "source.pdb"
            export_pdb(work / "sources" / (ref["id"] + ".cif"), path, profile, config)
            inputs.append({"reference": ref["id"], "profile": profile, "relative_path": str(path.relative_to(work)), "sha256": sha(path)})
            for pair in PAIRS:
                blocked = profile == "full" and not ref["zinc"]["geometry_gate_passed"]
                rows.append({"reference": ref["id"], "profile": profile, "pair": pair, "foldx_state": "blocked_zinc_geometry" if blocked else "needs_foldx_executable", "changes": [{"chain": c, "native": n, "target": aa} for (c, n), aa in variants(config, pair, config["md"]["emi2_native_range"] if profile == "dbox" else None).items()], "scope": "full 535-675 but zinc gate applies" if profile == "full" else config["md"]["claim_scope"]})
    md_tasks = []
    for ref in config["md"]["reference_ids"]:
        for pair in PAIRS:
            for seed in config["md"]["velocity_seeds"]:
                md_tasks.append({"reference": ref, "pair": pair, "seed": seed, "production_ns": config["md"]["production_ns"], "state": "not_started", "profile": "dbox", "includes_V590M": False})
    write_json(work / "plan.json", {"created_at": timestamp(), "config_sha256": manifest["config_sha256"], "inputs": inputs, "foldx": rows, "md": md_tasks, "md_total_ns": sum(r["production_ns"] for r in md_tasks), "production_launched": False})
    print(json.dumps({"foldx_conditions": len(rows), "full_conditions_blocked_by_zinc": sum(r["foldx_state"] == "blocked_zinc_geometry" for r in rows), "md_tasks": len(md_tasks), "md_total_ns": sum(r["production_ns"] for r in md_tasks), "state": "prepared_not_launched"}))


def planned_input(work, reference, profile):
    plan, manifest = read_json(work / "plan.json"), read_json(work / "manifest.json")
    require(plan["config_sha256"] == manifest["config_sha256"], "Stale plan: regenerate before preparing")
    record = next(r for r in plan["inputs"] if r["reference"] == reference and r["profile"] == profile)
    path = work / record["relative_path"]
    require(sha(path) == record["sha256"], "Exported input changed: regenerate/verify plan")
    return path


def run_logged(command, directory, label, env=None):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    record = {"command": command, "started_at": timestamp()}
    with (directory / (label + ".log")).open("w") as output:
        proc = subprocess.run(command, cwd=directory, stdout=output, stderr=subprocess.STDOUT, env=env)
    record.update(returncode=proc.returncode, finished_at=timestamp())
    write_json(directory / (label + ".command.json"), record)
    require(proc.returncode == 0, f"{label} failed; inspect {directory / (label + '.log')}")


def foldx_energy(path):
    """Read ONLY Interaction Energy, never folding Total Energy."""
    lines = Path(path).read_text().splitlines()
    for i, line in enumerate(lines):
        cols = [x.strip() for x in line.split("\t")]
        if "Interaction Energy" not in cols:
            continue
        index = cols.index("Interaction Energy")
        values = []
        for row in lines[i + 1:]:
            cells = [x.strip() for x in row.split("\t")]
            if len(cells) <= index:
                continue
            try:
                values.append(float(cells[index]))
            except ValueError:
                continue
        require(len(values) == 1, f"Expected one A-B interaction in {path}; got {len(values)}")
        require(math.isfinite(values[0]), "Nonfinite FoldX interaction energy")
        return values[0]
    raise ValueError(f"No Interaction Energy column in {path}")


def foldx_run(args):
    work, config, manifest = load_work(args)
    require(args.profile in ("dbox", "full"), "Unknown profile")
    ref = next(r for r in manifest["references"] if r["id"] == args.reference)
    if args.profile == "full":
        require(ref["zinc"]["geometry_gate_passed"], "Full profile blocked: source zinc geometry failed. No override flag is provided; a validated corrected metal model needs a new manifest/protocol.")
    executable = shutil.which(args.foldx) or (str(Path(args.foldx).resolve()) if Path(args.foldx).is_file() else None)
    require(executable is not None, "Supply a licensed FoldX executable with --foldx")
    source = planned_input(work, ref["id"], args.profile)
    require(source.exists(), "Run plan first")
    out = work / "foldx" / args.profile / ref["id"]
    require(not out.exists() or not any(out.iterdir()), "Output exists; use resume/inspect rather than overwrite completed calculations")
    out.mkdir(parents=True, exist_ok=True)
    options = [f"--pH={config['foldx']['pH']}", f"--ionStrength={config['foldx']['ion_strength_M']}", f"--temperature={config['foldx']['temperature_K']}"]
    repair = out / "repair"
    repair.mkdir()
    shutil.copyfile(source, repair / "source.pdb")
    run_logged([executable, "--command=RepairPDB", "--pdb=source.pdb", *options], repair, "repair")
    repaired = repair / "source_Repair.pdb"
    require(repaired.exists(), "FoldX did not write repaired structure")
    results = []
    for state in (*PAIRS, "VV_L551A"):
        directory = out / state
        directory.mkdir()
        targets = variants(config, state[:2], config["md"]["emi2_native_range"] if args.profile == "dbox" else None)
        if state.endswith("L551A"):
            targets[("A", 551)] = "A"
        mutations = []
        for (chain, number), target in sorted(targets.items()):
            if number == 551:
                old = "L"
            else:
                site = next(s for s in config["sites"] if s["chain"] == chain and s["native"] == number)
                old = site[ref["allele"]]
            # Self-substitutions retain the same specified natural sites in all states.
            mutations.append(f"{old}{chain}{number}{target}")
        (directory / "mutants.txt").write_text(",".join(mutations) + ";\n")
        run_logged([executable, "--command=BuildModel", "--pdb=source_Repair.pdb", f"--pdb-dir={repair}", "--mutant-file=mutants.txt", f"--numberOfRuns={config['foldx']['runs']}", "--out-pdb=true", *options], directory, "build")
        mutants = sorted(p for p in directory.glob("source_Repair_*.pdb") if not p.name.startswith("WT_"))
        require(len(mutants) == config["foldx"]["runs"], "Unexpected FoldX mutant output naming/count; inspect PdbList output before analysis")
        for index, mutant in enumerate(mutants):
            wt = mutant.with_name("WT_" + mutant.name)
            require(wt.exists(), f"Missing matched WT reference for {mutant.name}")
            energies = {}
            for label, pdb in (("mutant", mutant), ("matched_wt", wt)):
                tag = f"{state}_{index}_{label}"
                run_logged([executable, "--command=AnalyseComplex", f"--pdb={pdb.name}", "--analyseComplexChains=A,B", f"--output-file={tag}", *options], directory, "analyse_" + tag)
                outputs = list(directory.glob(f"Interaction_{tag}*.fxout"))
                require(len(outputs) == 1, f"Ambiguous AnalyseComplex output for {tag}")
                energies[label] = foldx_energy(outputs[0])
            results.append({"reference": ref["id"], "profile": args.profile, "state": state, "optimization_repeat": index, **energies, "binding_delta_kcal_mol": energies["mutant"] - energies["matched_wt"], "mutant_sha256": sha(mutant), "matched_wt_sha256": sha(wt)})
    write_json(out / "results.json", {"created_at": timestamp(), "config_sha256": manifest["config_sha256"], "code_sha256": code_fingerprint(), "executable_sha256": sha(executable), "source_sha256": sha(source), "rows": results, "scope": "FoldX approximate local interaction-energy changes, not experimental affinity or full functional equivalence"})
    print(json.dumps({"rows": len(results), "reference": ref["id"], "profile": args.profile}))


def kabsch(moving, reference):
    import numpy as np
    m, r = np.asarray(moving, dtype=float), np.asarray(reference, dtype=float)
    mc, rc = m.mean(0), r.mean(0)
    u, _, vt = np.linalg.svd((m - mc).T @ (r - rc))
    d = np.eye(3)
    d[2, 2] = np.sign(np.linalg.det(u @ vt))
    rotation = u @ d @ vt
    return rotation, mc, rc


def closest_image(points, target, box):
    """Translate an already whole molecule to its closest periodic image."""
    import numpy as np
    delta = np.asarray(target) - np.asarray(points).mean(0)
    shift = np.rint(delta @ np.linalg.inv(box)) @ box
    return points + shift


def write_csv(path, rows):
    require(bool(rows), "No rows to write")
    with Path(path).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def four_state_contrast(g):
    require(set(g) == set(PAIRS), "All four states are required")
    require(all(math.isfinite(float(v)) for v in g.values()), "Nonfinite state energy")
    return {"mixed_minus_parental_sum_kcal_mol": g["VN"] + g["NV"] - g["VV"] - g["NN"], "V_emi2_partner_swap_kcal_mol": g["VN"] - g["VV"], "N_emi2_partner_swap_kcal_mol": g["NV"] - g["NN"]}


def summarize_foldx(args):
    work, config, manifest = load_work(args)
    rows = []
    for p in sorted((work / "foldx" / args.profile).glob("*/results.json")):
        result = read_json(p)
        require(result["config_sha256"] == manifest["config_sha256"], "Cannot combine FoldX protocol revisions")
        rows.extend(result["rows"])
    require(rows, "No completed FoldX results; nothing is inferred")
    grouped = {}
    for row in rows:
        grouped.setdefault((row["reference"], row["state"]), []).append(row["binding_delta_kcal_mol"])
    summary = []
    for (ref, state), v in sorted(grouped.items()):
        summary.append({"reference": ref, "state": state, "n_technical_optimizations": len(v), "mean_delta_kcal_mol": sum(v) / len(v), "min_delta_kcal_mol": min(v), "max_delta_kcal_mol": max(v)})
    contrasts = []
    for ref in sorted({r["reference"] for r in rows}):
        g = {s: sum(grouped[(ref, s)]) / len(grouped[(ref, s)]) for s in PAIRS if (ref, s) in grouped}
        require(set(g) == set(PAIRS), f"Incomplete four-state comparison for {ref}")
        contrasts.append({"reference": ref, **four_state_contrast(g)})
    out = work / "reports"
    out.mkdir(exist_ok=True)
    write_csv(out / f"foldx_{args.profile}_states.csv", summary)
    write_csv(out / f"foldx_{args.profile}_contrasts.csv", contrasts)
    write_json(out / f"foldx_{args.profile}_interpretation.json", {"status": "descriptive_computational_results", "references": len(contrasts), "no_p_values": True, "no_equivalence_claim": True, "control": "L551A sensitivity, not a measured Darevskia experimental control", "scope": "No alchemical free energy, no measured affinity, no full APC/C inhibition inference"})
    print(json.dumps({"references": len(contrasts), "profile": args.profile}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    a = sub.add_parser("audit")
    a.add_argument("--repo", required=True)
    a.add_argument("--corpus", help="Optional historical corpus; not needed for the public package")
    a.add_argument("--audit-data", help="Audited model JSON; defaults to the public repository input")
    a.add_argument("--config", default=str(HERE / "config.json"))
    a.add_argument("--work", required=True)
    a.set_defaults(func=audit)
    a = sub.add_parser("sampling-transition")
    a.add_argument("--work", required=True)
    a.add_argument("--previous-config", required=True)
    a.set_defaults(func=sampling_transition)
    for name, fn in (("plan", plan), ("foldx", foldx_run), ("summarize-foldx", summarize_foldx)):
        a = sub.add_parser(name)
        a.add_argument("--work", required=True)
        if name != "plan":
            a.add_argument("--profile", choices=("dbox", "full"), default="dbox")
        if name == "foldx":
            a.add_argument("--reference", required=True)
            a.add_argument("--foldx", default="foldx")
        a.set_defaults(func=fn)
    args = parser.parse_args()
    try:
        args.func(args)
    except (ValueError, FileNotFoundError, StopIteration) as exc:
        parser.exit(2, f"STOP: {exc}\n")


if __name__ == "__main__":
    main()
