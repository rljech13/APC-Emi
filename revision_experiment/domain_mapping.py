#!/usr/bin/env python3
"""Map a published human Cdc20 domain boundary using full deposited sequence."""
import argparse
import hashlib
from pathlib import Path

from Bio.Align import PairwiseAligner
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1

from workflow import read_fasta, require, sha, write_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    repo = Path(args.repo)
    relative = "AF3_results_S1/ref/5g04.cif"
    data = MMCIF2Dict(repo / relative)
    entity = next(e for e, c in zip(data["_entity_poly.entity_id"], data["_entity_poly.pdbx_strand_id"]) if c == "R")
    human = seq1("".join(a for e, a in zip(data["_entity_poly_seq.entity_id"], data["_entity_poly_seq.mon_id"]) if e == entity))
    query = read_fasta(repo / "Fasta/AF3_inputs/AF3_S1_Dbox_Emi2Dval_APCDval.fasta")["B"]
    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-10, extend_gap_score=-0.5)
    alignment = aligner.align(human, query)[0]
    mapped = [{"5g04_native": int(i) + 1, "darevskia_native": int(j) + 1, "reference_aa": human[i], "query_aa": query[j]} for i, j in zip(*alignment.indices) if i >= 0 and j >= 0]
    positions = {m["5g04_native"]: m["darevskia_native"] for m in mapped}
    require(positions[161] == 117 and positions[168] == 124 and positions[499] == 454, "Boundary mapping changed: review before simulation")
    write_json(Path(args.output), {"reference_relative": relative, "reference_sha256": sha(repo / relative), "reference_chain": "R", "reference_entity": entity, "alignment_sequence": "full deposited polymer sequence, not just resolved residues", "human_sequence_sha256": hashlib.sha256(human.encode()).hexdigest(), "alignment_settings": {"mode": "global", "match": 2, "mismatch": -1, "gap_open": -10, "gap_extend": -0.5}, "mapping": mapped, "selected_domain": [positions[161], positions[499]], "human_construct_boundary": 161, "boundary_source": "https://www.nature.com/articles/s41467-022-28031-2", "boundary_source_note": "Independent WD40 constructs have human starts161/162; the conservative161 boundary includes the unresolved N-terminal edge. The entire native C terminus is retained here.", "scope": "Local WD40 receptor model with retained C-terminal tail; N-terminal regulatory region excluded; no full APC/C inference"})


if __name__ == "__main__":
    main()
