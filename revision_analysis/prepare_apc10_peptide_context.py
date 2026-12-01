#!/usr/bin/env python3
"""Diagnose the completed pilot and prepare a matched peptide-boundary follow-up.

No submission occurs here. Original pilot inputs, outputs and gates are immutable.
Sequences come from the deposited 5G04 entity, not an inferred wild-type sequence.
"""
import argparse
import copy
import datetime
import hashlib
import json
import platform
import sys
import zipfile
from pathlib import Path

import gemmi
import numpy as np
from Bio.SVDSuperimposer import SVDSuperimposer

from analyze_apc10_pilot import coords, fit, parse_structure, rmsd, summary, write_csv

HERE = Path(__file__).resolve().parent
BASE = HERE/'apc10_scaffold'
OUT = BASE/'peptide_context'
SHA = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--downloads',type=Path,default=HERE.parent/'revision_data/apc10');args=parser.parse_args()
    OUT.mkdir(exist_ok=True)
    reference = HERE.parent/'AF3_results_S1/ref/5g04.cif'
    assert SHA(reference) == 'b90a3ccecd6cb8485511fbcffd9037a00a37c304f4a0e51eb0285d84ae2c3b3e'
    old_path = BASE/'01_human_factorial_12_jobs.json'
    assert SHA(old_path) == 'ad58af96ee3b6e141dd1ff40dd7a30432b333496147ad83af29ca9a0949a7c89'
    block = gemmi.cif.read(str(reference)).sole_block()
    structure = gemmi.make_structure_from_block(block)
    ref = parse_structure(block)
    deposited = {r[0]: ''.join(gemmi.cif.as_string(r[1]).split()).upper()
                 for r in block.find(['_entity_poly.entity_id', '_entity_poly.pdbx_seq_one_letter_code_can'])}
    peptide = structure[0]['S']
    residues = [r for r in peptide if 828 <= r.seqid.num <= 837]
    offsets = {r.seqid.num-r.label_seq for r in residues}
    assert offsets == {666} and len(residues) == 10
    seq = deposited[residues[0].entity_id]
    start, end, offset = 818, 847, 666
    extended = seq[start-offset-1:end-offset]
    assert len(extended) == 30
    assert extended == 'SSYLEEQKPKRAALSDITNSFNKMNKQEGM'
    assert extended[10:20] == 'RAALSDITNS'
    assert all(seq[r.label_seq-1] == gemmi.find_tabulated_residue(r.name).one_letter_code for r in residues)
    old_jobs = json.loads(old_path.read_text())
    jobs = []
    for job in old_jobs:
        if not job['name'].startswith(('H0_', 'H1_')):
            continue
        new = copy.deepcopy(job)
        new['name'] = job['name'].replace('H0_baseline', 'L0_Hsl1_818_847').replace('H1_add_APC1', 'L1_Hsl1_818_847_APC1')
        assert new['sequences'][0]['proteinChain']['sequence'] == extended[10:20]
        new['sequences'][0]['proteinChain']['sequence'] = extended
        assert new['sequences'][1:] == job['sequences'][1:]
        assert new['modelSeeds'] == job['modelSeeds']
        jobs.append(new)
    assert len(jobs) == len({j['name'] for j in jobs}) == 6
    assert {sum(len(x['proteinChain']['sequence'])*x['proteinChain']['count'] for x in j['sequences']) for j in jobs} == {713, 2657}
    jobs_path = OUT/'03_extended_Hsl1_6_jobs.json'
    jobs_path.write_text(json.dumps(jobs, indent=2)+'\n')
    (OUT/'Hsl1_818_847.fasta').write_text('>5G04_entity15_auth818_847|deposited_construct_not_asserted_wildtype\n'+extended+'\n')

    rows, archives = [], []
    cdc_ids = list(range(168, 472))
    assert all(i in ref['R'] for i in cdc_ids)
    for seed in (1, 2, 3):
        path = args.downloads/f'fold_h1_add_apc1_seed{seed}.zip'
        archives.append(dict(root='downloads', relative_path=path.name, sha256=SHA(path)))
        with zipfile.ZipFile(path) as z:
            for sample in range(5):
                member = f'fold_h1_add_apc1_seed{seed}_model_{sample}.cif'
                raw = z.read(member)
                model = parse_structure(gemmi.cif.read_string(raw.decode()).sole_block())
                assert ''.join(r['aa'] for r in model['A'].values()) == extended[10:20]
                rot, shift = fit(coords(model['B'], cdc_ids), coords(ref['R'], cdc_ids))
                independent = SVDSuperimposer()
                independent.set(coords(ref['R'], cdc_ids), coords(model['B'], cdc_ids))
                independent.run()
                ir, it = independent.get_rotran()
                assert np.max(np.abs(rot-ir)) < 1e-10 and np.max(np.abs(shift-it)) < 1e-10
                assert 'OXT' in model['A'][10]['atoms'] and 'OXT' not in ref['S'][837]['atoms']
                for auth in range(828, 838):
                    xyz = coords(model['A'], [auth-827], ('N','CA','C','O'))@rot+shift
                    target = coords(ref['S'], [auth], ('N','CA','C','O'))
                    rows.append(dict(seed=seed, sample=sample, auth_residue=auth,
                                     amino_acid=ref['S'][auth]['aa'], backbone_pose_rmsd_A=rmsd(xyz,target),
                                     model_member=member, model_sha256=hashlib.sha256(raw).hexdigest()))
    write_csv(OUT/'H1_per_residue_diagnostic.csv', rows)
    diagnosis = dict(models=15, fit='CDC20 CA168–471, one transform for every chain, no local peptide fit',
                     per_residue={str(i): summary([r['backbone_pose_rmsd_A'] for r in rows if r['auth_residue']==i]) for i in range(828,838)},
                     final_Ser837_has_OXT_models=15, reference_Ser837_has_OXT=False,
                     interpretation='Displacement is observed; a contribution from artificial peptide boundaries remains a hypothesis, not a demonstrated cause.',
                     archives=archives)
    (OUT/'diagnosis.json').write_text(json.dumps(diagnosis,indent=2)+'\n')
    protocol = dict(
        question='Does extending the deposited Hsl1 construct restore APC10 contacts without changing receptor composition or evaluation criteria?',
        design='Follow-up selected after inspecting the original pilot; not a prospective replication of that pilot.',
        conditions={'L0':'Hsl1 deposited818–847 + full humanCDC20/APC10', 'L1':'L0 + full humanAPC1'},
        changed_factor='Hsl1 boundaries only: deposited828–837 (10aa) to818–847 (30aa), ten residues on each side; the original core is identical.',
        sequence=extended, deposited_entity='5G04 entity15', auth_first=start, auth_last=end, model_to_auth_offset=start-1,
        matched_original_jobs={j['name']: old['name'] for j, old in zip(jobs,[j for j in old_jobs if j['name'].startswith(('H0_','H1_'))])},
        model_seeds=[1,2,3], samples_per_seed=5, jobs=6, nominal_models=30,
        templates='Enabled identically; no supplied coordinates, restraints, mutations or ranking-based model exclusion.',
        primary_criteria_inherited_from='apc10_scaffold/protocol.json',
        primary_criteria_sha256=SHA(BASE/'protocol.json'),
        primary='CDC20 CA168–471 fit; Hsl1828–831 backbone RMSD<=2A AND APC10 CA30–150 pose RMSD<=5A AND >=4of8 original native residue pairs recovered at4A.',
        contact_mapping='New peptide model index = auth residue−817; old index = auth−827. Compare exactly the same original 8 pairs; do not include new contacts in the denominator.',
        repeatability='>=3of5 samples passing in >=2of3 seeds, descriptive only; all30 samples reported.',
        interpretation_rules=[
            'If both L0 and L1 improve, peptide boundaries can explain part of the original technical failure; do not attribute this to APC1 alone.',
            'If only L1 passes reproducibly, report that the longer construct plus APC1 supports the human control geometry; no native-species causal claim.',
            'If neither passes, report this targeted attempt as unsuccessful; do not change thresholds or expand allele calculations on this basis.',
            'Templates enabled and boundary change are technical reconstruction checks, not binding-affinity or Emi2 inhibitory-function tests.'],
        exit_rule='One six-job boundary comparison, then inspect all results before considering any further composition.',
        literature=[dict(url='https://pmc.ncbi.nlm.nih.gov/articles/PMC12401543/', locator='Results / Design of D-box peptides',
                         used_for='D-box tail and flanking positions8–12 contact APC10; supports testing construct boundaries, does not establish that these flanks rescue AF3.')],
        status='prepared_not_submitted')
    (OUT/'protocol.json').write_text(json.dumps(protocol,indent=2,ensure_ascii=False)+'\n')
    receipt = dict(created_at=datetime.datetime.now(datetime.timezone.utc).isoformat(), status='prepared_not_submitted',
                   code_sha256=SHA(Path(__file__)), imported_analysis_code_sha256=SHA(HERE/'analyze_apc10_pilot.py'),
                   input_jobs_sha256=SHA(old_path), reference_sha256=SHA(reference), jobs_sha256=SHA(jobs_path),
                   environment=dict(python=sys.version, platform=platform.platform(), gemmi=gemmi.__version__,numpy=np.__version__),
                   checks=dict(original_core_identical=True, full_receptor_inputs_unchanged=True, seeds_matched=True,
                               reference_mapping_verified=True, independent_Kabsch_agrees_all15=True, all6_jobs_below5000tokens=True))
    (OUT/'preparation_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(dict(status=receipt['status'], jobs=6, peptide=extended, per_residue=diagnosis['per_residue'])))


if __name__ == '__main__':
    main()
