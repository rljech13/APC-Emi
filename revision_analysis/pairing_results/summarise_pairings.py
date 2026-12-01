"""Prepare four-pairing summaries from the existing model audit."""
from pathlib import Path
from statistics import median
import csv
import hashlib
import json
import platform
import sys

ROOT = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
AUDIT = REPO / 'revision_analysis/inputs/audited_model_data.json'
PAIRINGS = [('dval', 'dval'), ('dval', 'dnai'), ('dnai', 'dval'), ('dnai', 'dnai')]

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def dump(name, obj):
    (ROOT / name).write_text(json.dumps(obj, ensure_ascii=False, indent=2) + '\n')

def summary(rows, field):
    values = [r[field] for r in rows]
    assert values and all(v is not None for v in values)
    return {'n': len(values), 'median': median(values), 'min': min(values), 'max': max(values)}

assert digest(AUDIT) == 'a8aa652acbd1c5768708f5771cad879621ce9ac05c03c560d3ef89ca5225ef6a'
dump('analysis_start.json', {'script_sha256': digest(Path(__file__)), 'input_sha256': digest(AUDIT),
                            'python': sys.version, 'platform': platform.platform()})
data = json.loads(AUDIT.read_text())
for row in data['models']:
    cf, cif = REPO / row['confidence_JSON'], REPO / row['CIF']
    assert digest(cf) == row['confidence_JSON_sha256']
    assert digest(cif) == row['CIF_sha256']
    raw = json.loads(cf.read_text())
    assert raw['chain_pair_iptm'][0][1] == row['pair_AB']
    if row['screen'] != 'S3':
        assert raw['chain_pair_iptm'][0][2] == row['pair_AC']

rows_out, points, models_export = [], [], []
for screen in ['S1', 'S2b']:
    for emi, apc in PAIRINGS:
        models = [r for r in data['models'] if (r['screen'], r['emi2'], r['apc']) == (screen, emi, apc)]
        selected = [r for r in models if r['primary_pair'] >= .5]
        assert len(models) == 15 and {r['seed'] for r in models} == {1, 2, 3}
        label = ('V' if emi == 'dval' else 'N') + '/' + ('V' if apc == 'dval' else 'N')
        for partner, chain in ([('Cdc20', 'B')] if screen == 'S1' else [('Anapc2', 'B'), ('Anapc11', 'C')]):
            residue = 549 if screen == 'S1' else 590
            row = {'screen': screen, 'pairing': label, 'emi2': emi, 'partner_set': apc,
                   'partner': partner, 'selected_models': len(selected),
                   'contributing_seeds': len({r['seed'] for r in selected}),
                   'all_models': 15, 'all_seeds': 3,
                   'filter_pair': 'Emi2–Cdc20' if screen == 'S1' else 'Emi2–Anapc11',
                   'score_all': summary(models, 'pair_A' + chain),
                   'whole_chain_min_A': summary(selected, f'min_A{chain}_A'),
                   'variant_residue': residue,
                   'variant_any_A': summary(selected, f'd{residue}_{chain}_any_A'),
                   'variant_sidechain_A': summary(selected, f'd{residue}_{chain}_sidechain_A'),
                   'sidechain_contacts_le4': sum(r[f'd{residue}_{chain}_sidechain_A'] <= 4 for r in selected),
                   'sidechain_contacts_le5': sum(r[f'd{residue}_{chain}_sidechain_A'] <= 5 for r in selected)}
            rows_out.append(row)
            points.extend({'screen': screen, 'partner': partner, 'pairing': label, 'seed': r['seed'],
                           'sample': r['sample'], 'score': r['pair_A' + chain],
                           'selected_by_primary_pair': r['primary_pair'] >= .5,
                           'model_key': r['model_key']} for r in models)
        models_export.extend({k: v for k, v in r.items() if k not in ['CIF', 'confidence_JSON']} for r in models)

s1 = [r for r in rows_out if r['screen'] == 'S1']
assert [r['selected_models'] for r in s1] == [15, 5, 10, 15]
assert sum(r['sidechain_contacts_le4'] for r in s1) == 0
assert sum(r['sidechain_contacts_le5'] for r in s1) == 20
notes = {
    'score_selection': 'All 15 models per pairing, including those below the operational cutoff.',
    'distance_selection': 'Only primary-pair score >=0.50: S1 Emi2–Cdc20, S2b Emi2–Anapc11. The same S2b subset is used for Anapc2 and Anapc11.',
    'distance_definition': 'Per-model minimum heavy-atom distances, then median and range across the indicated models. Whole-chain minima include all supplied Emi2 residues; residue-specific side-chain minima exclude backbone atoms on Emi2.',
    'replication': '3 seeds × 5 correlated diffusion samples; no biological replicates or equivalence test.',
    'missing_interfaces': 'No distance summary is interpreted for Anapc10 or Anapc1.',
    'species_scope': 'Sequence comparisons: D. valentini, D. r. nairensis, D. mixta. Saved S1/S2b/S3 structural screens: only D. valentini and D. r. nairensis. Ala590 in D. mixta was not structurally assessed.',
    'structural_limitations': 'All saved S2b structures lack explicit Zn. Partial models and scores do not determine binding affinity or APC/C inhibition.',
    'source_of_geometry': 'Previously audited per-model table; distances were not independently recomputed in this turn.',
}
dump('pairing_summary.json', {'rows': rows_out, 'pairing_order': [r['pairing'] for r in s1],
                              'notes': notes, 'input_sha256': digest(AUDIT)})
dump('iptm_plot_points.json', points)
dump('models_used.json', models_export)
with (ROOT / 'pairing_summary.csv').open('w', newline='') as f:
    fields = list(rows_out[0])
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    for r in rows_out:
        writer.writerow({k: json.dumps(v) if isinstance(v, dict) else v for k, v in r.items()})
with (ROOT / 'iptm_plot_points.csv').open('w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=list(points[0]))
    writer.writeheader()
    writer.writerows(points)
dump('analysis_receipt.json', {'script_sha256': digest(Path(__file__)), 'audit_sha256': digest(AUDIT),
                              'verified_confidence_JSONs': 180, 'verified_CIF_hashes': 180,
                              'unique_models_summarised': 120, 'plotted_metric_values': len(points),
                              'summary_rows': len(rows_out), 'new_predictions': False,
                              'S1_contacts_549_SC_at4_A': 0, 'S1_contacts_549_SC_at5_A': 20,
                              'outputs': {name: digest(ROOT / name) for name in ['pairing_summary.json', 'iptm_plot_points.json', 'models_used.json', 'pairing_summary.csv', 'iptm_plot_points.csv']}})
print(json.dumps(rows_out, ensure_ascii=False, indent=2))
