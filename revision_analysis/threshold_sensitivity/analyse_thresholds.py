"""Reaggregate audited per-model measurements; no new structure predictions."""
from pathlib import Path
from collections import defaultdict
import csv
import hashlib
import json
import platform
import statistics
import sys

ROOT = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
AUDIT = REPO / 'revision_analysis/inputs/audited_model_data.json'
THRESHOLDS = [0.30, 0.40, 0.50, 0.55, 0.60, 0.70, 0.80]
PAIRINGS = [('dval', 'dval'), ('dval', 'dnai'), ('dnai', 'dval'), ('dnai', 'dnai')]

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def dump(name, value):
    (ROOT / name).write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n')

def stats(values):
    return {'min': min(values), 'median': statistics.median(values), 'max': max(values)} if values else None

def metric_stats(rows, key):
    return stats([r[key] for r in rows if r.get(key) is not None])

def variable_pair_min(rows, screen):
    fields = (['variant549_to_B291_any_A', 'variant590_to_B291_any_A'] if screen == 'S1' else
              ['variant549_to_B413_any_A', 'variant590_to_B413_any_A',
               'variant549_to_B435_any_A', 'variant590_to_B435_any_A'])
    return min([r[k] for r in rows for k in fields], default=None)

assert digest(AUDIT) == 'a8aa652acbd1c5768708f5771cad879621ce9ac05c03c560d3ef89ca5225ef6a'
data = json.loads(AUDIT.read_text())
dump('execution_start.json', {'script_sha256': digest(Path(__file__)), 'audit_sha256': digest(AUDIT),
                             'python': sys.version, 'platform': platform.platform(),
                             'thresholds': THRESHOLDS, 'comparison': 'stored score >= threshold'})

# Check the archived audit against all saved confidence files and coordinates.
# Geometry is reused from the existing audited table, not independently recalculated here.
verified = []
for row in data['models']:
    cf, coords = REPO / row['confidence_JSON'], REPO / row['CIF']
    assert digest(cf) == row['confidence_JSON_sha256'], str(cf)
    assert digest(coords) == row['CIF_sha256'], str(coords)
    conf = json.loads(cf.read_text())
    primary_index = 2 if row['screen'] == 'S2b' else 1
    assert conf['chain_pair_iptm'][0][primary_index] == row['primary_pair']
    verified.append({'model_key': row['model_key'], 'confidence_sha256': digest(cf),
                     'CIF_sha256': row['CIF_sha256'], 'screen': row['screen'],
                     'primary_pair': row['primary_pair']})

counts, summaries, members = [], [], []
old = {(r['screen'], r['emi2'], r['apc'], r['threshold']): r for r in data['sensitivity']}
for screen in ['S1', 'S2b', 'S3']:
    all_rows = [r for r in data['models'] if r['screen'] == screen]
    assert len(all_rows) == 60
    for threshold in THRESHOLDS:
        selected = [r for r in all_rows if r['primary_pair'] >= threshold]
        for emi, apc in PAIRINGS:
            subset = [r for r in selected if (r['emi2'], r['apc']) == (emi, apc)]
            record = {'screen': screen, 'emi2': emi, 'apc': apc, 'threshold': threshold,
                      'selected_models': len(subset),
                      'seeds_with_selected': len({r['seed'] for r in subset}),
                      'denominator_models': 15, 'denominator_seeds': 3,
                      'unique_coordinates': len({r['coordinate_sha256'] for r in subset}),
                      'unique_input_seed_runs': len({r['input_run_sha256'] for r in subset})}
            prior = old[(screen, emi, apc, threshold)]
            assert record['selected_models'] == prior['models_selected']
            assert record['seeds_with_selected'] == prior['seeds_with_selected']
            counts.append(record)
        record = {'screen': screen, 'threshold': threshold, 'selected_models': len(selected),
                  'seeds_with_selected': len({(r['emi2'], r['apc'], r['seed']) for r in selected}),
                  'unique_input_seed_runs': len({r['input_run_sha256'] for r in selected}),
                  'unique_coordinates': len({r['coordinate_sha256'] for r in selected})}
        if screen == 'S1':
            record.update(Dbox_RMSD_A=metric_stats(selected, 'Dbox_bb_RMSD_A'),
                          Dbox_RMSD_lt2=sum(r['Dbox_bb_RMSD_A'] < 2 for r in selected),
                          sidechain_549_to_Cdc20_A=metric_stats(selected, 'd549_B_sidechain_A'),
                          contacts_549_sidechain_le4=sum(r['d549_B_sidechain_A'] <= 4 for r in selected),
                          variable_pair_min_A=variable_pair_min(selected, screen))
        elif screen == 'S2b':
            record.update(residue_590_to_Anapc11_any_A=metric_stats(selected, 'd590_C_any_A'),
                          sidechain_590_to_Anapc11_A=metric_stats(selected, 'd590_C_sidechain_A'),
                          contacts_590_sidechain_le4=sum(r['d590_C_sidechain_A'] <= 4 for r in selected),
                          variable_pair_min_A=variable_pair_min(selected, screen))
        summaries.append(record)
        members.extend({'screen': screen, 'threshold': threshold, 'model_key': r['model_key'],
                        'score': r['primary_pair'], 'seed': r['seed'], 'emi2': r['emi2'], 'apc': r['apc']}
                       for r in selected)

scores = {}
for screen in ['S1', 'S2b', 'S3']:
    rows = [r for r in data['models'] if r['screen'] == screen]
    scores[screen] = stats([r['primary_pair'] for r in rows])

result = {'audit_sha256': digest(AUDIT), 'thresholds': THRESHOLDS, 'comparison': '>=',
          'pairing_order': PAIRINGS, 'counts': counts, 'summaries': summaries, 'score_ranges': scores,
          'checks': {'confidence_JSONs_verified': len(verified), 'CIF_hashes_verified': len(verified),
                     'historical_count_rows_reproduced': len(counts),
                     'confidence_filter_is_not_a_biological_threshold': True},
          'limitations': ['Geometry is reaggregated from the saved audited per-model measurements.',
                         'Diffusion samples within seeds are correlated; these are not biological replicates.',
                         'No model at >=0.70 in any screen; no inference from empty selected sets.',
                         'S3 contains 60 files but 30 unique coordinate sets and 6 unique input-seed runs.',
                         'All S2b structures lack explicit Zn; threshold sensitivity cannot validate this setup.',
                         'General ipTM guidance does not calibrate this chain-pair cutoff for these constructs.']}
dump('threshold_analysis.json', result)
dump('selected_model_membership.json', members)
dump('verified_sources.json', verified)
for name, rows in [('threshold_counts.csv', counts), ('threshold_summary.csv', summaries)]:
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (ROOT / name).open('w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v) if isinstance(v, dict) else v for k, v in row.items()})
dump('execution_end.json', {'script_sha256': digest(Path(__file__)), 'audit_sha256': digest(AUDIT),
                           'same_script_as_start': digest(Path(__file__)) == json.loads((ROOT / 'execution_start.json').read_text())['script_sha256'],
                           'outputs': {f.name: digest(f) for f in ROOT.iterdir() if f.suffix in {'.json', '.csv'} and f.name != 'execution_end.json'}})
for r in summaries:
    if r['screen'] != 'S3':
        print(json.dumps(r, ensure_ascii=False))
