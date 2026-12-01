"""Read the complete, frozen MD series; retain all pairings and both starts.

Descriptive analysis only. Run on the data-owning server; no GPU simulation.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
from statistics import mean, median

import numpy as np

PAIRS = ('VV', 'VN', 'NV', 'NN')
METRICS = ('dbox_pose_rmsd_A', 'cdc20_core_rmsd_A',
           'native_atom_contact_fraction', 'site549_sidechain_min_A',
           'variant549_to_291_sidechain_min_A', 'temperature_K', 'potential_kj_mol')

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def stats(v):
    return {'median': median(v), 'mean': mean(v), 'min': min(v), 'max': max(v)}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--out', type=Path, help='Write reproduced reports here; leave source reports untouched')
    a = parser.parse_args()
    w = a.work.resolve()
    cfg = json.loads((w/'config.json').read_text())
    md = cfg['md']
    plan = json.loads((w/'plan.json').read_text())
    config_sha = sha(w/'config.json')
    assert config_sha == plan['config_sha256']
    cutoff = md['production_ns']*1000*md['analysis_discard_fraction']
    midpoint = (cutoff+md['production_ns']*1000)/2
    from openmm import XmlSerializer, unit, app
    from md_gpu import Geometry
    trajectories, all_frames, provenance = [], {}, []
    for task in plan['md']:
        ref, pair, seed = task['reference'], task['pair'], task['seed']
        key = (ref, pair, seed)
        assert key not in all_frames
        directory = w/'md_runs'/ref/pair/f'seed{seed}'/'production'
        run = json.loads((directory/'run.json').read_text())
        assert run['state'] == 'complete' and run['config_sha256'] == config_sha
        assert run['integrated_ns'] == md['production_ns'] and run['restraint_in_production'] == 0
        with (directory/'geometry.csv').open() as f:
            frames = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
        assert len(frames) == round(md['production_ns']*1000/md['report_interval_ps'])
        assert all(math.isfinite(v) for frame in frames for v in frame.values())
        times = [f['production_time_ps'] for f in frames]
        assert all(t2 > t1 for t1, t2 in zip(times, times[1:]))
        assert times[-1] == md['production_ns']*1000
        retained = [f for f in frames if f['production_time_ps'] >= cutoff]
        early = [f for f in retained if f['production_time_ps'] <= midpoint]
        late = [f for f in retained if f['production_time_ps'] > midpoint]
        base = w/'md_prepared'/ref/pair
        keys = json.loads((base/'atom_map.json').read_text())
        pdb = app.PDBFile(str(base/'solvated.pdb'))
        geom = Geometry(keys, pdb.positions.value_in_unit(unit.nanometer), cfg)
        state = XmlSerializer.deserialize((directory/'final_state.xml').read_text())
        final = geom.measure(state.getPositions().value_in_unit(unit.nanometer),
                             np.asarray(state.getPeriodicBoxVectors().value_in_unit(unit.nanometer)))
        deviations = {k: abs(v-frames[-1][k]) for k, v in final.items()}
        assert max(deviations.values()) < 1e-6, (key, deviations)
        row = {'reference': ref, 'pair': pair, 'seed': seed,
               'retained_frames': len(retained), 'native_atom_pairs': len(geom.native_pairs),
               'endpoint_metric_max_abs_difference': max(deviations.values()),
               'full_temperature_K': stats([f['temperature_K'] for f in frames]),
               'metrics': {m: stats([f[m] for f in retained]) for m in METRICS},
               'late_minus_early_median': {m: median([f[m] for f in late])-median([f[m] for f in early]) for m in METRICS},
               'site549_contact_occupancy': {str(c): mean([f[f'site549_contact_le_{c:g}A'] for f in retained]) for c in md['sidechain_cutoffs_A']}}
        trajectories.append(row)
        all_frames[key] = frames
        provenance.append({'run_work_relative': str(directory.relative_to(w)),
                           'sha256': {name: sha(directory/name) for name in ('run.json','geometry.csv','final_state.xml')},
                           'prepared_work_relative': str(base.relative_to(w)),
                           'prepared_file_sha256': {name: sha(base/name) for name in ('prepared.json','atom_map.json','solvated.pdb')}})
    assert len(trajectories) == 16
    groups = []
    for ref in md['reference_ids']:
        for pair in PAIRS:
            g = [r for r in trajectories if r['reference'] == ref and r['pair'] == pair]
            assert len(g) == len(md['velocity_seeds']) == 2
            groups.append({'reference': ref, 'pair': pair, 'trajectories': 2,
                           'dbox_median_A_range': [min(r['metrics']['dbox_pose_rmsd_A']['median'] for r in g), max(r['metrics']['dbox_pose_rmsd_A']['median'] for r in g)],
                           'contact_fraction_mean_range': [min(r['metrics']['native_atom_contact_fraction']['mean'] for r in g), max(r['metrics']['native_atom_contact_fraction']['mean'] for r in g)],
                           'native_contact_counts': sorted({r['native_atom_pairs'] for r in g}),
                           'site549_contact_occupancy_range': {str(c): [min(r['site549_contact_occupancy'][str(c)] for r in g), max(r['site549_contact_occupancy'][str(c)] for r in g)] for c in md['sidechain_cutoffs_A']},
                           'variant549_to_291_min_A': min(r['metrics']['variant549_to_291_sidechain_min_A']['min'] for r in g)})
    contrasts = []
    for ref in md['reference_ids']:
        for seed in md['velocity_seeds']:
            bypair = {r['pair']: r for r in trajectories if r['reference'] == ref and r['seed'] == seed}
            for mixed, parent in [('VN','VV'), ('NV','NN')]:
                contrasts.append({'reference': ref, 'seed': seed, 'comparison': mixed+' minus '+parent,
                                  'dbox_median_delta_A': bypair[mixed]['metrics']['dbox_pose_rmsd_A']['median']-bypair[parent]['metrics']['dbox_pose_rmsd_A']['median'],
                                  'retained_contact_mean_delta': bypair[mixed]['metrics']['native_atom_contact_fraction']['mean']-bypair[parent]['metrics']['native_atom_contact_fraction']['mean']})
    result = {'config_sha256': config_sha, 'script_sha256': sha(Path(__file__)),
              'analysis_window_ps': [cutoff, md['production_ns']*1000], 'early_late_boundary_ps': midpoint,
              'trajectories': trajectories, 'groups': groups, 'directional_contrasts': contrasts,
              'provenance': provenance, 'environment': {'python': platform.python_version(), 'numpy': np.__version__},
              'limits': ['No affinity, inhibitory-function, equivalence or convergence claim.',
                         'Two short velocity repeats per start; all frames correlated and no framewise significance tests.',
                         'RMSD is relative to each prepared start after Cdc20 alignment, not relative to5G04.',
                         'Native atom contacts differ between systems; fractional contact retention is not binding energy.',
                         'Endpoint check verifies file/metric consistency using the same geometry implementation, not independent validation.',
                         'No V590M/ZBR, Anapc10 or completeAPC/C examined.']}
    out = a.out.resolve() if a.out else w/'reports'
    out.mkdir(parents=True,exist_ok=True)
    (out/'md_interpretation.json').write_text(json.dumps(result, indent=2)+'\n')
    with (out/'md_four_pairs_by_start.csv').open('w', newline='') as f:
        names = ['reference','pair','trajectories','dbox_median_A_min','dbox_median_A_max','contact_fraction_mean_min','contact_fraction_mean_max','native_contact_counts','site549_4A_occupancy_min','site549_4A_occupancy_max','variant549_to_291_min_A']
        writer = csv.DictWriter(f, fieldnames=names); writer.writeheader()
        for r in groups:
            writer.writerow({'reference':r['reference'],'pair':r['pair'],'trajectories':2,
                             'dbox_median_A_min':r['dbox_median_A_range'][0],'dbox_median_A_max':r['dbox_median_A_range'][1],
                             'contact_fraction_mean_min':r['contact_fraction_mean_range'][0],'contact_fraction_mean_max':r['contact_fraction_mean_range'][1],
                             'native_contact_counts':';'.join(map(str,r['native_contact_counts'])),
                             'site549_4A_occupancy_min':r['site549_contact_occupancy_range']['4.0'][0],
                             'site549_4A_occupancy_max':r['site549_contact_occupancy_range']['4.0'][1],
                             'variant549_to_291_min_A':r['variant549_to_291_min_A']})
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    metrics = [('dbox_pose_rmsd_A','D-box RMSD to start (Å)'), ('cdc20_core_rmsd_A','Cdc20 core RMSD (Å)'),
               ('native_atom_contact_fraction','Retained initial atom contacts'), ('site549_sidechain_min_A','549 side chain to Cdc20 (Å)')]
    colors = dict(zip(PAIRS,['#4477aa','#ee6677','#228833','#aa3377']))
    fig, axes = plt.subplots(4,2,figsize=(12,11),sharex=True,constrained_layout=True)
    for col,ref in enumerate(md['reference_ids']):
        for row,(metric,label) in enumerate(metrics):
            ax=axes[row,col]
            for pair in PAIRS:
                for n,seed in enumerate(md['velocity_seeds']):
                    frames=all_frames[(ref,pair,seed)]
                    ax.plot([f['production_time_ps']/1000 for f in frames],[f[metric] for f in frames],color=colors[pair],linestyle='-' if n==0 else '--',alpha=.7,lw=.8,label=pair if n==0 else None)
            ax.axvspan(0,cutoff/1000,color='gray',alpha=.13)
            ax.set_ylabel(label);ax.grid(alpha=.15)
            if row==0: ax.set_title(ref+' starting structure')
            if row==2: ax.set_ylim(0,1.03)
            if row==3:
                ax.axhline(4,color='black',ls=':',lw=.9);ax.set_xlabel('Production time (ns)')
    axes[0,0].legend(ncol=4,fontsize=8)
    fig.suptitle('All16 trajectories; solid/dashed = velocity repeats; shaded first0.4ns excluded',fontsize=12)
    fig.savefig(out/'md_timecourses.png',dpi=180);fig.savefig(out/'md_timecourses.svg');plt.close(fig)
    print(json.dumps({'groups':groups,'endpoint_checks_passed':len(trajectories),'output':'reports/md_interpretation.json'}))

if __name__ == '__main__':
    main()
