from pathlib import Path
import hashlib
import json
import sys
import platform
from statistics import median

import matplotlib as mpl
mpl.use('Agg')
mpl.rcParams.update({'font.family': 'DejaVu Sans', 'svg.fonttype': 'none', 'pdf.fonttype': 42,
                     'font.size': 10, 'axes.titlesize': 10.5, 'axes.labelsize': 10.5})
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
inputs = {f.name: digest(f) for f in [Path(__file__), ROOT / 'iptm_plot_points.json']}
(ROOT / 'plot_start.json').write_text(json.dumps(inputs, indent=2) + '\n')
points = json.loads((ROOT / 'iptm_plot_points.json').read_text())
pairings = ['V/V', 'V/N', 'N/V', 'N/N']
colors = ['#0072B2', '#D55E00', '#009E73']
markers = ['o', 's', '^']
panels = [('S1', 'Cdc20'), ('S2b', 'Anapc11'), ('S2b', 'Anapc2')]
fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.65), sharey=True)
fig.subplots_adjust(left=.085, right=.985, top=.84, bottom=.26, wspace=.17)
for ax, (screen, partner) in zip(axes, panels):
    rows = [r for r in points if (r['screen'], r['partner']) == (screen, partner)]
    assert len(rows) == 60
    for i, pairing in enumerate(pairings):
        all_values = [r['score'] for r in rows if r['pairing'] == pairing]
        for seed in [1, 2, 3]:
            samples = sorted([r for r in rows if r['pairing'] == pairing and r['seed'] == seed], key=lambda x: x['sample'])
            assert len(samples) == 5
            xs = [i + (seed - 2) * .22 + (r['sample'] - 2) * .027 for r in samples]
            ax.scatter(xs, [r['score'] for r in samples], s=24, marker=markers[seed - 1],
                       facecolor=colors[seed - 1], edgecolor='white', linewidth=.3, alpha=.9, zorder=3)
        ax.plot([i - .36, i + .36], [median(all_values)] * 2, color='#202020', lw=1.25, zorder=2)
    if partner != 'Anapc2':
        ax.axhline(.5, color='#666666', lw=.9, linestyle=(0, (4, 3)), zorder=1)
    ax.set_title(f'{screen}\nEmi2–{partner}', pad=11, color='black')
    ax.set_xlim(-.55, 3.55)
    ax.set_ylim(0, 1)
    ax.set_yticks([0, .2, .4, .6, .8, 1])
    ax.set_xticks(range(4), pairings)
    ax.set_xlabel('Emi2 / partner set', labelpad=7)
    ax.tick_params(labelsize=9.5)
    ax.grid(axis='y', color='#DDE2E6', lw=.5, zorder=0)
    for side in ['top', 'right']:
        ax.spines[side].set_visible(False)
axes[0].set_ylabel('Chain-pair ipTM')
legend = [Line2D([0], [0], marker=markers[i], color='none', markerfacecolor=colors[i],
                 markeredgecolor='white', markersize=6, label=f'Seed {i + 1}') for i in range(3)]
legend.append(Line2D([0], [0], color='#202020', lw=1.25, label='Median of 15 models'))
fig.legend(handles=legend, loc='lower center', bbox_to_anchor=(.5, .035), ncol=4,
           frameon=False, fontsize=9.2, handlelength=1.5, columnspacing=1.1)
for ext in ['png', 'svg', 'pdf']:
    fig.savefig(ROOT / f'Figure_R2_7_ipTM.{ext}', dpi=400, facecolor='white')
assert inputs == {f.name: digest(f) for f in [Path(__file__), ROOT / 'iptm_plot_points.json']}
(ROOT / 'plot_receipt.json').write_text(json.dumps({'inputs': inputs, 'plotted_metric_values': len(points),
    'unique_models': len({r['model_key'] for r in points}), 'models_per_panel': 60,
    'vertical_jitter': False, 'horizontal_offsets': 'deterministic seed and sample offsets',
    'matplotlib': mpl.__version__, 'python': sys.version, 'platform': platform.platform(),
    'outputs': {f.name: digest(f) for f in ROOT.glob('Figure_R2_7_ipTM.*')}}, indent=2) + '\n')
print('Plotted 180 confidence values from 120 unique models in 3 panels.')
