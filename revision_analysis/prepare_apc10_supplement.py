"""Assemble already-computed APC10 controls; no structure predictions are run."""
from pathlib import Path
import csv
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'apc10_scaffold' / 'supplement'
INPUTS = [ROOT / 'apc10_scaffold/analysis/pilot_per_model.csv',
          ROOT / 'apc10_scaffold/peptide_context/analysis/per_model.csv']
ORDER = ['H0_baseline', 'H1_add_APC1', 'H2_add_APC3_dimer', 'H3_add_both',
         'L0_Hsl1_818_847', 'L1_Hsl1_818_847_APC1']
LABELS = ['H0: 10 aa, baseline', 'H1: 10 aa, +APC1',
          'H2: 10 aa, +APC3 dimer', 'H3: 10 aa, +APC1/APC3 dimer',
          'L0: 30 aa, baseline', 'L1: 30 aa, +APC1']
METRICS = ['dbox_backbone_pose_rmsd_A', 'apc10_core_pose_rmsd_A',
           'hsl1_apc10_native_contact_recovery']

def collect():
    import statistics
    rows = []
    for p in INPUTS:
        with p.open() as f:
            rows.extend(csv.DictReader(f))
    assert len(rows) == 90
    assert len({(r['condition'], r['seed'], r['sample']) for r in rows}) == 90
    summary = []
    for condition, label in zip(ORDER, LABELS):
        group = [r for r in rows if r['condition'] == condition]
        assert len(group) == 15
        counts = []
        for seed in [1, 2, 3]:
            subset = [r for r in group if int(r['seed']) == seed]
            assert len(subset) == 5
            count = 0
            for r in subset:
                passed = (float(r[METRICS[0]]) <= 2 and float(r[METRICS[1]]) <= 5
                          and float(r[METRICS[2]]) >= .5)
                assert passed == (r['pass_primary'].lower() == 'true')
                count += passed
            counts.append(count)
        s = {'condition': condition, 'label': label, 'n': 15,
             'passes': sum(counts), 'passes_by_seed': counts,
             'repeatability_pass': sum(c >= 3 for c in counts) >= 2}
        for m in METRICS:
            values = [float(r[m]) for r in group]
            s[m] = {'median': statistics.median(values), 'min': min(values), 'max': max(values)}
        summary.append(s)
    assert [s['passes'] for s in summary] == [0, 1, 0, 0, 0, 0]
    assert not any(s['repeatability_pass'] for s in summary)
    return rows, summary

def plot():
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    rows, summary = collect()
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / 'Table_S3_summary.json').open('w') as f:
        json.dump(summary, f, indent=2)
    with (OUT / 'Table_S3_per_model.csv').open('w') as f:
        cols = ['condition', 'seed', 'sample'] + METRICS + ['pass_primary']
        w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore'); w.writeheader(); w.writerows(rows)
    plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, axes = plt.subplots(3, 1, figsize=(7.1, 7.0), sharex=True, layout='constrained')
    colors = ['#0072B2', '#D55E00', '#009E73']; markers = ['o', 's', '^']
    ylabels = ['D-box backbone pose RMSD (Å)', 'APC10-core pose RMSD (Å)',
               'Reference contact pairs recovered (%)']
    for panel, (ax, metric, ylabel) in enumerate(zip(axes, METRICS, ylabels)):
        for i, condition in enumerate(ORDER):
            group = [r for r in rows if r['condition'] == condition]
            for seed in [1, 2, 3]:
                sub = sorted([r for r in group if int(r['seed']) == seed], key=lambda r:int(r['sample']))
                x = i + (seed-2)*.20 + np.linspace(-.055, .055, len(sub))
                y = [float(r[metric])*(100 if panel == 2 else 1) for r in sub]
                ax.scatter(x, y, s=24, c=colors[seed-1], marker=markers[seed-1],
                           edgecolors='white', linewidths=.3, alpha=.9)
            med = summary[i][metric]['median'] * (100 if panel == 2 else 1)
            ax.plot([i-.32, i+.32], [med, med], color='#202020', linewidth=1.6)
        cutoff = [2, 5, 50][panel]
        ax.axhline(cutoff, color='#777777', linestyle='--', linewidth=.8)
        ax.set_ylabel(ylabel)
        ax.text(-.12, 1.01, 'ABC'[panel], transform=ax.transAxes, fontweight='bold', fontsize=12)
        ax.grid(axis='y', alpha=.17)
        if panel == 0:
            ax.set_yscale('log'); ax.set_ylim(.45, 110)
            ax.set_yticks([.5, 1, 2, 5, 10, 20, 50, 100], labels=['0.5','1','2','5','10','20','50','100'])
        elif panel == 1: ax.set_ylim(-3, 100)
        else: ax.set_ylim(-4, 105)
        ax.set_xlim(-.6, 5.6)
    axes[-1].set_xticks(range(6), ['H0', 'H1', 'H2', 'H3', 'L0', 'L1'])
    axes[-1].set_xlabel('Condition (composition defined in Table S3)')
    fig.legend(handles=[Line2D([0],[0],color=c,marker=m,linestyle='',label=f'Seed {i+1}')
                        for i,(c,m) in enumerate(zip(colors,markers))],
               loc='outside upper center', ncol=3, frameon=False)
    fig.savefig(OUT/'Figure_S4_APC10_controls.png', dpi=240)
    fig.savefig(OUT/'Figure_S4_APC10_controls.svg')
    plt.close(fig)
    manifest = {'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                'inputs': [{'path':str(p.relative_to(ROOT)), 'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in INPUTS],
                'rows':90, 'conditions':6, 'criteria_checked_against_stored_calls':True,
                'software':{'python':sys.version,'numpy':np.__version__,'matplotlib':matplotlib.__version__}}
    (OUT/'manifest.json').write_text(json.dumps(manifest, indent=2))
    print(json.dumps({'rows':90,'passes':[s['passes'] for s in summary],'output':str(OUT)}))

def pdf():
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image, PageBreak
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.units import mm
    summary = json.loads((OUT/'Table_S3_summary.json').read_text())
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle(name='BodySmall', fontName='Helvetica', fontSize=9.1, leading=12.1, spaceAfter=8))
    styles.add(ParagraphStyle(name='CellSmall', fontName='Helvetica', fontSize=8.1, leading=10.3))
    styles.add(ParagraphStyle(name='CaptionSmall', fontName='Helvetica', fontSize=8.5, leading=11.3, spaceAfter=7))
    P = lambda t: Paragraph(t, styles['BodySmall'])
    C = lambda t: Paragraph(t, styles['CellSmall'])
    def value(s, m, factor=1):
        v=s[m]
        return f"{v['median']*factor:.2f}<br/>[{v['min']*factor:.2f}-{v['max']*factor:.2f}]" if factor==1 else f"{v['median']*100:.1f}<br/>[{v['min']*100:.1f}-{v['max']*100:.1f}]"
    story=[Paragraph('APC10 reconstruction controls', styles['Title']),
           P('Supplementary material for the APC/C-Emi2 study'),
           Paragraph('Table S3. Structural-context and peptide-boundary controls', styles['Heading2']),
           P('All conditions contained full-length human CDC20 and APC10. H0-H3 used yeast Hsl1 residues 828-837 (10 aa); H1 added full-length APC1, H2 added two full-length APC3 chains, and H3 added both. L0 and L1 were targeted follow-ups using Hsl1 residues 818-847 (30 aa), without or with APC1, respectively. Each condition contained three seeds with five diffusion samples per seed. Templates were enabled throughout. These are technical reconstruction controls against PDB 5G04, not native Emi2 binding or inhibition assays.')]
    data=[[C('Condition'), C('D-box pose RMSD<br/>(Å)'), C('APC10 pose RMSD<br/>(Å)'), C('Contact recovery<br/>(%)'), C('Primary pass'), C('Passes by seed<br/>(1 / 2 / 3)')]]
    for s in summary:
        data.append([C(s['label']),C(value(s,METRICS[0])),C(value(s,METRICS[1])),C(value(s,METRICS[2],100)),C(f"{s['passes']}/15"),C(' / '.join(map(str,s['passes_by_seed'])))])
    table=Table(data,colWidths=[103,81,81,76,57,65],repeatRows=1,hAlign='LEFT')
    table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#E9EEF3')),('VALIGN',(0,0),(-1,-1),'TOP'),('BOTTOMPADDING',(0,0),(-1,-1),8),('TOPPADDING',(0,0),(-1,-1),8),('LINEBELOW',(0,0),(-1,0),.7,colors.HexColor('#65758B')),('LINEBELOW',(0,1),(-1,-1),.3,colors.HexColor('#D5DAE1'))]))
    story += [table, Spacer(1,10),
              P('Values are medians [minimum-maximum] across all 15 models per condition. Every chain was transformed by one common fit of CDC20 C-alpha residues 168-471 onto 5G04; APC10 and Hsl1 were not fitted separately. D-box RMSD uses Hsl1 residues 828-831 (N, C-alpha, C, O); APC10 RMSD uses C-alpha residues 30-150. Contact recovery refers to the same eight reference heavy-atom residue-pair contacts between Hsl1 residues 833-837 and APC10, using a 4 Å cutoff in both the reference and the predictions.'),
              P('The prespecified primary criteria were D-box RMSD &lt;=2 Å, APC10 pose RMSD &lt;=5 Å and recovery of at least 4/8 reference contact pairs. All three had to be met. The descriptive repeatability criterion required at least 3/5 passing samples in at least 2/3 seeds; no condition met it. Samples from a seed are correlated. L0/L1 were designed after inspecting H0-H3; the original criteria were retained unchanged. These geometric thresholds are not functional cutoffs.'),
              P('APC1 improved approximate APC10 placement in the 10-aa control: 10/15 H1 models had APC10 pose RMSD &lt;=5 Å. In an explicitly exploratory contact-cutoff analysis, relaxing the predicted contact threshold to 5 Å gave 10/15 H1 models passing the combined geometry test (2/5, 4/5, 4/5 by seed). This post hoc result does not replace the primary 4 Å result. Extending Hsl1 did not improve the primary outcome.'),
              PageBreak(), Paragraph('Figure S4. Geometry of all 90 control models',styles['Heading2']),
              Image(str(OUT/'Figure_S4_APC10_controls.png'),width=180*mm,height=180*mm*7.0/7.1),
              Paragraph('All 90 models are shown, with 15 models per condition. Symbols and colours identify the three input seeds; each contributes five diffusion samples. Black horizontal bars show medians. Panels show (Å) D-box backbone pose RMSD on a logarithmic axis, (B) APC10-core pose RMSD, and (C) recovery of the eight reference contact pairs. Dashed lines mark the three primary thresholds; a model had to satisfy all three simultaneously. All coordinates use the same CDC20 fit, without additional peptide or APC10 fitting. H0-H3 use the 10-aa Hsl1 peptide; L0/L1 use the 30-aa peptide. Condition compositions and the unchanged repeatability criterion are defined in Table S3.',styles['CaptionSmall'])]
    path=OUT/'Supplementary_APC10_controls.pdf'
    doc=SimpleDocTemplate(str(path),pagesize=A4,rightMargin=20*mm,leftMargin=20*mm,topMargin=17*mm,bottomMargin=17*mm)
    doc.build(story)
    print(path)

if __name__=='__main__':
    {'plot':plot,'pdf':pdf}[sys.argv[1]]()
