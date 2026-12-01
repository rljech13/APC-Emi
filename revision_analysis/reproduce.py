"""Reproduce finished revision summaries without launching predictions or MD."""
import argparse,hashlib,json,subprocess,sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1];HERE=Path(__file__).resolve().parent
def run(script,*args):
    print('Running '+script,flush=True)
    result=subprocess.run([sys.executable,str(ROOT/script),*map(str,args)],cwd=ROOT,capture_output=True,text=True)
    logs=HERE/'reproduction_logs';logs.mkdir(exist_ok=True)
    (logs/(Path(script).stem+'.log')).write_text(result.stdout+'\n'+result.stderr)
    if result.returncode:
        print((result.stdout+'\n'+result.stderr)[-2500:],file=sys.stderr)
        raise subprocess.CalledProcessError(result.returncode,script)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--with-controls',action='store_true');p.add_argument('--coordinates',action='store_true');a=p.parse_args()
    run('revision_analysis/threshold_sensitivity/analyse_thresholds.py')
    run('revision_analysis/pairing_results/summarise_pairings.py')
    run('revision_analysis/pairing_results/plot_pairings.py')
    run('revision_analysis/pairing_results/prepare_supplement.py')
    run('revision_analysis/check_static_model_robustness.py')
    run('revision_analysis/figure2_revision/make_figure2_revised.py')
    run('revision_analysis/figureS1_revision/revise_figure_s1.py','render')
    run('revision_analysis/figureS1_revision/revise_figure_s1.py','pdf')
    run('revision_analysis/figureS2_sampling/audit_figure_s2.py','--repo',ROOT,'--audit',HERE/'inputs/audited_model_data.json','--out',HERE/'figureS2_sampling/reproduced')
    if a.with_controls:
        run('revision_analysis/analyze_apc10_pilot.py','--downloads',ROOT/'revision_data/apc10')
        run('revision_analysis/analyze_apc10_peptide_context.py','--downloads',ROOT/'revision_data/apc10')
        run('revision_analysis/prepare_apc10_supplement.py','plot')
        run('revision_analysis/prepare_apc10_supplement.py','pdf')
        run('revision_analysis/pending_controls/analyse_new_controls.py','--downloads',ROOT/'revision_data/new_controls')
        run('revision_analysis/pending_controls/prepare_control_tables.py')
    if a.coordinates:
        out=HERE/'coordinate_reproduction';out.mkdir(exist_ok=True)
        (out/'2rt9.cif').write_bytes((HERE/'inputs/2rt9.cif').read_bytes())
        run('revision_analysis/audit_models.py','--repo',ROOT,'--out',out)
    t=json.loads((HERE/'threshold_sensitivity/threshold_analysis.json').read_text())
    pair=json.loads((HERE/'pairing_results/pairing_summary.json').read_text())
    s2=json.loads((HERE/'figureS2_sampling/reproduced/sampling_audit.json').read_text())
    assert len(pair['rows'])==12
    for screen,n in [('S1',45),('S2b',50)]:
        assert next(r for r in t['summaries'] if r['screen']==screen and r['threshold']==.5)['selected_models']==n
        assert s2['screens'][screen]['selected_models']==n
    print('Reproduced Table S1 / Figures 2, S1, S2, S5 and sensitivity summaries. All numeric assertions passed.')
if __name__=='__main__':main()
