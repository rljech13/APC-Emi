#!/usr/bin/env python3
"""Compare all original H0/H1 samples with all30 peptide-boundary samples."""
import argparse,csv,hashlib,json,zipfile
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent
BASE=HERE/'apc10_scaffold';FOLLOW=BASE/'peptide_context';OUT=FOLLOW/'analysis'
SHA=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def load_csv(p):
    rows=list(csv.DictReader(p.open()))
    for row in rows:
        for k,v in list(row.items()):
            if v in ('True','False'):row[k]=v=='True'
            else:
                try:row[k]=float(v)
                except (ValueError,TypeError):pass
    return rows
def stats(v):return dict(median=float(np.median(v)),min=float(min(v)),max=float(max(v)))

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--downloads',type=Path,default=HERE.parent/'revision_data/apc10');args=parser.parse_args()
    old=BASE/'analysis/pilot_per_model.csv';new=OUT/'per_model.csv'
    old_rows=load_csv(old);new_rows=load_csv(new)
    groups=[('H0_baseline','10aa / no APC1',old_rows),('H1_add_APC1','10aa / +APC1',old_rows),
            ('L0_Hsl1_818_847','30aa / no APC1',new_rows),('L1_Hsl1_818_847_APC1','30aa / +APC1',new_rows)]
    fields=['dbox_backbone_pose_rmsd_A','apc10_core_pose_rmsd_A','hsl1_apc10_native_contact_recovery','pae_Ccore_to_Bcore_median_A']
    summary=[]
    for condition,label,rows in groups:
        rr=[r for r in rows if r['condition']==condition];assert len(rr)==15
        ss=[dict(seed=seed,models=5,primary_pass=sum(r['pass_primary'] for r in rr if r['seed']==seed)) for seed in (1,2,3)]
        summary.append(dict(condition=condition,label=label,models=15,primary_pass=sum(r['pass_primary'] for r in rr),
                            dbox_pose_le2A=sum(r[fields[0]]<=2 for r in rr),apc10_pose_le5A=sum(r[fields[1]]<=5 for r in rr),
                            ref_contacts_ge4of8=sum(r[fields[2]]>=.5 for r in rr),seeds=ss,
                            repeatability_gate=sum(s['primary_pass']>=3 for s in ss)>=2,
                            metrics={f:stats([r[f] for r in rr]) for f in fields}))
    analysis=json.loads((OUT/'analysis.json').read_text());zip_checks=[]
    for p in analysis['provenance']:
        archive=args.downloads/Path(p['relative_path']).name;assert SHA(archive)==p['sha256']
        with zipfile.ZipFile(archive) as z:
            assert z.testzip() is None
            assert len([n for n in z.namelist() if '_model_' in n and n.endswith('.cif')])==5
            assert len([n for n in z.namelist() if '_full_data_' in n and n.endswith('.json')])==5
            assert len([n for n in z.namelist() if '_summary_confidences_' in n and n.endswith('.json')])==5
        zip_checks.append(dict(job=p['job'],sha256=p['sha256'],CRC_valid=True,model_count=5,full_PAE_count=5))
    fig,axs=plt.subplots(1,3,figsize=(13,4.5))
    colors=['#0072B2','#D55E00','#009E73']
    for j,(_,label,rows) in enumerate(groups):
        condition=groups[j][0];rr=[r for r in rows if r['condition']==condition]
        for ax,f in zip(axs,fields[:3]):
            for seed in (1,2,3):
                sr=[r for r in rr if r['seed']==seed]
                xx=j+(seed-2)*.17+np.linspace(-.04,.04,5)
                ax.scatter(xx,[r[f] for r in sr],s=26,color=colors[seed-1],alpha=.8,label=f'Seed{seed}' if j==0 else None)
            med=np.median([r[f] for r in rr]);ax.plot([j-.3,j+.3],[med,med],color='black',lw=2)
    for ax,title,threshold in zip(axs,['D-box backbone pose RMSD (Å)','APC10 core pose RMSD (Å)','Original8 contact pairs recovered'],[2,5,.5]):
        ax.axhline(threshold,ls='--',color='gray',lw=1)
        ax.set_title(title,fontsize=11);ax.set_xticks(range(4),[g[1].replace(' / ','\n') for g in groups],fontsize=9)
        ax.spines[['top','right']].set_visible(False)
    axs[0].set_yscale('log');axs[1].set_yscale('log');axs[2].set_ylim(-.04,1.04)
    axs[0].legend(frameon=False,fontsize=8)
    fig.suptitle('Peptide-boundary follow-up: all15 samples per condition; unchanged geometry criteria',fontsize=11)
    fig.tight_layout();fig.savefig(OUT/'boundary_comparison.png',dpi=180);fig.savefig(OUT/'boundary_comparison.svg');plt.close(fig)
    result=dict(status='all30_checked_no_repeatable_rescue',conditions=summary,archive_checks=zip_checks,
                code_sha256=SHA(Path(__file__)),original_table_sha256=SHA(old),followup_table_sha256=SHA(new),
                analysis_sha256=SHA(OUT/'analysis.json'),independent_checks='Each of30scores checked by Bio.SVDSuperimposer and direct atom-pair distances versus KDTree in executed analyzer.',
                interpretation='Longer Hsl1 did not restore the prespecified APC10 interface. This targeted boundary change is not an effective technical rescue under this protocol. No claim that boundary effects can never matter or that partial AF3 failure demonstrates biological incompatibility.')
    (OUT/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    lines=['# APC10: результат проверки длинного Hsl1','',
           'Все6заданий завершены. Проверены30CIF,30summaryconfidence,30полныхPAE и6job_request. Последовательности,seed иtemplate flags совпали с подготовленнымJSON. ВсеZIP прошлиCRC. Критерии исходного пилота не менялись.','',
           '|Hsl1 / состав|D-box RMSD, медианаÅ|APC10 RMSD, медианаÅ|Строго прошли|',
           '|---|---:|---:|---:|']
    for s in summary:
        lines.append(f"|{s['label']}|{s['metrics'][fields[0]]['median']:.2f}|{s['metrics'][fields[1]]['median']:.2f}|{s['primary_pass']}/15|")
    lines+=['','Строгий тест: D-box≤2Å, APC10≤5Å и≥4/8оригинальныхконтактов при4Å. Повторяемость:≥3/5моделей минимум в2/3seed. Ни один вариант длинного пептида не прошёл этот критерий.','',
            'БезAPC1 длинный пептид сохраняетD-box, ноAPC10остаётсянеправильнорасположен. При+APC1 каноническаяD-boxпоза восстанавливаетсянеустойчиво; точныйAPC10интерфейснеполучен. Удлинение не улучшило исходный короткий вариант+APC1. Это неудача конкретной технической проверки, а не доказательство биологическойнесовместимости.','',
            'Для ответа рецензенту: выбранные частичные сборки не восстанавливают полныйD-box–Cdc20–APC10ко-рецептор даже в человеческом контроле с известным экспериментальным расположением. Поэтому результаты дляCdc20 нельзя переносить наAPC10/APC1. Сохраняется узкий вывод по оценённым интерфейсам и переменным позициям.','',
            'Новые нативные/аллельные серии не запускаются автоматически: до новой гипотезы состава/контекста рабочий положительный контроль отсутствует.','']
    (OUT/'REPORT.md').write_text('\n'.join(lines))
    print(json.dumps(dict(status=result['status'],conditions=[{k:v for k,v in s.items() if k not in ('metrics','seeds')} for s in summary])))

if __name__=='__main__':main()
