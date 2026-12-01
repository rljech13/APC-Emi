#!/usr/bin/env python3
"""Recalculate saved AF3 confidence and geometry, without modifying research inputs."""
from pathlib import Path
import argparse,json,hashlib,re,sys,platform,csv,collections,itertools
import numpy as np
import gemmi
from scipy.spatial.distance import cdist
from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
p=argparse.ArgumentParser()
p.add_argument('--repo',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(name,obj):(a.out/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
def csvout(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (a.out/name).open('w') as h:
        w=csv.DictWriter(h,fieldnames=keys);w.writeheader();w.writerows(rows)
def seq(c):return gemmi.one_letter_code([r.name for r in c if gemmi.find_tabulated_residue(r.name).is_amino_acid()]).upper()
def data(c):
    atoms=[(r,a) for r in c for a in r if a.element.atomic_number>1]
    return {'xyz':np.array([[x.pos.x,x.pos.y,x.pos.z] for r,x in atoms]),
            'res':np.array([r.seqid.num for r,x in atoms]),'name':np.array([x.name for r,x in atoms]),
            'plddt':np.array([x.b_iso for r,x in atoms]),'aa':{r.seqid.num:r.name for r in c}}
def min_d(d,e,mask=None):
    x=d['xyz'] if mask is None else d['xyz'][mask]
    return float(cdist(x,e['xyz']).min()) if len(x) and len(e['xyz']) else None
def fit(P,Q,trim=False):
    keep=np.arange(len(P))
    for it in range(6 if trim else 1):
        pc=P[keep].mean(0);qc=Q[keep].mean(0);U,S,Vt=np.linalg.svd((P[keep]-pc).T@(Q[keep]-qc))
        R=Vt.T@np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))])@U.T
        dev=np.linalg.norm((P-pc)@R.T+qc-Q,axis=1)
        nk=np.where(dev<max(2.,2*np.sqrt(np.mean(dev[keep]**2))))[0]
        if not trim or len(nk)<50 or np.array_equal(nk,keep):break
        keep=nk
    # refit on the final retained set, including at iteration limit
    pc=P[keep].mean(0);qc=Q[keep].mean(0);U,S,Vt=np.linalg.svd((P[keep]-pc).T@(Q[keep]-qc))
    R=Vt.T@np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))])@U.T
    dev=np.linalg.norm((P-pc)@R.T+qc-Q,axis=1)
    return R,pc,qc,float(np.sqrt(np.mean(dev[keep]**2))),len(keep)
aligner=Align.PairwiseAligner(mode='global',open_gap_score=-11,extend_gap_score=-1)
aligner.substitution_matrix=substitution_matrices.load('BLOSUM62')
def residue_pairs(c,t):
    cr=[r for r in c if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
    tr=[r for r in t if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
    al=aligner.align(seq(c),seq(t))[0]
    return [(cr[qs+k],tr[ts+k]) for (qs,qe),(ts,te) in zip(*al.aligned) for k in range(qe-qs)]
def xyz(at):return np.array([at.pos.x,at.pos.y,at.pos.z])
def ca_pairs(c,t):
    return [(r,s) for r,s in residue_pairs(c,t) if r.find_atom('CA','*') and s.find_atom('CA','*')]
refpath=a.repo/'AF3_results_S1/ref/5g04.cif';ref=gemmi.read_structure(str(refpath))
refR=ref[0]['R'];refS={r.seqid.num:r for r in ref[0]['S']}
refL=ref[0]['L'];refLdata=data(refL);refLCOM=refLdata['xyz'].mean(0)
ref_emireceptor={int(x) for x in refLdata['res'][np.any(cdist(refLdata['xyz'],data(ref[0]['S'])['xyz'])<=4.,axis=1)]}
zref=gemmi.read_structure(str(a.out/'2rt9.cif')) if (a.out/'2rt9.cif').exists() else None
models=[];pairs=[];jobs=[];inputs=[];manifest=[];checks=[];maps={};duplicate_groups=collections.defaultdict(list)
filecache={}
for screen in ['S1','S2b','S3']:
    for job in sorted((a.repo/f'AF3_results_{screen}').glob('s*seed*')):
        match=re.search(r'emi2(dval|dnai)_apc(dval|dnai)_seed(\d+)',job.name);emi,apc,seed=match.groups();seed=int(seed)
        reqpath=next(job.glob('*job_request.json'));req=json.loads(reqpath.read_text());req=req[0] if isinstance(req,list) else req
        prot=[s['proteinChain']['sequence'] for s in req['sequences'] if 'proteinChain'in s]
        ions=sum(s['ion']['count'] for s in req['sequences'] if 'ion'in s and s['ion']['ion']=='ZN')
        jobseqhash=hashlib.sha256(json.dumps({'proteins':prot,'ions':ions},sort_keys=True).encode()).hexdigest()
        runkey=hashlib.sha256(json.dumps({'input':jobseqhash,'seeds':req.get('modelSeeds')},sort_keys=True).encode()).hexdigest()
        manifest.append({'role':'request','path':str(reqpath.relative_to(a.repo)),'sha256':digest(reqpath)})
        expected={'A':('Emi2',emi,535,675)}
        if screen=='S1':expected.update({'B':('Cdc20',apc,1,454),'C':('Anapc10',apc,1,185)})
        if screen=='S2b':expected.update({'B':('Anapc2',apc,220 if apc=='dval' else 1,767 if apc=='dval' else 548),'C':('Anapc11',apc,1,84)})
        if screen=='S3':expected.update({'B':('Anapc1',apc,950,1250)})
        for i,s in enumerate(prot):
            ch=chr(65+i);gene,allele,lo,hi=expected[ch]
            src=list((a.repo/'Fasta'/gene).glob(f'{gene}_{allele.capitalize()}_AAseq*.fasta'))
            src=sorted(src,key=lambda x:('_v2'in x.name,len(x.name)))[0]
            refseq=str(next(SeqIO.parse(src,'fasta')).seq)
            intended=refseq[lo-1:hi]
            inputs.append({'screen':screen,'job':job.name,'emi2':emi,'apc':apc,'seed':seed,'actual_seed':','.join(map(str,req.get('modelSeeds',[]))),'chain':ch,'protein':gene,'length':len(s),'range_in_saved_FASTA':f'{lo}-{hi}','request_matches_FASTA_slice':s==intended,'sequence_sha256':hashlib.sha256(s.encode()).hexdigest(),'source_FASTA':str(src.relative_to(a.repo)),'source_FASTA_sha256':digest(src),'Zn_requested':ions,'templates_enabled':req['sequences'][i]['proteinChain'].get('useStructureTemplate'),'input_run_sha256':runkey})
            filecache[src]=digest(src)
        cf=sorted(job.glob('*model_*.cif'))
        checks.append({'check':'five_samples_per_job','job':job.name,'passed':len(cf)==5,'detail':str(len(cf))})
        for path in cf:
            idx=int(re.search(r'_(\d+)\.cif$',path.name)[1]);confpath=job/f'fold_{job.name}_summary_confidences_{idx}.json'
            conf=json.loads(confpath.read_text());st=gemmi.read_structure(str(path));st.remove_alternative_conformations();chdata={c.name:data(c) for c in st[0] if seq(c)}
            chainseq=[seq(st[0][chr(65+i)]) for i in range(len(prot))]
            coords=[]
            for c in st[0]:
                for r in c:
                    for at in r:coords.append((c.name,r.seqid.num,r.name,at.name,round(at.pos.x,3),round(at.pos.y,3),round(at.pos.z,3)))
            cohash=hashlib.sha256(json.dumps(coords).encode()).hexdigest()
            duplicate_groups[cohash].append(f'{job.name}:{idx}')
            zn=sum(at.element.name=='Zn' for c in st[0] for r in c for at in r)
            meta={'screen':screen,'job':job.name,'emi2':emi,'apc':apc,'seed':seed,'sample':idx,'model_key':f'{job.name}:{idx}','input_run_sha256':runkey,'coordinate_sha256':cohash,'CIF':str(path.relative_to(a.repo)),'confidence_JSON':str(confpath.relative_to(a.repo)),'CIF_sha256':digest(path),'confidence_JSON_sha256':digest(confpath),'sequence_matches_request':chainseq==prot,'Zn_requested':ions,'Zn_in_CIF':zn}
            row={**meta,**{k:conf.get(k) for k in ['iptm','ptm','ranking_score','has_clash','fraction_disordered','num_recycles']}}
            for i,j in itertools.combinations(range(len(prot)),2):
                ca,cb=chr(65+i),chr(65+j);da,db=chdata[ca],chdata[cb];D=cdist(da['xyz'],db['xyz'])
                ci,cj=np.where(D<=4.);pr={**meta,'chain_pair':ca+cb,'pair_iptm':conf['chain_pair_iptm'][i][j],'pae_min_forward_A':conf['chain_pair_pae_min'][i][j],'pae_min_reverse_A':conf['chain_pair_pae_min'][j][i],'min_heavy_A':float(D.min()),'heavy_atom_pairs_le4':len(ci),'residues_first_le4':len(set(da['res'][ci])),'residues_second_le4':len(set(db['res'][cj])),'atom_pairs_lt1_5':int((D<1.5).sum()),'mean_plddt_contact_first':float(da['plddt'][np.unique(ci)].mean()) if len(ci) else None,'mean_plddt_contact_second':float(db['plddt'][np.unique(cj)].mean()) if len(cj) else None,'contacts_first_residues':';'.join(map(str,sorted(set(map(int,da['res'][ci]))))),'contacts_second_residues':';'.join(map(str,sorted(set(map(int,db['res'][cj])))))}
                pairs.append(pr)
                row['pair_'+ca+cb]=pr['pair_iptm'];row['min_'+ca+cb+'_A']=pr['min_heavy_A'];row['pae_'+ca+cb+'_forward_A']=pr['pae_min_forward_A']
                if ca=='A':
                    for full in [548,549,551,590]:
                        rr=full-534;rm=da['res']==rr;sc=rm&~np.isin(da['name'],['N','CA','C','O','OXT'])
                        row[f'd{full}_{cb}_any_A']=float(D[rm].min());row[f'd{full}_{cb}_sidechain_A']=float(D[sc].min())
                    zm=(da['res']>=66)&(da['res']<=114)
                    row[f'ZBR_{cb}_min_A']=float(D[zm].min())
                    for variant in ([291] if screen=='S1' and cb=='B' else [413,435] if screen=='S2b' and cb=='B' else []):
                        vm=db['res']==variant
                        for full in [549,590]:
                            rm=da['res']==full-534
                            row[f'variant{full}_to_{cb}{variant}_any_A']=float(D[rm][:,vm].min())
                            sm=rm&~np.isin(da['name'],['N','CA','C','O','OXT'])
                            tm=vm&~np.isin(db['name'],['N','CA','C','O','OXT'])
                            row[f'variant{full}_to_{cb}{variant}_sc_A']=float(D[sm][:,tm].min())
            A=chdata['A']
            for label,lo,hi in [('Dbox',548,551),('ZBR',600,648),('RL',658,675)]:
                mask=(A['res']>=lo-534)&(A['res']<=hi-534)
                row['plddt_'+label]=float(A['plddt'][mask].mean())
            for full in [549,590]:row[f'plddt_{full}']=float(A['plddt'][A['res']==full-534].mean())
            if screen=='S1':
                q=st[0]['B'];mapping=ca_pairs(q,refR)
                P=np.array([xyz(r['CA'][0]) for r,s in mapping]);Q=np.array([xyz(s['CA'][0]) for r,s in mapping])
                R,pc,qc,rms,n=fit(P,Q,True);dif=[]
                for rn,hn in [(14,828),(15,829),(16,830),(17,831)]:
                    r={r.seqid.num:r for r in st[0]['A']}[rn]
                    for atom in ['N','CA','C','O']:dif.append(np.linalg.norm((xyz(r[atom][0])-pc)@R.T+qc-xyz(refS[hn][atom][0])))
                row['Cdc20_CA_fit_RMSD_A']=rms;row['Cdc20_CA_fit_n']=n;row['Dbox_bb_RMSD_A']=float(np.sqrt(np.mean(np.square(dif))))
                C=chdata['C'];row['Anapc10_COM_displacement_A']=float(np.linalg.norm((C['xyz'].mean(0)-pc)@R.T+qc-refLCOM))
                # Native-like co-receptor patch overlap in mapped homologous residues
                cdp=ca_pairs(st[0]['C'],refL);mp={r.seqid.num:s.seqid.num for r,s in cdp}
                D=cdist(C['xyz'],A['xyz']);mask=(A['res']>=14)&(A['res']<=23)
                contacted=set(C['res'][np.any(D[:,mask]<=4.,axis=1)])
                row['Anapc10_reference_patch_overlap']=len({mp[x] for x in contacted if x in mp}&ref_emireceptor)
            if zref:
                zchain=zref[0]['A'];subset=gemmi.Chain('Z')
                for rr in st[0]['A']:
                    if 66<=rr.seqid.num<=114:subset.add_residue(rr)
                mapping=ca_pairs(subset,zchain);P=np.array([xyz(r['CA'][0]) for r,s in mapping]);Q=np.array([xyz(s['CA'][0]) for r,s in mapping])
                if len(P)>=30:
                    _,_,_,rms,n=fit(P,Q);row['ZBR_local_CA_RMSD_2RT9_A']=rms;row['ZBR_CA_pairs_2RT9']=n
            row['primary_pair']=row['pair_AC'] if screen=='S2b' else row['pair_AB']
            row['primary_ge_0_5']=row['primary_pair']>=.5
            row['Dbox_geometry_lt2']=row.get('Dbox_bb_RMSD_A',1e10)<2 if screen=='S1' else None
            models.append(row)
            manifest += [{'role':'coordinates','path':meta['CIF'],'sha256':meta['CIF_sha256']},{'role':'confidence','path':meta['confidence_JSON'],'sha256':meta['confidence_JSON_sha256']}]
        jobs.append({'screen':screen,'job':job.name,'emi2':emi,'apc':apc,'seed':seed,'actual_seed':req.get('modelSeeds'),'input_sha256':jobseqhash,'input_run_sha256':runkey,'Zn_requested':ions,'models':len(cf)})
        print(screen,job.name,flush=True)
for path,sha in filecache.items():manifest.append({'role':'source_FASTA','path':str(path.relative_to(a.repo)),'sha256':sha})
# Descriptive summaries preserve model-level and seed-level quantities separately.
def vals(rs,key):return [float(x[key]) for x in rs if x.get(key) is not None]
def stats(v):
    return {'n':len(v),'median':float(np.median(v)) if v else None,'min':min(v) if v else None,'max':max(v) if v else None,'mean':float(np.mean(v)) if v else None,'sd':float(np.std(v,ddof=1)) if len(v)>1 else None}
groups=collections.defaultdict(list)
for r in models:groups[r['screen'],r['emi2'],r['apc']].append(r)
summaries=[];geometry=[];seeds=[];sens=[]
for (screen,emi,apc),rs in groups.items():
    good=[r for r in rs if r['primary_ge_0_5']]
    seedmeans=[np.mean([r['primary_pair'] for r in rs if r['seed']==s]) for s in sorted({r['seed'] for r in rs})]
    su={'screen':screen,'emi2':emi,'apc':apc,'stored_models':len(rs),'unique_coordinates':len({r['coordinate_sha256'] for r in rs}),'seeds':len({r['input_run_sha256'] for r in rs}),'above_0_5_models':len(good),'seeds_with_above_0_5':len({r['seed'] for r in good}),'Zn':rs[0]['Zn_in_CIF'],**{'score_'+k:v for k,v in stats(vals(rs,'primary_pair')).items()},'seed_mean_score_sd':float(np.std(seedmeans,ddof=1)),'canonical_Dbox_models':sum(r.get('Dbox_geometry_lt2') or False for r in rs) if screen=='S1' else None}
    summaries.append(su)
    metrics=[k for k in rs[0] if k.startswith(('d549_','d590_','ZBR_','plddt_'))]+(['Dbox_bb_RMSD_A','Anapc10_COM_displacement_A'] if screen=='S1' else [])
    for selection,subset in [('all',rs),('primary_pair_ge0.50',good)]:
        for metric in metrics:geometry.append({'screen':screen,'emi2':emi,'apc':apc,'selection':selection,'metric':metric,**stats(vals(subset,metric))})
    for threshold in [.3,.4,.5,.55,.6,.7,.8]:
        sel=[r for r in rs if r['primary_pair']>=threshold];sens.append({'screen':screen,'emi2':emi,'apc':apc,'threshold':threshold,'models_selected':len(sel),'seeds_with_selected':len({r['seed'] for r in sel}),'selected_Dbox_lt2':sum(r.get('Dbox_geometry_lt2') or False for r in sel) if screen=='S1' else None})
    for seed in sorted({r['seed'] for r in rs}):
        sub=[r for r in rs if r['seed']==seed]
        seeds.append({'screen':screen,'emi2':emi,'apc':apc,'seed':seed,'models':len(sub),'above_0_5':sum(r['primary_ge_0_5'] for r in sub),'score_mean':float(np.mean(vals(sub,'primary_pair'))),'score_sd':float(np.std(vals(sub,'primary_pair'),ddof=1)),'Dbox_RMSD_mean_A':float(np.mean(vals(sub,'Dbox_bb_RMSD_A'))) if screen=='S1' else None,'input_run_sha256':sub[0]['input_run_sha256']})
pairsummary=[]
for key,rs in itertools.groupby(sorted(pairs,key=lambda r:(r['screen'],r['emi2'],r['apc'],r['chain_pair'])),lambda r:(r['screen'],r['emi2'],r['apc'],r['chain_pair'])):
    rs=list(rs);screen,emi,apc,pair=key
    for metric in ['pair_iptm','min_heavy_A','pae_min_forward_A','pae_min_reverse_A','mean_plddt_contact_first','mean_plddt_contact_second']:
        pairsummary.append({'screen':screen,'emi2':emi,'apc':apc,'pair':pair,'metric':metric,**stats(vals(rs,metric))})
# Compare recalculated confidence/distances with original saved CSVs.
bykey={(r['screen'],r['job'],r['sample']):r for r in models}
comparison=[]
for screen,filename in [('S1','AF3_S1_confidence_table.csv'),('S2b','AF3_S2b_model_table.csv'),('S3','AF3_S3_model_table.csv')]:
    path=a.repo/f'AF3_results_{screen}'/filename
    manifest.append({'role':'legacy_table','path':str(path.relative_to(a.repo)),'sha256':digest(path)})
    rows=list(csv.DictReader(path.open()))
    fields={'pair_iptm_emi2_cdc20':'pair_AB'} if screen=='S1' else {'pair_AB':'pair_AB'}
    if screen=='S2b':fields.update({'pair_AC':'pair_AC','d_549_Apc2':'d549_B_any_A','dsc_549_Apc2':'d549_B_sidechain_A','d_590_Apc2':'d590_B_any_A','d_590_Apc11':'d590_C_any_A','dsc_590_Apc11':'d590_C_sidechain_A','d_ZBR_Apc2':'ZBR_B_min_A','d_ZBR_Apc11':'ZBR_C_min_A'})
    if screen=='S3':fields.update({'d_590_Apc1':'d590_B_any_A','d_ZBR_Apc1':'ZBR_B_min_A'})
    for old,new in fields.items():
        dif=[]
        for r in rows:
            cur=bykey[screen,r['job'],int(r.get('model_index',r.get('model')))]
            dif.append(abs(float(r[old])-cur[new]))
        comparison.append({'screen':screen,'legacy_column':old,'recalculated_column':new,'rows':len(dif),'max_abs_difference':max(dif),'within_rounding_0_011':max(dif)<=.011})
# S1 original geometry selection must match recalculated confidence selection, otherwise flag.
checks += [{'check':'all_model_sequences_match_requests','passed':all(r['sequence_matches_request'] for r in models),'detail':str(len(models))},
           {'check':'all_requests_match_named_FASTA_slices','passed':all(r['request_matches_FASTA_slice'] for r in inputs),'detail':str(len(inputs))},
           {'check':'legacy_numbers_reproduced_within_rounding','passed':all(r['within_rounding_0_011'] for r in comparison),'detail':json.dumps(comparison)},
           {'check':'S1_geometry_and_score_selections_agree','passed':all(r['Dbox_geometry_lt2']==r['primary_ge_0_5'] for r in models if r['screen']=='S1'),'detail':'RMSD <2 A is an audit definition, not evidence of affinity.'}]
summary={'models_stored':len(models),'unique_coordinates':len(duplicate_groups),'jobs_stored':len(jobs),'unique_input_seed_runs':len({j['input_run_sha256'] for j in jobs}),'screens':[{'screen':s,'stored':sum(r['screen']==s for r in models),'unique_coordinates':len({r['coordinate_sha256'] for r in models if r['screen']==s}),'unique_input_seed_runs':len({j['input_run_sha256'] for j in jobs if j['screen']==s})} for s in ['S1','S2b','S3']],'duplicates':[v for v in duplicate_groups.values() if len(v)>1],'checks':checks,'legacy_comparison':comparison,'combination_summary':summaries,'limitations':['This audit verifies saved inputs, outputs and calculated geometry, not correctness of gene reconstruction from genomic/RNA reads.','No affinity or functional inhibition is inferred from ipTM or static distances.','Threshold sensitivity is descriptive and is not used to choose a threshold that favors a conclusion.','3 numeric seeds are reused across allele combinations; algorithmic samples are not biological replicates.','S2b omits explicit Zn atoms; whether this changes the geometry requires a controlled rerun.','S3 duplicate coordinates/input-seed runs must not be counted twice.']}
csvout('models.csv',models);csvout('pairs.csv',pairs);csvout('combinations.csv',summaries);csvout('geometry.csv',geometry);csvout('seeds.csv',seeds);csvout('input_audit.csv',inputs);csvout('threshold_sensitivity.csv',sens);csvout('pair_summary.csv',pairsummary)
dump('audit_summary.json',summary);dump('audit_data.json',{'models':models,'pairs':pairs,'combinations':summaries,'geometry':geometry,'seeds':seeds,'inputs':inputs,'sensitivity':sens,'pair_summary':pairsummary,'legacy_comparison':comparison})
for refp in [refpath,a.out/'2rt9.cif',a.out/'4ui9.cif']:
    if refp.exists():manifest.append({'role':'reference_structure','path':str(refp.relative_to(a.repo)) if refp.is_relative_to(a.repo) else refp.name,'sha256':digest(refp)})
dump('input_manifest.json',manifest)
import scipy,Bio
dump('runtime.json',{'python':sys.version,'executable':sys.executable,'platform':platform.platform(),'numpy':np.__version__,'gemmi':gemmi.__version__,'scipy':scipy.__version__,'biopython':Bio.__version__,'command':'audit_models.py --repo <existing-APC-Emi> --out <audit-output>','new_AF3_predictions':False})
print(json.dumps({k:v for k,v in summary.items() if k in ['models_stored','unique_coordinates','jobs_stored','unique_input_seed_runs','screens']},indent=2))
print('CHECKS',[(c['check'],c['passed']) for c in checks if not c['check']=='five_samples_per_job'])
