#!/usr/bin/env python3
"""Reconcile the retained Figure S2 JSON with explicitly enumerated saved AF3 models.
No prediction, fitting, docking or MD is performed. Existing coordinates are read only.
"""
import argparse, collections, hashlib, json, platform, sys
from pathlib import Path
import numpy as np

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def read_atoms(path):
    lines=path.read_text().splitlines(); headers=[]; start=None
    for i,line in enumerate(lines):
        if line.startswith('_atom_site.'):headers.append(line.split('.',1)[1])
        elif headers:start=i;break
    if start is None:raise ValueError(path)
    ix={h:i for i,h in enumerate(headers)};out=collections.defaultdict(lambda:collections.defaultdict(list));seq=collections.defaultdict(dict)
    for line in lines[start:]:
        if line.startswith(('#','loop_','_')):break
        if not line.strip():continue
        fields=line.split()
        assert len(fields)==len(headers),(path,line)
        if fields[ix['group_PDB']]!='ATOM' or fields[ix['type_symbol']] in ['H','D']:continue
        chain=fields[ix['auth_asym_id' if 'auth_asym_id' in ix else 'label_asym_id']]
        pos=int(fields[ix['auth_seq_id' if 'auth_seq_id' in ix else 'label_seq_id']])
        seq[chain][pos]=fields[ix['label_comp_id']]
        out[chain][pos].append([float(fields[ix[k]]) for k in ['Cartn_x','Cartn_y','Cartn_z']])
    return {c:{r:np.array(v) for r,v in rs.items()} for c,rs in out.items()},seq

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--repo',type=Path,required=True);ap.add_argument('--audit',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    src=a.repo/'Interface_variability/partner_distance_to_emi2_muts.json';legacy=json.loads(src.read_text());data=json.loads(a.audit.read_text());report={'inputs':{'legacy_json_sha256':sha(src),'model_audit_sha256':sha(a.audit)},'metric':'Within each model: minimum Euclidean distance from all heavy atoms of partner residue to all heavy atoms of Emi2 residues 549 or 590 (CIF 15 and 56), then median across the explicitly listed models.','screens':{},'source_plot_parameters':{'sigma_A':4.5,'floor':.04,'moving_average_residues':5,'smoothing_rule':'Convolution with equal weights, zero padding at array edges; suppress smoothed values at positions with zero unsmoothed proximity.','red_marker_y':.06,'selection_inference':'Numerical reconciliation does not establish the missing historical execution log.'}}
    membership=[];profiles={}
    for screen,protein,offset,positions in [('S1','Cdc20',0,[291]),('S2b','Apc2',219,[632,654])]:
        selected=sorted([m for m in data['models'] if m['screen']==screen and m['primary_ge_0_5']],key=lambda m:(m['job'],m['sample']))
        profiles_this=[];allkeys=sorted(map(int,legacy[protein]['dist']));site_rows=[]
        for m in selected:
            path=a.repo/m['CIF'];assert sha(path)==m['CIF_sha256'],str(path)
            assert sha(a.repo/m['confidence_JSON'])==m['confidence_JSON_sha256']
            atoms,seq=read_atoms(path);assert len(atoms['A'])==141
            assert set([15,56])<=set(atoms['A'])
            query=np.concatenate([atoms['A'][15],atoms['A'][56]],axis=0)
            d={r+offset:float(np.sqrt(((xyz[:,None,:]-query[None,:,:])**2).sum(axis=2)).min()) for r,xyz in atoms['B'].items()}
            assert set(d)==set(allkeys),(screen,m['model_key'])
            profiles_this.append([d[k] for k in allkeys]);membership.append({k:m[k] for k in ['screen','job','emi2','apc','seed','sample','model_key','CIF','CIF_sha256','confidence_JSON','confidence_JSON_sha256','primary_pair']})
            membership[-1]['Figure_S2_representative']=m['sample']==0
            site_rows.append({'model_key':m['model_key'],'sites':{str(p):{'distance_A':d[p],'residue_name':seq['B'][p-offset]} for p in positions},'Emi2_549':seq['A'][15],'Emi2_590':seq['A'][56]})
        matrix=np.array(profiles_this);representatives=np.array([m['sample']==0 for m in selected]);old=np.array([legacy[protein]['dist'][str(k)] for k in allkeys]);rmedian=np.median(matrix[representatives],axis=0);amedian=np.median(matrix,axis=0);error=np.abs(rmedian-old)
        assert error.max()<1e-4,(screen,float(error.max()))
        jobs=collections.Counter(m['job'] for m in selected);assert set(jobs.values())=={5}
        assert int(representatives.sum())==legacy[protein]['n_seeds']
        pairing_counts=collections.Counter((m['emi2'],m['apc']) for m in selected)
        site_summary={}
        for pos in positions:
            j=allkeys.index(pos);v=matrix[:,j];rv=matrix[representatives,j]
            assert min(v)>4
            site_summary[str(pos)]={'legacy_A':float(old[j]),'sample0_median_A':float(rmedian[j]),'all_selected_median_A':float(amedian[j]),'all_selected_min_A':float(min(v)),'all_selected_max_A':float(max(v)),'sample0_min_A':float(min(rv)),'sample0_max_A':float(max(rv)),'models_with_distance_le_4A':int(np.count_nonzero(v<=4))}
        rawprox=np.exp(-old/4.5);rawprox[rawprox<.04]=0
        smoothed=np.convolve(rawprox,np.ones(5)/5,mode='same');smoothed[rawprox<=0]=0
        report['screens'][screen]={'protein':protein,'selected_models':len(selected),'unique_selected_coordinates':len(set(m['coordinate_sha256'] for m in selected)),'sequence_pair_seed_jobs':len(jobs),'sample0_representatives':int(representatives.sum()),'models_per_selected_job':5,'per_pairing_counts':{'/'.join(k):{'models':v,'representatives':v//5} for k,v in pairing_counts.items()},'compared_residues':len(allkeys),'full_profile_max_absolute_error_A':float(error.max()),'full_profile_allclose_at_1e_4A':True,'all_models_vs_representative_profile_max_difference_A':float(np.max(np.abs(amedian-rmedian))),'unsmoothed_residue_medians_le_4A':int(np.sum(old<=4)),'smoothed_curve_max':float(max(smoothed)),'transformed_4A_line':float(np.exp(-4/4.5)),'variable_sites':site_summary}
        profiles[protein]={'positions':allkeys,'legacy_dist_A':old.tolist(),'reconstructed_sample0_dist_A':rmedian.tolist(),'all_selected_dist_A':amedian.tolist(),'model_keys':[m['model_key'] for m in selected],'per_model_dist_A':matrix.tolist(),'site_rows':site_rows}
    s3=[m for m in data['models'] if m['screen']=='S3']
    for m in s3:
        assert sha(a.repo/m['CIF'])==m['CIF_sha256']
        assert sha(a.repo/m['confidence_JSON'])==m['confidence_JSON_sha256']
    report['S3_count_check']={'stored_model_files':len(s3),'unique_coordinates':len(set(m['coordinate_sha256'] for m in s3)),'unique_canonical_input_seed_sets':len(set(m['input_run_sha256'] for m in s3)),'selected':sum(m['primary_ge_0_5'] for m in s3),'source_CIF_and_confidence_hashes_verified':True}
    report['figure_source_sha256']={name:sha(a.repo/'Figures'/name) for name in ['make_supp_subs_vs_interface.py','Figure_S_subs_vs_interface.png','Figure_S_subs_vs_interface.svg']}
    (a.out/'sampling_audit.json').write_text(json.dumps(report,indent=2)+'\n');(a.out/'model_membership.json').write_text(json.dumps(membership,indent=2)+'\n');(a.out/'distance_profiles.json').write_text(json.dumps(profiles,indent=2)+'\n');(a.out/'runtime.json').write_text(json.dumps({'python':sys.version,'executable':sys.executable,'numpy':np.__version__,'platform':platform.platform(),'historical_environment':'not reconstructed'},indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
