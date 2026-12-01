"""Evaluate the registered Zn/APC16 controls from saved Server ZIPs; no prediction."""
import argparse,collections,hashlib,itertools,json,statistics,sys,zipfile
from pathlib import Path
import gemmi,numpy as np
from Bio import Align
from Bio.Align import substitution_matrices
from scipy.optimize import linear_sum_assignment

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE.parent))
from analyze_apc10_pilot import parse_structure,fit,rmsd,coords,contacts

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def summary(v):return {'n':len(v),'median':statistics.median(v),'min':min(v),'max':max(v)} if v else None
def pos(a):return np.array([a.pos.x,a.pos.y,a.pos.z])
def parse_merged(block):
    # Experimental mmCIF may split protein and metal records into repeated auth-chain parts.
    # Merge amino-acid parts; an ion-only part must not overwrite its protein chain.
    out={}
    for chain in gemmi.make_structure_from_block(block)[0]:
        for r in chain:
            info=gemmi.find_tabulated_residue(r.name)
            if not info.is_amino_acid():continue
            atoms={a.name:pos(a) for a in r if a.element.atomic_number>1 and a.altloc in ('\0',' ','A')}
            out.setdefault(chain.name,{})[r.seqid.num]={'aa':info.one_letter_code.upper(),'atoms':atoms,'plddt':float(r['CA'][0].b_iso)}
    return out
def metal_check(chains,zinc,sites,offsets):
    """Assign distinct ions to sites; retain every donor distance, not just an average."""
    if len(zinc)!=len(sites):return {'pass':False,'count':len(zinc),'sites':[]}
    costs=np.array([[max(float(np.linalg.norm(x-c['atoms'][atom])) for c,atom in site) for x in zinc] for site in sites])
    rr,cc=linear_sum_assignment(costs);rows=[]
    for i,j in zip(rr,cc):
        ds=[float(np.linalg.norm(zinc[j]-r['atoms'][atom])) for r,atom in sites[i]]
        donors=[]
        for (res,atom),d in zip(sites[i],ds):
            chain,number=next((c,n) for c,rr in chains.items() for n,r in rr.items() if r is res)
            assert res['aa'] in ('C','H')
            donors.append({'chain':chain,'model_residue':number,'full_residue':number+offsets.get(chain,0),'amino_acid':res['aa'],'atom':atom,'distance_A':d})
        rows.append({'site':int(i),'ion':int(j),'donor_distances_A':ds,'donors':donors,'pass':min(ds)>=1.5 and max(ds)<=3.0})
    return {'pass':all(r['pass'] for r in rows),'count':len(zinc),'sites':rows}
def expected_sites(chains,human):
    if human:
        emi=[[(59,'SG'),(62,'SG'),(77,'SG'),(82,'SG')],[(87,'SG'),(90,'SG'),(95,'NE2')]]
    else:
        emi=[[(73,'SG'),(76,'SG'),(91,'SG'),(96,'SG')],[(101,'SG'),(104,'SG'),(109,'NE2'),(114,'SG')]]
    apc=[[(23,'SG'),(26,'SG'),(56,'ND1'),(59,'SG')],[(34,'SG'),(37,'SG'),(44,'SG'),(58,'ND1')],[(51,'SG'),(53,'ND1'),(73,'SG'),(76,'SG')]]
    return [[(chains['A'][i],a) for i,a in site] for site in emi]+[[(chains['C'][i],a) for i,a in site] for site in apc]
def ca(chain,ids):return np.array([chain[i]['atoms']['CA'] for i in ids])
def distance(a,b,sidechain=False):
    exclude={'N','CA','C','O','OXT'} if sidechain else set()
    x=np.array([v for k,v in a['atoms'].items() if k not in exclude]);y=np.array([v for r in b.values() for v in r['atoms'].values()])
    return float(np.linalg.norm(x[:,None,:]-y[None,:,:],axis=2).min())

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--downloads',type=Path,required=True);p.add_argument('--out',type=Path,default=HERE/'analysis');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    protocol=json.loads((HERE/'pre_submission_protocol.json').read_text());jobs=json.loads((HERE/'12_pilot_and_H4_jobs.json').read_text())+json.loads((HERE/'02_extension_9_jobs.json').read_text());reference=gemmi.cif.read(str(HERE.parent/'inputs/9gaw.cif')).sole_block();ref=parse_merged(reference)
    ref5=parse_structure(gemmi.cif.read(str(ROOT/'AF3_results_S1/ref/5g04.cif')).sole_block())
    ref2=gemmi.read_structure(str(HERE.parent/'inputs/2rt9.cif'))[0]['A'];res2=[r for r in ref2 if gemmi.find_tabulated_residue(r.name).is_amino_acid()];seq2=''.join(gemmi.find_tabulated_residue(r.name).one_letter_code for r in res2)
    query=jobs[0]['sequences'][0]['proteinChain']['sequence'];align=Align.PairwiseAligner();align.substitution_matrix=substitution_matrices.load('BLOSUM62');align.open_gap_score=-10;align.extend_gap_score=-.5;align.end_gap_score=0;al=align.align(query,seq2)[0];map2=[(int(i)+1,j) for i,j in zip(*al.indices) if i>=0 and j>=0]
    donor_map2=[{'reference_residue':res2[j].seqid.num,'Emi2_full':i+534} for i,j in map2]
    expected_apc10={(1+q-828,c) for q,c in [(833,87),(834,87),(835,88),(835,89),(836,149),(837,146),(837,147),(837,149)]}
    rows=[];archives=[];missing=[]
    for job in jobs:
        name=job['name'];prefix='fold_'+name.lower();path=a.downloads/(prefix+'.zip')
        if not path.exists():
            candidates=sorted(a.downloads.glob(prefix+' (*).zip'))
            if candidates:path=candidates[0]
            else:missing.append(name);continue
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None
            request=json.loads(z.read(next(n for n in z.namelist() if n.endswith('_job_request.json'))));request=request[0] if isinstance(request,list) else request
            assert request['name']==name and list(map(int,request['modelSeeds']))==list(map(int,job['modelSeeds']))
            assert request['sequences']==job['sequences'],name
            archives.append({'name':name,'file':path.name,'sha256':sha(path),'bytes':path.stat().st_size})
            for sample in range(5):
                bn=prefix+f'_model_{sample}.cif';block=gemmi.cif.read_string(z.read(bn).decode()).sole_block();ch=parse_structure(block);structure=gemmi.make_structure_from_block(block)
                proteins=[s['proteinChain'] for s in job['sequences'] if 'proteinChain' in s];expected=[v['sequence'] for v in proteins for _ in range(v['count'])]
                for index,seq in enumerate(expected):assert ''.join(r['aa'] for r in ch[chr(65+index)].values())==seq
                conf=json.loads(z.read(prefix+f'_summary_confidences_{sample}.json'))
                row={'name':name,'sample':sample,'seed':int(job['modelSeeds'][0]),'cif_sha256':hashlib.sha256(z.read(bn)).hexdigest(),'iptm':conf['iptm'],'pair_AB':conf['chain_pair_iptm'][0][1],'pair_AC':conf['chain_pair_iptm'][0][2],'has_clash':conf.get('has_clash')}
                if name.startswith('H4_'):
                    ids=[i for i in range(168,472) if i in ref5['R']];rot,shift=fit(ca(ch['B'],ids),ca(ref5['R'],ids));mobile=lambda c,ids,names=('CA',):coords(ch[c],ids,names)@rot+shift
                    db=rmsd(mobile('A',range(1,5),('N','CA','C','O')),coords(ref5['S'],range(828,832),('N','CA','C','O')));ap=rmsd(mobile('C',range(30,151)),ca(ref5['L'],range(30,151)));recovery=len(contacts(ch['A'],ch['C'])&expected_apc10)/8
                    row.update(condition='H4_APC16',dbox_pose_RMSD_A=db,APC10_pose_RMSD_A=ap,reference_contact_recovery=recovery,joint_pass=db<=2 and ap<=5 and recovery>=.5)
                else:
                    human=name.startswith('CONTROL_');zn=[pos(at) for chain in structure[0] for residue in chain for at in residue if at.element.name=='Zn'];zcount=sum(s.get('ion',{}).get('count',0) for s in job['sequences']);assert len(zn)==zcount
                    condition='human_Zn5' if human else ('Dval_Zn'+str(zcount) if name.startswith('PILOT_') else name.split('_Emi2')[1].split('_seed')[0].replace('_APC','_'))
                    row.update(condition=condition,Zn_count=len(zn),metal_sites=metal_check(ch,zn,expected_sites(ch,human),{'A':319 if human else 534,'B':269 if human else 219}) if zcount else None)
                    zids=list(range(59,96)) if human else list(range(66,115));row['ZBR_mean_CA_pLDDT']=float(np.mean([ch['A'][i]['plddt'] for i in zids]));row['site549_CA_pLDDT']=ch['A'][15]['plddt'] if not human else None
                    full=json.loads(z.read(prefix+f'_full_data_{sample}.json'));pae=np.asarray(full['pae']);off=len(expected[0])+len(expected[1]);ci=list(range(off,off+len(expected[2])));ai=[i-1 for i in zids];row['ZBR_to_APC11_PAE_median_A']=float(np.median(pae[np.ix_(ai,ci)]));row['APC11_to_ZBR_PAE_median_A']=float(np.median(pae[np.ix_(ci,ai)]))
                    if human:
                        ids=[i for i in range(400,823) if i in ref['N']];rot,shift=fit(ca(ch['B'],[i-269 for i in ids]),ca(ref['N'],ids));mob=ca(ch['A'],zids);target=ca(ref['S'],range(378,415));zr=rmsd(mob@rot+shift,target);ar=rmsd(ca(ch['C'],range(20,77))@rot+shift,ca(ref['C'],range(20,77)));lr,lt=fit(mob,target);local=rmsd(mob@lr+lt,target)
                        row.update(APC2_fit_CA_count=len(ids),ZBR_pose_RMSD_A=zr,APC11_pose_RMSD_A=ar,ZBR_local_RMSD_A=local,joint_pass=zr<=5 and ar<=5 and local<=3 and row['metal_sites']['pass'])
                    else:
                        mob=ca(ch['A'],[i for i,j in map2]);target=np.array([pos(res2[j]['CA'][0]) for i,j in map2]);rr,tt=fit(mob,target);row.update(ZBR_2RT9_CA_pairs=len(map2),ZBR_2RT9_local_RMSD_A=rmsd(mob@rr+tt,target),distance590_Anapc2_any_A=distance(ch['A'][56],ch['B']),distance590_Anapc2_sidechain_A=distance(ch['A'][56],ch['B'],True),distance590_Anapc11_any_A=distance(ch['A'][56],ch['C']),distance590_Anapc11_sidechain_A=distance(ch['A'][56],ch['C'],True))
                if not name.startswith('H4_') and not human:
                    for residue in (549,590):
                        for chain,label in [('B','Anapc2'),('C','Anapc11')]:
                            for side,suffix in [(False,'any'),(True,'sidechain')]:
                                row[f'distance{residue}_{label}_{suffix}_A']=distance(ch['A'][residue-534],ch[chain],side)
                    pairs=[]
                    for emi in (549,590):
                        for partner in (632,654):
                            pair={'Emi2_full':emi,'Anapc2_full':partner}
                            for side,suffix in [(False,'any'),(True,'sidechain')]:
                                exclude={'N','CA','C','O','OXT'} if side else set()
                                xx=np.array([v for k,v in ch['A'][emi-534]['atoms'].items() if k not in exclude])
                                yy=np.array([v for k,v in ch['B'][partner-219]['atoms'].items() if k not in exclude])
                                pair[suffix+'_A']=float(np.linalg.norm(xx[:,None,:]-yy[None,:,:],axis=2).min())
                            pairs.append(pair)
                    row['variable_site_pairs']=pairs
                    row['variant_pair_min_any_A']=min(v['any_A'] for v in pairs)
                    row['variant_pair_min_sidechain_A']=min(v['sidechain_A'] for v in pairs)
                rows.append(row)
    groups=[]
    for condition in sorted({r['condition'] for r in rows}):
        rs=[r for r in rows if r['condition']==condition];g={'condition':condition,'models':len(rs),'seeds':sorted({r['seed'] for r in rs})}
        for k in ['iptm','pair_AB','pair_AC','ZBR_pose_RMSD_A','APC11_pose_RMSD_A','ZBR_local_RMSD_A','ZBR_2RT9_local_RMSD_A','variant_pair_min_any_A','variant_pair_min_sidechain_A','ZBR_mean_CA_pLDDT','ZBR_to_APC11_PAE_median_A','APC11_to_ZBR_PAE_median_A','distance549_Anapc2_any_A','distance549_Anapc2_sidechain_A','distance549_Anapc11_any_A','distance549_Anapc11_sidechain_A','distance590_Anapc2_any_A','distance590_Anapc2_sidechain_A','distance590_Anapc11_any_A','distance590_Anapc11_sidechain_A','dbox_pose_RMSD_A','APC10_pose_RMSD_A','reference_contact_recovery']:
            if k in rs[0]:g[k]=summary([r[k] for r in rs])
        if 'joint_pass' in rs[0]:g['joint_pass_by_seed']={str(s):sum(r['joint_pass'] for r in rs if r['seed']==s) for s in g['seeds']};g['joint_gate']=len(rs)==15 and sum(v>=3 for v in g['joint_pass_by_seed'].values())>=2
        if rs[0].get('metal_sites') is not None:g['metal_pass_by_seed']={str(s):sum(r['metal_sites']['pass'] for r in rs if r['seed']==s) for s in g['seeds']};g['metal_gate']=len(rs)==15 and sum(v>=3 for v in g['metal_pass_by_seed'].values())>=2
        groups.append(g)
    human=next((g for g in groups if g['condition']=='human_Zn5'),{});dval=next((g for g in groups if g['condition']=='Dval_Zn5'),{});result={'protocol_sha256':sha(HERE/'pre_submission_protocol.json'),'code_sha256':sha(Path(__file__)),'archives':archives,'models':rows,'groups':groups,'missing_jobs':missing,'Dval_2RT9_mapping':donor_map2,'Zn_extension_allowed':bool(human.get('joint_gate') and dval.get('metal_gate')),'scope':'Current matched server batch; historical S2b retained separately. Technical gates are not functional affinity or inhibition tests.'}
    (a.out/'analysis.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'groups':groups,'missing_jobs':missing,'Zn_extension_allowed':result['Zn_extension_allowed']},indent=2))
if __name__=='__main__':main()
