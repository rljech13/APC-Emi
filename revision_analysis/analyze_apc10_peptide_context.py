#!/usr/bin/env python3
"""Score all samples in the six-job peptide-boundary follow-up.

--self-check reproduces the original H0/H1 scores and checks index mapping;
it does not claim the follow-up has run. No original files are overwritten.
"""
import argparse
import csv
import hashlib
import json
import platform
import sys
import zipfile
from pathlib import Path

import gemmi
import numpy as np
from Bio.SVDSuperimposer import SVDSuperimposer

from analyze_apc10_pilot import (clash_counts, contacts, coords, fit,
                                full_data_summary, parse_structure, rmsd,
                                summary, transformed, write_csv)

HERE = Path(__file__).resolve().parent
BASE = HERE/'apc10_scaffold'
FOLLOW = BASE/'peptide_context'
SHA = lambda b: hashlib.sha256(b).hexdigest()


def score(model, ref, offset):
    """Renumber peptide into reference author numbering before any scoring."""
    hsl = {i+offset: r for i, r in model['A'].items()}
    core = list(range(168,472))
    rot, shift = fit(coords(model['B'],core),coords(ref['R'],core))
    independent = SVDSuperimposer()
    independent.set(coords(ref['R'],core), coords(model['B'],core))
    independent.run()
    ir,it = independent.get_rotran()
    assert np.max(np.abs(rot-ir))<1e-10 and np.max(np.abs(shift-it))<1e-10
    assert all(hsl[i]['aa']==ref['S'][i]['aa'] for i in range(828,838))
    native = contacts(ref['S'],ref['L'],keep_a=set(range(833,838)))
    assert len(native)==8
    dbox = rmsd(coords(hsl,range(828,832),('N','CA','C','O'))@rot+shift,
                coords(ref['S'],range(828,832),('N','CA','C','O')))
    pose = rmsd(coords(model['C'],range(30,151))@rot+shift,
                coords(ref['L'],range(30,151)))
    distances = [float(np.min(np.linalg.norm(
        np.array(list(hsl[i]['atoms'].values()))[:,None,:]-
        np.array(list(model['C'][j]['atoms'].values()))[None,:,:],axis=2)))
        for i,j in sorted(native)]
    recovery = sum(d<=4 for d in distances)/8
    assert round(recovery*8)==len(contacts(hsl,model['C'],keep_a=set(range(833,838))) & native)
    result = dict(dbox_backbone_pose_rmsd_A=dbox, apc10_core_pose_rmsd_A=pose,
                  hsl1_apc10_native_contact_recovery=recovery,
                  pass_primary=dbox<=2 and pose<=5 and recovery>=.5,
                  pass_pose3=dbox<=2 and pose<=3 and recovery>=.5,
                  pass_pose8=dbox<=2 and pose<=8 and recovery>=.5,
                  secondary_contact_recovery_4p5A=sum(d<=4.5 for d in distances)/8,
                  secondary_contact_recovery_5A=sum(d<=5 for d in distances)/8,
                  original_8_contact_distances_A=';'.join(f'{d:.6f}' for d in distances))
    for i in range(828,838):
        result[f'Hsl1_{i}_backbone_pose_rmsd_A']=rmsd(
            coords(hsl,[i],('N','CA','C','O'))@rot+shift,
            coords(ref['S'],[i],('N','CA','C','O')))
    return result


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--downloads',type=Path,default=Path.home()/'Downloads')
    parser.add_argument('--self-check',action='store_true')
    args=parser.parse_args()
    ref_path=Path(__file__).resolve().parents[1]/'AF3_results_S1/ref/5g04.cif'
    assert SHA(ref_path.read_bytes())=='b90a3ccecd6cb8485511fbcffd9037a00a37c304f4a0e51eb0285d84ae2c3b3e'
    ref=parse_structure(gemmi.cif.read(str(ref_path)).sole_block())
    if args.self_check:
        with (BASE/'analysis/pilot_per_model.csv').open() as f:
            old=[r for r in csv.DictReader(f) if r['condition'] in ('H0_baseline','H1_add_APC1')]
        assert len(old)==30
        error=0.
        for r in old:
            prefix=f"fold_{r['condition'].lower()}_seed{r['seed']}"
            with zipfile.ZipFile(args.downloads/(prefix+'.zip')) as z:
                raw=z.read(f"{prefix}_model_{r['sample']}.cif")
            model=parse_structure(gemmi.cif.read_string(raw.decode()).sole_block())
            measured=score(model,ref,827)
            # The same observed core renumbered into a 30aa chain must score identically.
            remapped=dict(model,A={i+10:v for i,v in model['A'].items()})
            assert measured==score(remapped,ref,817)
            for key in ('dbox_backbone_pose_rmsd_A','apc10_core_pose_rmsd_A','hsl1_apc10_native_contact_recovery'):
                error=max(error,abs(measured[key]-float(r[key])))
            assert measured['pass_primary']==(r['pass_primary']=='True')
        assert error<1e-10
        receipt=dict(status='self_check_only_new_predictions_not_analyzed',original_models_reproduced=30,
                     max_abs_difference_A=error,peptide_index_shift_invariance=True,
                     independent_Kabsch_agrees=True,code_sha256=SHA(Path(__file__).read_bytes()),
                     environment=dict(python=sys.version,platform=platform.platform()))
        (FOLLOW/'analyzer_self_check.json').write_text(json.dumps(receipt,indent=2)+'\n')
        print(json.dumps(receipt));return
    jobs_path=FOLLOW/'03_extended_Hsl1_6_jobs.json'
    jobs=json.loads(jobs_path.read_text())
    missing=[j['name'] for j in jobs if not (args.downloads/f"fold_{j['name'].lower()}.zip").exists()]
    if missing:
        raise SystemExit('Follow-up not ready: missing archives for '+', '.join(missing))
    out=FOLLOW/'analysis';out.mkdir(exist_ok=True)
    rows=[];provenance=[];paes=[]
    for job in jobs:
        name=job['name'];prefix='fold_'+name.lower()
        path=args.downloads/(prefix+'.zip')
        entry=dict(job=name,root='HOME',host_alias='local',relative_path=path.name,
                   sha256=SHA(path.read_bytes()),members=[])
        with zipfile.ZipFile(path) as z:
            requests=[n for n in z.namelist() if n.endswith('_job_request.json')]
            assert len(requests)==1
            raw=z.read(requests[0]);request=json.loads(raw)[0]
            for k in ('name','modelSeeds','sequences','dialect'):assert request[k]==job[k],(name,k)
            assert request['version'] in (1,3)
            entry['server_request_version']=request['version']
            entry['members'].append(dict(name=requests[0],sha256=SHA(raw)))
            expected=[s['proteinChain']['sequence'] for s in job['sequences'] for _ in range(s['proteinChain']['count'])]
            names=[chr(65+i) for i in range(len(expected))]
            for sample in range(5):
                raw=z.read(f'{prefix}_model_{sample}.cif')
                model=parse_structure(gemmi.cif.read_string(raw.decode()).sole_block())
                assert list(model)==names
                for ch,seq in zip(names,expected):
                    assert list(model[ch])==list(range(1,len(seq)+1))
                    assert ''.join(r['aa'] for r in model[ch].values())==seq
                entry['members'].append(dict(name=f'{prefix}_model_{sample}.cif',sha256=SHA(raw)))
                row=dict(condition=name.rsplit('_seed',1)[0],seed=int(job['modelSeeds'][0]),sample=sample,
                         **score(model,ref,817),**clash_counts(model))
                raw=z.read(f'{prefix}_summary_confidences_{sample}.json');conf=json.loads(raw)
                assert conf['chain_ids']==names
                row.update(iptm=conf['iptm'],af3_has_clash=conf['has_clash'])
                entry['members'].append(dict(name=f'{prefix}_summary_confidences_{sample}.json',sha256=SHA(raw)))
                raw=z.read(f'{prefix}_full_data_{sample}.json')
                pae=full_data_summary(raw,names,list(map(len,expected)),{'B':set(range(168,472)),'C':set(range(30,151))})
                paes.append(dict(job=name,sample=sample,**pae))
                row['pae_Ccore_to_Bcore_median_A']=pae['blocks']['Ccore_to_Bcore']['median_A']
                entry['members'].append(dict(name=f'{prefix}_full_data_{sample}.json',sha256=SHA(raw)))
                rows.append(row)
        provenance.append(entry)
    assert len(rows)==30
    per_seed=[];conditions=[]
    for condition in sorted({r['condition'] for r in rows}):
        group=[r for r in rows if r['condition']==condition]
        for seed in (1,2,3):
            ss=[r for r in group if r['seed']==seed];assert len(ss)==5
            per_seed.append(dict(condition=condition,seed=seed,pass_primary=sum(r['pass_primary'] for r in ss)))
        seeds_passing=sum(r['pass_primary']>=3 for r in per_seed if r['condition']==condition)
        conditions.append(dict(condition=condition,models=15,primary_pass=sum(r['pass_primary'] for r in group),
                               seeds_passing=seeds_passing,repeatability_gate=seeds_passing>=2,
                               dbox_rmsd_A=summary([r['dbox_backbone_pose_rmsd_A'] for r in group]),
                               apc10_rmsd_A=summary([r['apc10_core_pose_rmsd_A'] for r in group])))
    write_csv(out/'per_model.csv',rows);write_csv(out/'per_seed.csv',per_seed)
    result=dict(status='all30_samples_analyzed',conditions=conditions,provenance=provenance,pae=paes,
                code_sha256=SHA(Path(__file__).read_bytes()),jobs_sha256=SHA(jobs_path.read_bytes()),
                protocol_sha256=SHA((FOLLOW/'protocol.json').read_bytes()),
                limitation='Follow-up chosen after pilot; templates enabled; technical reconstruction, not native Emi2 function.')
    (out/'analysis.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(status=result['status'],conditions=conditions)))


if __name__=='__main__':main()
