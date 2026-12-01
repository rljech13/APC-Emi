#!/usr/bin/env python3
"""Coordinate-verified quality sensitivity for already selected static models.

All original models remain in the primary table. Dropping models with <1.5A
nonbonded interchain approaches is a post-hoc descriptive sensitivity only.
S1 tests A/B; unresolved APC10 is not used to filter its recovered D-box pose.
"""
import csv,hashlib,json,platform,sys
from pathlib import Path
import gemmi,numpy as np
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
OUT=HERE/'pairing_results/quality_sensitivity'
HOME=Path.home()
SHA=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
SOURCE=HERE/'pairing_results/models_used.json'
OLD=HERE/'inputs/audited_model_data.json'


def atoms(chain,keep=None,side=False):
    rows=[(r,a) for r in chain if keep is None or r.seqid.num in keep for a in r
          if a.element.atomic_number>1 and (not side or a.name not in ('N','CA','C','O','OXT'))]
    return np.array([[a.pos.x,a.pos.y,a.pos.z] for r,a in rows]),rows


def minimum(a,b,keep=None,side=False):
    x,xx=atoms(a,keep,side);y,yy=atoms(b)
    d,j=cKDTree(y).query(x);i=int(np.argmin(d))
    return float(d[i]),xx[i],yy[int(j[i])]


def stats(v):return dict(median=float(np.median(v)),min=float(min(v)),max=float(max(v)))


def main():
    assert SHA(SOURCE)=='c5dfb5ac79cbeed173e4575ccd55cc66a4985f64ae1ada143a4a63e54acadad3'
    assert SHA(OLD)=='a8aa652acbd1c5768708f5771cad879621ce9ac05c03c560d3ef89ca5225ef6a'
    data=json.loads(SOURCE.read_text());locators={r['model_key']:r for r in json.loads(OLD.read_text())['models']}
    selected=[r for r in data if r['primary_pair']>=.5]
    assert len(selected)==95
    OUT.mkdir(exist_ok=True)
    verification=[];aggregates=[];flagged=[]
    for r in selected:
        p=HERE.parent/locators[r['model_key']]['CIF'];assert SHA(p)==r['CIF_sha256']
        st=gemmi.read_structure(str(p))[0]
        assert [x.seqid.num for x in st['A']]==list(range(1,142))
        pairs=('B',) if r['screen']=='S1' else ('B','C')
        site=15 if r['screen']=='S1' else 56 # full Emi2 positions549 and590; construct starts535
        for partner in pairs:
            d,aa,bb=minimum(st['A'],st[partner]);assert abs(d-r[f'min_A{partner}_A'])<1e-8
            sd,_,_=minimum(st['A'],st[partner],{site},True)
            assert abs(sd-r[f'd{site+534}_{partner}_sidechain_A'])<1e-8
            verification.append(dict(screen=r['screen'],pairing=r['emi2']+'/'+r['apc'],model=r['model_key'],partner=partner,
                                     chain_min_A=d,site_sidechain_min_A=sd,overlap_lt1p5A=d<1.5,
                                     site_sidechain_contact_le4A=sd<=4,CIF_home_relative='APC-Emi/'+locators[r['model_key']]['CIF'],CIF_sha256=SHA(p)))
            if d<1.5:
                ar,at=aa;br,bt=bb
                flagged.append(dict(model=r['model_key'],screen=r['screen'],partner=partner,distance_A=d,
                                    Emi2_native_residue=ar.seqid.num+534,Emi2_atom=at.name,Emi2_atom_plddt=at.b_iso,
                                    partner_construct_residue=br.seqid.num,partner_atom=bt.name,partner_atom_plddt=bt.b_iso))
    bad={r['model'] for r in flagged}
    assert len(bad)==4
    for screen in ('S1','S2b'):
        for ea,ap in [('dval','dval'),('dval','dnai'),('dnai','dval'),('dnai','dnai')]:
            base=[r for r in selected if r['screen']==screen and r['emi2']==ea and r['apc']==ap]
            for subset,rows in [('primary_all_selected',base),('posthoc_without_assessed_pair_overlap_lt1p5A',[r for r in base if r['model_key'] not in bad])]:
                assert rows
                site=549 if screen=='S1' else 590
                partners=('B',) if screen=='S1' else ('B','C')
                variable_keys=[k for k in rows[0] if k.startswith(('variant549_to_B','variant590_to_B')) and k.endswith('_sc_A')]
                entry=dict(screen=screen,pairing=ea+'/'+ap,subset=subset,models=len(rows),seeds=len({r['seed'] for r in rows}),
                           sidechain_contact_models=sum(any(r[f'd{site}_{p}_sidechain_A']<=4 for p in partners) for r in rows),
                           nearest_examined_variant_pair_sc_min_A=min(r[k] for r in rows for k in variable_keys),
                           local_plddt=stats([r['plddt_Dbox' if screen=='S1' else 'plddt_590'] for r in rows]))
                for p in partners:entry[f'site_{site}_to_{p}_sidechain_A']=stats([r[f'd{site}_{p}_sidechain_A'] for r in rows])
                if screen=='S1':entry['Dbox_bb_RMSD_A']=stats([r['Dbox_bb_RMSD_A'] for r in rows])
                assert entry['sidechain_contact_models']==0 and entry['nearest_examined_variant_pair_sc_min_A']>4
                aggregates.append(entry)
    with (OUT/'per_model_coordinate_checks.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(verification[0]));w.writeheader();w.writerows(verification)
    result=dict(status='coordinate_verified',selected_models=95,assessed_chain_pair_checks=len(verification),
                original_models_retained=True,posthoc_sensitivity_only=True,flagged=flagged,aggregate=aggregates,
                scope='Selected static S1/S2b interfaces only. Excluded models remain in the main result; no affinity/function claim. S1 APC10 is unresolved and not a quality filter for its local A/B pose.',
                source_sha256=SHA(SOURCE),prior_audit_sha256=SHA(OLD),code_sha256=SHA(Path(__file__)),
                environment=dict(python=sys.version,gemmi=gemmi.__version__,numpy=np.__version__,platform=platform.platform()))
    (OUT/'analysis.json').write_text(json.dumps(result,indent=2)+'\n')
    lines=['# Static model quality sensitivity','',
           'Primary selected sets are unchanged. Removing4 models with an assessed interchain heavy-atom minimum<1.5Å is a post-hoc descriptive sensitivity, not a replacement selection criterion. All95 selected models and145 assessed chain pairs were checked directly against CIF coordinates.','',
           '|Screen|Pairing|Primary n|Sensitivity n|Site side-chain contacts≤4Å: primary→sensitivity|Nearest variant pair, Å: primary→sensitivity|',
           '|---|---|---:|---:|---|---|']
    for i in range(0,len(aggregates),2):
        a,b=aggregates[i:i+2]
        lines.append(f"|{a['screen']}|{a['pairing']}|{a['models']}|{b['models']}|0/{a['models']} → 0/{b['models']}|{a['nearest_examined_variant_pair_sc_min_A']:.2f} → {b['nearest_examined_variant_pair_sc_min_A']:.2f}|")
    lines+=['','The lack of a direct contact between examined variable sites is unchanged. The four flagged overlaps involve Emi2 positions609/611/619/650, not549/590; the implicated Emi2 atoms have pLDDT39.4–51.4. This does not establish a globally clash-free complex or validate the unresolved APC10 arrangement.','',
            'Suggested review wording: “The original selected subsets are reported in full. A post-hoc sensitivity analysis omitting the four models with an assessed interchain heavy-atom approach below1.5Å retained the same absence of direct contacts at the examined variable sites. These local overlaps occurred outside positions549 and590. The sensitivity concerns static geometry and does not establish equivalent binding or inhibitory function.”','']
    (OUT/'REPORT.md').write_text('\n'.join(lines))
    print(json.dumps(dict(status=result['status'],models=95,chain_pair_checks=len(verification),flagged=4,
                         primary_site_contacts=0,sensitivity_site_contacts=0,
                         original_selected_counts={s:sum(r['screen']==s for r in selected) for s in ['S1','S2b']},
                         sensitivity_counts={s:sum(r['screen']==s and r['model_key'] not in bad for r in selected) for s in ['S1','S2b']})))


if __name__=='__main__':main()
