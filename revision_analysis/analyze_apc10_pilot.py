#!/usr/bin/env python3
"""Evaluate every sample of the prespecified APC10 scaffold pilot.

Reads owner-held ZIP archives without unpacking/copying the evidence tree.
Primary criteria are frozen in apc10_scaffold/protocol.json. No new predictions.
"""
import argparse
import csv
import hashlib
import importlib.metadata
import io
import itertools
import json
from pathlib import Path
import platform
import re
import time
import zipfile

import gemmi
import ijson
import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
BASE = HERE / 'apc10_scaffold'
SHA = lambda b: hashlib.sha256(b).hexdigest()
PAIRS = [('H0_baseline', False, False), ('H1_add_APC1', True, False),
         ('H2_add_APC3_dimer', False, True), ('H3_add_both', True, True)]
AA = lambda r: gemmi.find_tabulated_residue(r.name).one_letter_code.upper()


def fit(p, q):
    """Row-vector Kabsch transform, with reflections excluded."""
    p, q = np.asarray(p), np.asarray(q)
    pc, qc = p.mean(0), q.mean(0)
    u, _, vt = np.linalg.svd((p-pc).T @ (q-qc))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rot = u @ vt
    return rot, qc-pc @ rot


def rmsd(p, q):
    return float(np.sqrt(np.mean(np.sum((np.asarray(p)-q)**2, axis=1))))


def parse_structure(block):
    structure = gemmi.make_structure_from_block(block)
    assert len(structure) == 1
    out = {}
    for ch in structure[0]:
        residues = {}
        for res in ch:
            if not gemmi.find_tabulated_residue(res.name).is_amino_acid():
                continue
            atoms = {a.name: np.array([a.pos.x, a.pos.y, a.pos.z]) for a in res
                     if a.element.atomic_number > 1 and a.altloc in ('\0', ' ', 'A')}
            assert res.seqid.num not in residues
            residues[res.seqid.num] = dict(aa=AA(res), atoms=atoms,
                                          plddt=float(res['CA'][0].b_iso))
        out[ch.name] = residues
    return out


def heavy(chain, keep=None):
    rows = [(i, name, xyz) for i, r in chain.items() if keep is None or i in keep
            for name, xyz in r['atoms'].items()]
    return np.array([x[2] for x in rows]), [(x[0], x[1]) for x in rows]


def contacts(a, b, cutoff=4., keep_a=None):
    x, xi = heavy(a, keep_a)
    y, yi = heavy(b)
    near = cKDTree(x).query_ball_tree(cKDTree(y), cutoff)
    return {(xi[i][0], yi[j][0]) for i, js in enumerate(near) for j in js}


def recover(a, b, native):
    assert native
    return len(contacts(a, b) & native) / len(native)


def coords(chain, ids, names=('CA',)):
    return np.array([chain[i]['atoms'][name] for i in ids for name in names])


def transformed(chain, rot, shift):
    return {i: dict(r, atoms={n: v@rot+shift for n, v in r['atoms'].items()})
            for i, r in chain.items()}


def native_hsl(chain):
    return {i-827: r for i, r in chain.items() if 828 <= i <= 837}


def summary(v):
    return dict(median=float(np.median(v)), min=float(min(v)), max=float(max(v)))


def write_csv(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def full_data_summary(raw, expected_chains, lengths, core_ids):
    """Stream PAE rows; no full Python matrix or framewise significance test."""
    # These two metadata arrays are at the end of the server's JSON schema.
    tail = raw[raw.rfind(b'"token_chain_ids"'):]
    meta = json.loads(b'{'+tail)
    chains, ids = meta['token_chain_ids'], meta['token_res_ids']
    expected = [(ch, i) for ch, n in zip(expected_chains, lengths) for i in range(1, n+1)]
    assert list(zip(chains, ids)) == expected
    nt = len(chains)
    masks = {ch: np.flatnonzero(np.array(chains) == ch) for ch in expected_chains}
    masks['Bcore'] = np.array([i for i, (c, n) in enumerate(zip(chains, ids)) if c == 'B' and n in core_ids['B']])
    masks['Ccore'] = np.array([i for i, (c, n) in enumerate(zip(chains, ids)) if c == 'C' and n in core_ids['C']])
    blocks = [('A','Bcore'), ('Bcore','A'), ('A','Ccore'), ('Ccore','A'),
              ('Bcore','Ccore'), ('Ccore','Bcore')]
    for c in expected_chains[3:]:
        blocks.extend([('Ccore',c), (c,'Ccore'), ('Bcore',c), (c,'Bcore')])
    accum = {f'{a}_to_{b}': {'n': 0, 'sum': 0., 'hist': np.zeros(400, dtype=np.int64)} for a,b in blocks}
    row_sets = {k: set(v.tolist()) for k,v in masks.items()}
    count = 0
    for i, row in enumerate(ijson.items(io.BytesIO(raw), 'pae.item', use_float=True)):
        values = np.asarray(row, dtype=float)
        assert values.shape == (nt,) and np.isfinite(values).all() and values.min() >= 0
        for a, b in blocks:
            if i not in row_sets[a]:
                continue
            v = values[masks[b]]
            bins = np.rint(v*10).astype(int)
            assert np.max(np.abs(v-bins/10)) < 1e-5 and bins.max() < 400
            acc = accum[f'{a}_to_{b}']
            acc['n'] += len(v)
            acc['sum'] += float(v.sum())
            acc['hist'] += np.bincount(bins, minlength=400)
        count += 1
    assert count == nt
    result = {}
    for k, v in accum.items():
        cumulative = np.cumsum(v['hist'])
        mid1 = np.searchsorted(cumulative, (v['n']+1)//2)
        mid2 = np.searchsorted(cumulative, v['n']//2+1)
        result[k] = dict(n=v['n'], mean_A=v['sum']/v['n'], median_A=float((mid1+mid2)/20))
    return dict(tokens=nt, pae_rows_checked=count, blocks=result)


def clash_counts(chains):
    points, labels, backbone, alpha = [], [], [], []
    for ch, chain in chains.items():
        for r in chain.values():
            for name, xyz in r['atoms'].items():
                points.append(xyz); labels.append(ch)
                backbone.append(name in ('N','CA','C','O')); alpha.append(name == 'CA')
    points, labels = np.array(points), np.array(labels)
    pairs = cKDTree(points).query_pairs(2., output_type='ndarray')
    pairs = pairs[labels[pairs[:,0]] != labels[pairs[:,1]]]
    distances = np.linalg.norm(points[pairs[:,0]]-points[pairs[:,1]], axis=1)
    back = np.array(backbone)
    ca = np.array(alpha)
    ca_points, ca_labels = points[ca], labels[ca]
    ca_pairs = cKDTree(ca_points).query_pairs(3., output_type='ndarray')
    return dict(interchain_heavy_atom_pairs_lt1p5A=int((distances < 1.5).sum()),
                interchain_heavy_atom_pairs_lt2A=int((distances < 2).sum()),
                interchain_backbone_atom_pairs_lt2A=int((back[pairs[:,0]] & back[pairs[:,1]] & (distances < 2)).sum()),
                interchain_CA_pairs_lt3A=int((ca_labels[ca_pairs[:,0]] != ca_labels[ca_pairs[:,1]]).sum()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--downloads', type=Path, default=Path.home()/'Downloads')
    parser.add_argument('--skip-pae', action='store_true', help='Geometry-only preliminary pass; clearly marked, not final report')
    args = parser.parse_args()
    started = time.time()
    out = BASE / ('analysis_geometry_only' if args.skip_pae else 'analysis')
    out.mkdir(exist_ok=True)
    reference_path = Path(__file__).resolve().parents[1]/'AF3_results_S1/ref/5g04.cif'
    ref = parse_structure(gemmi.cif.read(str(reference_path)).sole_block())
    ref['S'] = native_hsl(ref['S'])
    cdc_ids = [i for i in range(168,472) if i in ref['R']]
    apc10_ids = [i for i in range(30,151) if i in ref['L']]
    assert len(cdc_ids) > 250 and len(apc10_ids) > 100
    native = dict(peptide_apc10=contacts(ref['S'],ref['L'],keep_a=set(range(6,11))),
                  apc10_apc1=contacts(ref['L'],ref['A']),
                  apc10_tail_apc3=contacts(ref['L'],ref['H'],keep_a={183,184}),
                  cdc20_tail_apc3=contacts(ref['R'],ref['F'],keep_a={498,499}))
    assert len(native['peptide_apc10']) == 8
    # Reference contact sets must agree with the independently prepared pilot map.
    with (BASE/'reference_contacts.csv').open() as f:
        old = list(csv.DictReader(f))
    for k, a, b in [('apc10_apc1','L','A'), ('apc10_tail_apc3','L','H'), ('cdc20_tail_apc3','R','F')]:
        expected = {(int(r['query_residue']),int(r['partner_residue'])) for r in old
                    if r['reference']=='5G04' and r['query_chain']==a and r['partner_chain']==b}
        if 'tail' in k:
            tail_ids = {183,184} if a=='L' else {498,499}
            expected = {p for p in expected if p[0] in tail_ids}
        assert native[k] == expected
    input_path = BASE/'01_human_factorial_12_jobs.json'
    assert SHA(input_path.read_bytes()) == 'ad58af96ee3b6e141dd1ff40dd7a30432b333496147ad83af29ca9a0949a7c89'
    expected_jobs = {j['name']:j for j in json.loads(input_path.read_text())}
    # Rigid-transform and reference identity checks, plus a deliberately displaced APC10.
    theta = .7
    rotation = np.array([[np.cos(theta),-np.sin(theta),0],[np.sin(theta),np.cos(theta),0],[0,0,1.]])
    source = coords(ref['R'],cdc_ids)
    r,t = fit(source@rotation+np.array([17.,-5.,9.]), source)
    assert rmsd((source@rotation+np.array([17.,-5.,9.]))@r+t,source) < 1e-10
    assert recover(ref['S'],ref['L'],native['peptide_apc10']) == 1.
    moved = transformed(ref['L'],np.eye(3),np.array([1000.,0.,0.]))
    assert recover(ref['S'],moved,native['peptide_apc10']) == 0.
    all_rows, provenance, confidences = [], [], []
    for condition, has_apc1, has_apc3 in PAIRS:
        for seed in (1,2,3):
            name = f'{condition}_seed{seed}'
            archive = args.downloads/f'fold_{name.lower()}.zip'
            assert archive.exists(), archive
            entry = dict(name=name, archive_home_relative=archive.name,
                         archive_sha256=SHA(archive.read_bytes()), archive_bytes=archive.stat().st_size, files=[])
            with zipfile.ZipFile(archive) as z:
                names = z.namelist()
                requests = [n for n in names if n.endswith('_job_request.json')]
                assert len(requests) == 1
                request_bytes = z.read(requests[0])
                request = json.loads(request_bytes)[0]
                expected = expected_jobs[name]
                for k in ('name','modelSeeds','sequences','dialect'):
                    assert request[k] == expected[k], (name,k)
                expected_sequences = [s['proteinChain']['sequence'] for s in request['sequences']
                                      for _ in range(s['proteinChain']['count'])]
                chain_names = [chr(65+i) for i in range(len(expected_sequences))]
                entry['server_request_version'] = request['version']
                entry['files'].append(dict(name=requests[0],sha256=SHA(request_bytes)))
                for kind, suffix in [('model','.cif'),('summary_confidences','.json'),('full_data','.json')]:
                    assert len([n for n in names if re.search(f'_{kind}_[0-4]'+re.escape(suffix)+'$',n)]) == 5
                for sample in range(5):
                    prefix = f'fold_{name.lower()}'
                    model_name = f'{prefix}_model_{sample}.cif'
                    conf_name = f'{prefix}_summary_confidences_{sample}.json'
                    model_bytes, conf_bytes = z.read(model_name), z.read(conf_name)
                    ch = parse_structure(gemmi.cif.read_string(model_bytes.decode()).sole_block())
                    assert list(ch) == chain_names
                    for c,seq in zip(chain_names,expected_sequences):
                        assert list(ch[c]) == list(range(1,len(seq)+1))
                        assert ''.join(v['aa'] for v in ch[c].values()) == seq
                    conf = json.loads(conf_bytes)
                    assert conf['chain_ids'] == chain_names
                    rot, shift = fit(coords(ch['B'],cdc_ids),coords(ref['R'],cdc_ids))
                    aligned = {c: transformed(v,rot,shift) for c,v in ch.items()}
                    dbox = rmsd(coords(aligned['A'],range(1,5),('N','CA','C','O')),
                                coords(ref['S'],range(1,5),('N','CA','C','O')))
                    apc10_pose = rmsd(coords(aligned['C'],apc10_ids),coords(ref['L'],apc10_ids))
                    local_rot,local_shift = fit(coords(ch['C'],apc10_ids),coords(ref['L'],apc10_ids))
                    contact_recovery = recover(ch['A'],ch['C'],native['peptide_apc10'])
                    contact_distances = [min(np.linalg.norm(a-b) for a in ch['A'][i]['atoms'].values()
                                             for b in ch['C'][j]['atoms'].values())
                                         for i,j in sorted(native['peptide_apc10'])]
                    assert sum(v<=4 for v in contact_distances) == round(contact_recovery*8)
                    row = dict(condition=condition,seed=seed,sample=sample,
                               dbox_backbone_pose_rmsd_A=dbox,
                               cdc20_fit_CA_rmsd_A=rmsd(coords(aligned['B'],cdc_ids),coords(ref['R'],cdc_ids)),
                               apc10_core_pose_rmsd_A=apc10_pose,
                               apc10_core_local_fit_rmsd_A=rmsd(coords(ch['C'],apc10_ids)@local_rot+local_shift,coords(ref['L'],apc10_ids)),
                               hsl1_apc10_native_contact_recovery=contact_recovery,
                               hsl1_apc10_native_contacts_recovered=round(contact_recovery*8),
                               exploratory_contact_recovery_4p5A=sum(v<=4.5 for v in contact_distances)/8,
                               exploratory_contact_recovery_5A=sum(v<=5 for v in contact_distances)/8,
                               pass_primary=dbox<=2 and apc10_pose<=5 and contact_recovery>=.5,
                               pass_pose3=dbox<=2 and apc10_pose<=3 and contact_recovery>=.5,
                               pass_pose8=dbox<=2 and apc10_pose<=8 and contact_recovery>=.5,
                               hsl1_apc10_min_heavy_A=float(cKDTree(heavy(ch['C'])[0]).query(heavy(ch['A'])[0])[0].min()),
                               dbox_mean_CA_plddt=float(np.mean([ch['A'][i]['plddt'] for i in range(1,5)])),
                               apc10_core_mean_CA_plddt=float(np.mean([ch['C'][i]['plddt'] for i in apc10_ids])),
                               iptm=conf['iptm'],ptm=conf['ptm'],ranking_score=conf['ranking_score'],
                               hsl1_cdc20_pair_iptm=conf['chain_pair_iptm'][0][1],
                               hsl1_apc10_pair_iptm=conf['chain_pair_iptm'][0][2],
                               cdc20_apc10_pair_iptm=conf['chain_pair_iptm'][1][2],
                               af3_has_clash=conf['has_clash'], **clash_counts(ch))
                    if has_apc1:
                        row['apc10_apc1_native_contact_recovery'] = recover(ch['C'],ch['D'],native['apc10_apc1'])
                        ids = [i for i in range(1285,1602) if i in ref['A']]
                        row['apc1_support_pose_rmsd_A'] = rmsd(coords(aligned['D'],ids),coords(ref['A'],ids))
                    if has_apc3:
                        copies = ('E','F') if has_apc1 else ('D','E')
                        assignments = []
                        for perm in itertools.permutations(copies):
                            pp,qq = [],[]
                            for pc,rc in zip(perm,('F','H')):
                                ids = list(ref[rc])
                                pp.extend(coords(aligned[pc],ids)); qq.extend(coords(ref[rc],ids))
                            pp,qq = np.array(pp),np.array(qq)
                            rr,tt = fit(pp,qq)
                            assignments.append((rmsd(pp,qq),perm,rmsd(pp@rr+tt,qq)))
                        pose,perm,_ = min(assignments,key=lambda x:x[0])
                        row['apc3_assignment_F_H'] = '/'.join(perm)
                        row['apc3_dimer_pose_rmsd_A'] = pose
                        row['apc3_dimer_joint_fit_rmsd_A'] = min(a[2] for a in assignments)
                        row['apc10_tail_apc3_native_contact_recovery'] = recover(ch['C'],ch[perm[1]],native['apc10_tail_apc3'])
                        row['cdc20_tail_apc3_native_contact_recovery'] = recover(ch['B'],ch[perm[0]],native['cdc20_tail_apc3'])
                    full_name = f'{prefix}_full_data_{sample}.json'
                    if not args.skip_pae:
                        full_bytes = z.read(full_name)
                        pae = full_data_summary(full_bytes,chain_names,list(map(len,expected_sequences)),{'B':set(cdc_ids),'C':set(apc10_ids)})
                        confidences.append(dict(condition=condition,seed=seed,sample=sample,**pae,summary=conf))
                        for key in ('Bcore_to_Ccore','Ccore_to_Bcore'):
                            row['pae_'+key+'_median_A'] = pae['blocks'][key]['median_A']
                        entry['files'].append(dict(name=full_name,sha256=SHA(full_bytes),bytes=len(full_bytes)))
                        del full_bytes
                    entry['files'].extend([dict(name=model_name,sha256=SHA(model_bytes),bytes=len(model_bytes)),dict(name=conf_name,sha256=SHA(conf_bytes),bytes=len(conf_bytes))])
                    row['reference_contact_distances_A'] = ';'.join(f'{v:.6f}' for v in contact_distances)
                    all_rows.append(row)
                print(json.dumps({'job':name,'analyzed':5,'pass':sum(r['pass_primary'] for r in all_rows if r['condition']==condition and r['seed']==seed)}),flush=True)
            provenance.append(entry)
    assert len(all_rows) == 60
    per_seed=[];per_condition=[]
    for condition,_,_ in PAIRS:
        rows=[r for r in all_rows if r['condition']==condition]
        for seed in (1,2,3):
            seed_rows=[r for r in rows if r['seed']==seed]
            per_seed.append(dict(condition=condition,seed=seed,models=5,
                                 pass_primary=sum(r['pass_primary'] for r in seed_rows),
                                 apc10_pose_median_A=float(np.median([r['apc10_core_pose_rmsd_A'] for r in seed_rows])),
                                 contact_recovery_median=float(np.median([r['hsl1_apc10_native_contact_recovery'] for r in seed_rows]))))
        ss=[r for r in per_seed if r['condition']==condition]
        metrics = ['dbox_backbone_pose_rmsd_A','apc10_core_pose_rmsd_A','apc10_core_local_fit_rmsd_A',
                   'hsl1_apc10_native_contact_recovery','hsl1_cdc20_pair_iptm','hsl1_apc10_pair_iptm','cdc20_apc10_pair_iptm']
        g=dict(condition=condition,models=15,pass_primary=sum(r['pass_primary'] for r in rows),
               seeds_with_at_least3of5=sum(r['pass_primary']>=3 for r in ss),
               passes_reproducibility_gate=sum(r['pass_primary']>=3 for r in ss)>=2,
               pass_pose3=sum(r['pass_pose3'] for r in rows),pass_pose8=sum(r['pass_pose8'] for r in rows),
               metrics={m:summary([r[m] for r in rows]) for m in metrics})
        per_condition.append(g)
    result=dict(stage='geometry_only_preliminary' if args.skip_pae else 'complete_pilot_analysis',
                script_sha256=SHA(Path(__file__).read_bytes()),reference_sha256=SHA(reference_path.read_bytes()),
                input_sha256=SHA(input_path.read_bytes()),protocol_sha256=SHA((BASE/'protocol.json').read_bytes()),
                reference_fit_atoms=len(cdc_ids),reference_apc10_core_atoms=len(apc10_ids),
                reference_contact_pairs={k:sorted(v) for k,v in native.items()},
                environment=dict(python=platform.python_version(),packages={m:importlib.metadata.version(m) for m in ['numpy','scipy','gemmi','ijson','matplotlib']}),
                elapsed_seconds=time.time()-started,per_condition=per_condition,per_seed=per_seed,
                models=all_rows,confidence_blocks=confidences,provenance=provenance,
                checks=dict(sequence_identity_all60=True,all12_requests_match_prepared_input=True,
                            all5samples_each_job=True,kabsch_known_transform=True,reference_contact_identity=True,
                            deliberately_displaced_control=True,reference_scaffold_contacts_match_preserved_map=True),
                limitations=['Human receptor with yeast Hsl1 peptide, not native Darevskia Emi2.',
                             'Templates enabled; technical reconstruction control, not independent validation.',
                             'Geometric gates are prespecified descriptive criteria, not functional thresholds.',
                             'Five samples per seed are correlated; no framewise/modelwise significance claim.',
                             'Does not resolve native Anapc1/Anapc10 or full APC/C inhibitory function.'])
    (out/'pilot_analysis.json').write_text(json.dumps(result,indent=2)+'\n')
    write_csv(out/'pilot_per_model.csv',all_rows);write_csv(out/'pilot_per_seed.csv',per_seed)
    write_csv(out/'pilot_summary.csv',[dict(condition=g['condition'],models=g['models'],pass_primary=g['pass_primary'],
               passing_seeds=g['seeds_with_at_least3of5'],**{m+'_'+k:v for m,s in g['metrics'].items() for k,v in s.items()}) for g in per_condition])
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(11,3.7),layout='constrained')
    for ax,metric,label,threshold in zip(axes,['dbox_backbone_pose_rmsd_A','apc10_core_pose_rmsd_A','hsl1_apc10_native_contact_recovery'],['D-box pose RMSD (Å)','APC10 core pose RMSD (Å)','Reference contact pairs recovered'],[2,5,.5]):
        for i,(condition,_,_) in enumerate(PAIRS):
            for seed,color in [(1,'#4477aa'),(2,'#ee6677'),(3,'#228833')]:
                rows=[r for r in all_rows if r['condition']==condition and r['seed']==seed]
                ax.scatter([i+(seed-2)*.19+(r['sample']-2)*.018 for r in rows],[r[metric] for r in rows],color=color,s=22,alpha=.8,label=f'Seed {seed}' if i==0 else None)
        ax.axhline(threshold,color='black',ls=':',lw=1)
        ax.set_xticks(range(4),['H0','+APC1','+APC3₂','+Both']);ax.set_ylabel(label);ax.grid(axis='y',alpha=.15)
        if metric=='apc10_core_pose_rmsd_A':ax.set_yscale('log')
        if metric=='hsl1_apc10_native_contact_recovery':ax.set_ylim(-.04,1.04)
    axes[0].legend(fontsize=8)
    fig.suptitle('APC10 scaffold pilot: all 60 models; one common CDC20 fit')
    fig.savefig(out/'pilot_geometry.png',dpi=220);fig.savefig(out/'pilot_geometry.svg');plt.close(fig)
    print(json.dumps(per_condition,indent=2),flush=True)


if __name__ == '__main__':
    main()
