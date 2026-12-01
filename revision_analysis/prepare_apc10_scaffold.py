#!/usr/bin/env python3
"""Prepare, but do not submit, a factorial human APC10 scaffold pilot.

Reference contact data and sequences are read from existing 5G04 and9GAW.
No imputed reptile APC3/APC16 sequence or nairensis APC1 gap is filled.
"""
import csv,datetime,hashlib,json,platform,sys
from pathlib import Path
import gemmi,numpy as np
from scipy.spatial import cKDTree
from Bio import Align
from Bio.Align import substitution_matrices

HERE=Path(__file__).resolve().parent;OUT=HERE/'apc10_scaffold';OUT.mkdir(exist_ok=True)
REPO=HERE.parent;CORPUS=HERE/'inputs'
REFS={'5G04':REPO/'AF3_results_S1/ref/5g04.cif','9GAW':CORPUS/'9gaw.cif'}
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def dump(name,obj):(OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
def aa(r):return gemmi.find_tabulated_residue(r.name).is_amino_acid()
def atoms(ch):
    pairs=[(r,a)for r in ch if aa(r)for a in r if a.element.atomic_number>1]
    return np.array([[a.pos.x,a.pos.y,a.pos.z]for r,a in pairs]),np.array([r.seqid.num for r,a in pairs])
def fasta(path):return ''.join(x.strip() for x in path.read_text().splitlines() if not x.startswith('>'))
def write_csv(name,rows):
    with (OUT/name).open('w')as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)

structures={};sequences={};descs={};contacts=[];inputs=[]
for ref,path in REFS.items():
    b=gemmi.cif.read(str(path)).sole_block();assert b.name.upper()==ref
    structures[ref]=gemmi.make_structure_from_block(b)
    sequences[ref]={row[0]:''.join(gemmi.cif.as_string(row[1]).split()).upper() for row in b.find(['_entity_poly.entity_id','_entity_poly.pdbx_seq_one_letter_code_can'])}
    descs[ref]={row[0]:gemmi.cif.as_string(row[1]) for row in b.find(['_entity.id','_entity.pdbx_description'])}
    inputs.append({'role':'reference','locator':'APC-Emi/AF3_results_S1/ref/5g04.cif' if ref=='5G04' else str(path.relative_to(CORPUS)),'sha256':sha(path)})
    chains={c.name:c for c in structures[ref][0] if any(aa(r)for r in c)}
    for query in ['L','R']:
        x,ri=atoms(chains[query])
        for ch,c in chains.items():
            if ch in [query,'S']:continue
            y,rj=atoms(c)
            adj=cKDTree(x).query_ball_tree(cKDTree(y),4.)
            residue_pairs=sorted({(int(ri[i]),int(rj[j]))for i,js in enumerate(adj)for j in js})
            ent=next(r.entity_id for r in c if aa(r))
            for i,j in residue_pairs:
                contacts.append(dict(reference=ref,query_chain=query,query_residue=i,partner_chain=ch,partner_description=descs[ref][ent],partner_residue=j,cutoff_A=4.))
write_csv('reference_contacts.csv',contacts)

ref=structures['5G04'][0];seq=sequences['5G04']
def full(ch):return seq[next(r.entity_id for r in ref[ch] if aa(r))]
hs=''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in ref['S'] if 828<=r.seqid.num<=837)
assert len(hs)==10 and hs.startswith('RAAL')
human={'Hsl1_828_837':hs,'CDC20_full':full('R'),'APC10_full':full('L'),'APC1_full':full('A'),'APC3_full':full('F'),'APC16_full':full('E')}
assert [len(human[k])for k in human]==[10,499,184,1944,824,110]
assert human['APC10_full'].endswith('IR') and human['CDC20_full'].endswith('IR')
with (OUT/'human_control_sequences.fasta').open('w')as f:
    for name,s in human.items():f.write('>'+name+'|source=5G04_full_deposited_entity_except_Hsl1_828_837\n'+'\n'.join(s[i:i+80]for i in range(0,len(s),80))+'\n')

conditions={'H0_baseline':(False,False,False),'H1_add_APC1':(True,False,False),
            'H2_add_APC3_dimer':(False,True,False),'H3_add_both':(True,True,False)}
def payload(name,seed,apc1,apc3,apc16=False):
    entities=[];chainlist=[]
    for gene,count in [('Hsl1_828_837',1),('CDC20_full',1),('APC10_full',1),('APC1_full',int(apc1)),('APC3_full',2*int(apc3)),('APC16_full',int(apc16))]:
        if count:
            entities.append({'proteinChain':{'sequence':human[gene],'count':count,'useStructureTemplate':True}})
            chainlist.extend([gene]*count)
    job={'name':name+f'_seed{seed}','modelSeeds':[str(seed)],'sequences':entities,'dialect':'alphafoldserver','version':1}
    tokens=sum(len(x['proteinChain']['sequence'])*x['proteinChain']['count']for x in entities)
    assert tokens<=5000
    return job,dict(name=job['name'],condition=name,seed=seed,protein_tokens=tokens,protein_chains=len(chainlist),expected_chain_order=chainlist)
jobs=[];details=[]
for name,settings in conditions.items():
    for seed in [1,2,3]:
        job,detail=payload(name,seed,*settings);jobs.append(job);details.append(detail)
dump('01_human_factorial_12_jobs.json',jobs)
rescue=[]
for seed in [1,2,3]:
    job,detail=payload('H4_conditional_APC16',seed,True,True,True);rescue.append(job);details.append(detail)
dump('02_conditional_APC16_3_jobs_DO_NOT_MIX_WITH_PILOT.json',rescue)
write_csv('job_manifest.csv',details)

# Full sequence maps document why old S3 cannot replace the APC10-supporting region.
al=Align.PairwiseAligner(mode='global',open_gap_score=-11,extend_gap_score=-1);al.substitution_matrix=substitution_matrices.load('BLOSUM62')
mapping_rows=[];availability=[]
human_contact_ids=sorted({x['partner_residue']for x in contacts if x['query_chain']=='L' and x['partner_chain']=='A'})
for taxon,file in [('Dval','Anapc1_Dval_AAseq.fasta'),('Dnai','Anapc1_Dnai_AAseq_part.fasta')]:
    path=REPO/'Fasta/Anapc1'/file;q=fasta(path);alignment=al.align(q,human['APC1_full'])[0]
    hm={int(j)+1:int(i)+1 for i,j in zip(*alignment.indices)if i>=0 and j>=0}
    for h in human_contact_ids:mapping_rows.append(dict(taxon=taxon,human_APC1_contact_residue=h,query_position=hm.get(h),mapped=hm.get(h)is not None,query_aa=q[hm[h]-1]if h in hm else None))
    availability.append(dict(taxon=taxon,gene='APC1',length=len(q),source='APC-Emi/Fasta/Anapc1/'+file,sha256=sha(path),status='existing sequence; raw-read support not revalidated'if taxon=='Dval'else'incomplete reconstruction; missing region must not be treated as a biological deletion',human_APC1_contact_residues_unmapped=[h for h in human_contact_ids if h not in hm]))
    inputs.append({'role':'existing_APC1_sequence','locator':'APC-Emi/Fasta/Anapc1/'+file,'sha256':sha(path)})
for taxon in ['Dval','Dnai']:availability.append(dict(taxon=taxon,gene='APC3',status='Not found among existing APC-Emi FASTA inputs; obtain native sequence before a native-species scaffold prediction.'))
for taxon in ['Dval','Dnai']:availability.append(dict(taxon=taxon,gene='APC16',status='Not found among existing APC-Emi FASTA inputs; required only if the conditional APC16 composition is selected.'))
write_csv('APC1_contact_sequence_mapping.csv',mapping_rows)
dump('sequence_availability.json',availability)
criteria={
 'primary_question':'Does adding APC1 and the APC3 dimer restore the experimental APC10 co-receptor arrangement in a matched human pilot?',
 'conditions':{'H0':'CDC20+APC10+Hsl1(828–837)','H1':'H0+full APC1','H2':'H0+two identical full APC3 chains','H3':'H0+full APC1+two full APC3 chains'},
 'why_full_length':'Largest primary human input4285 standard protein residues; within current5000-token server limit. No new arbitrary fragment boundaries.',
 'seeds':[1,2,3],'expected_samples_per_job':5,'nominal_primary_jobs':12,'nominal_primary_models':60,
 'templates':'Enabled identically for all protein entities, no externally imposed coordinates. Technical reconstruction control, not an independent test of binding or functional specificity.',
 'positive_control':'Human receptor with experimentally observed Hsl1 peptide from5G04; Hsl1 is yeast, APC/C proteins human. This is not an Emi2 biological assay.',
 'per_model_primary_geometry_screen':{
   'fit':'Full-sequence residue mapping, then CA Kabsch on human CDC20 residues168–471; transform every chain identically, no local fit of APC10 or Hsl1.',
   'Dbox_backbone_pose_RMSD_A_max':2.,'Dbox_atoms':'Hsl1828–831 N/CA/C/O',
   'APC10_core_CA_pose_RMSD_A_max':5.,'APC10_core_reference_residues':[30,150],
   'APC10_Hsl1_native_contact_pair_recovery_min':.5,'native_contact_definition':'5G04 Hsl1833–837 versusAPC10 heavy-atom residue pairs<=4A; use identical4A cutoff for prediction.',
   'interpretation':'All three screens must pass. Proposed technical thresholds, not experimentally calibrated functional cutoffs; report raw distributions and sensitivity3/5/8A for APC10 pose.'},
 'secondary_metrics':['APC10–APC1 native contact recovery','APC10 IR-tail–APC3 pocket contacts','CDC20 IR-tail–other APC3 pocket contacts','APC3 dimer geometry after one common scaffold fit; consider both assignments of identical copies with a single coherent assignment','Local pLDDT and complete PAE matrices for receptor–scaffold and APC1–APC3 placement','Heavy-atom and backbone severe proximity screens','All models and seeds including failures'],
 'condition_reproducibility_gate':'At least3of5samples pass all primary geometry screens in at least2of3seeds; descriptive pilot gate, not a statistical significance or biological replication criterion.',
 'interpretation_rules':[
   'If H0 fails and H3 passes reproducibly, added composition supports this technical scaffold explanation in the human pilot; original lizard prediction failure is not thereby causally established.',
   'If H0 also passes, report the new baseline; do not claim a rescue caused by scaffold addition.',
   'If H1 orH2 alone passes, retain this simpler sufficient composition for the next technical comparison.',
   'If H3 fails, optionalH4 adds one fullAPC16 chain:3jobs, nominal15models; APC16 is a knownAPC3-associated assembly subunit, not a demonstrated mandatory ingredient.',
   'If H3 andH4 fail, stop allele expansion and inspect domain/context/PAE before adding further subunits.'],
 'next_native_stage':{
   'first_taxon':'Dval, because an existing full APC1 sequence is available; independently supported native APC3 must first be obtained.',
   'paired_design':'Existing S1 composition versus the successful scaffold composition, identical Emi2535–675/CDC20/APC10 sequences andZn2,3same seeds each:6jobs nominal30models.',
   'sequence_constraints':'Preserve native C-termini/IR tails. Do not splice nairensis APC1 across its unknown region or silently use human APC3 as a native sequence. If H4 is selected, obtain native APC16 before including it.',
   'later_alleles':'After a successful Dval technical check, compare four Emi2/CDC20 pairings first on one fixed documented scaffold; labels then refer to Emi2/CDC20 only, not a complete parental APC/C.'},
 'submission_status':'prepared_not_submitted',
 'sources':['https://www.rcsb.org/structure/5G04','https://pmc.ncbi.nlm.nih.gov/articles/PMC4608048/','https://pmc.ncbi.nlm.nih.gov/articles/PMC4444369/','https://github.com/google-deepmind/alphafold/blob/main/server/README.md','https://alphafoldserver.com/about']}
dump('protocol.json',criteria)
dump('input_manifest.json',inputs)
summary={'created_at':datetime.datetime.now(datetime.timezone.utc).isoformat(),'code_sha256':sha(Path(__file__)),
 'status':'prepared_not_submitted','primary_jobs':12,'nominal_primary_models':60,'job_protein_token_counts':{name:next(x['protein_tokens']for x in details if x['condition']==name)for name in conditions},
 'conditional_APC16_tokens':details[-1]['protein_tokens'],'human_APC1_contact_residue_union':human_contact_ids,
 'old_S3_human_contact_coverage':'Old950–1250Dval fragment excludes the mainAPC10-supporting surface (human1285–1601, mappedDval1290–1606).',
 'availability':availability,'environment':{'python':sys.version,'platform':platform.platform(),'gemmi':gemmi.__version__},
 'validation':{'all_primary_job_names_unique':len({j['name']for j in jobs})==12,'all_sequences_standard_aa':all(set(s)<=set('ACDEFGHIKLMNPQRSTVWY')for s in human.values()),'all_jobs_within_5000_tokens':max(d['protein_tokens']for d in details)<=5000,'native_IR_tails_retained':True,'seed_matching':True,'json_schema_basis':'Current official AlphaFold Server README; actual server acceptance not yet tested.'}}
assert all(summary['validation'][x] for x in ['all_primary_job_names_unique','all_sequences_standard_aa','all_jobs_within_5000_tokens','native_IR_tails_retained','seed_matching'])
dump('preparation_summary.json',summary)
print(json.dumps({'status':summary['status'],'jobs':12,'tokens':summary['job_protein_token_counts'],'nairensis_unmapped_APC1_contact_residues':availability[1]['human_APC1_contact_residues_unmapped']}))
