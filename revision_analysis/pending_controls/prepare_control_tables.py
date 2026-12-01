"""Prepare supplemental tables from all registered Zn and APC16 predictions."""
import argparse,csv,hashlib,json,statistics
from pathlib import Path
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,PageBreak
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4

HERE=Path(__file__).resolve().parent
ORDER=['Dval_Zn0','Dval_Zn5','Dval_Dnai_Zn5','Dnai_Dval_Zn5','Dnai_Dnai_Zn5','human_Zn5']
LABELS=['VV, Zn0','VV, Zn5','VN, Zn5','NV, Zn5','NN, Zn5','Human EMI1, Zn5']
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--analysis',type=Path,default=HERE/'analysis/analysis.json');p.add_argument('--out',type=Path,default=HERE/'supplement');a=p.parse_args()
 data=json.loads(a.analysis.read_text());assert not data['missing_jobs'];assert len(data['models'])==105
 a.out.mkdir(parents=True,exist_ok=True);models=data['models'];groups={g['condition']:g for g in data['groups']}
 flat=[];donors=[]
 for row in models:
  rr={k:v for k,v in row.items() if not isinstance(v,(list,dict))};rr['metal_pass']=row['metal_sites']['pass'] if row.get('metal_sites') else ''
  flat.append(rr)
  for site in (row.get('metal_sites') or {}).get('sites',[]):
   for donor in site['donors']:donors.append({'name':row['name'],'sample':row['sample'],'seed':row['seed'],'site':site['site'],'ion':site['ion'],'site_pass':site['pass'],**donor})
 for filename,rows in [('all_models.csv',flat),('metal_donors.csv',donors)]:
  with (a.out/filename).open('w',newline='') as f:
   cols=list(dict.fromkeys(k for r in rows for k in r));w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)
 styles=getSampleStyleSheet();styles.add(ParagraphStyle(name='Small',fontName='Helvetica',fontSize=9,leading=12,spaceAfter=8));styles.add(ParagraphStyle(name='Cell',fontName='Helvetica',fontSize=8,leading=10))
 P=lambda s:Paragraph(s,styles['Small']);C=lambda s:Paragraph(str(s),styles['Cell'])
 def tbl(rows,widths):
  t=Table([[C(x) for x in row] for row in rows],colWidths=widths,repeatRows=1,hAlign='LEFT');t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#E9EEF3')),('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),7),('BOTTOMPADDING',(0,0),(-1,-1),7),('LINEBELOW',(0,0),(-1,-1),.3,colors.HexColor('#C9D2DD'))]));return t
 def val(g,k):
  v=g.get(k)
  return f"{v['median']:.2f}<br/>[{v['min']:.2f}-{v['max']:.2f}]" if v else '-'
 table=[['Condition','n','Five-site metal pass<br/>(seeds 1 / 2 / 3)','590 to APC11<br/>side chain (Å)','ZBR local RMSD<br/>to 2RT9 (Å)','549 contacts<br/>APC2 / APC11']]
 for condition,label in zip(ORDER,LABELS):
  g=groups[condition];assert g['models']==15
  counts=g.get('metal_pass_by_seed');passed=' / '.join(str(counts[str(s)]) for s in (1,2,3)) if counts else 'No ions supplied'
  rs=[r for r in models if r['condition']==condition]
  contacts=' / '.join(str(sum(r['distance549_'+p+'_sidechain_A']<=4 for r in rs)) for p in ('Anapc2','Anapc11')) if condition!='human_Zn5' else '-'
  table.append([label,15,passed,val(g,'distance590_Anapc11_sidechain_A'),val(g,'ZBR_2RT9_local_RMSD_A'),contacts])
 human=groups['human_Zn5'];h4=groups['H4_APC16']
 story=[Paragraph('Explicit-Zn and APC16 controls',styles['Title']),Paragraph('Table S4. Registered explicit-Zn control series',styles['Heading2']),P('V = D. valentini; N = D. r. nairensis; Emi2 is listed first. Each condition has three input seeds (1, 2, 3) with five diffusion samples per seed. All samples, including unsuccessful poses, are retained. Values are medians [minimum-maximum]. These are descriptive prediction samples, not biological replicates.'),tbl(table,[70,33,114,104,100,105]),Spacer(1,10),P('The final column counts models with a residue-549 side-chain heavy atom within 4 Å of any heavy atom of APC2 or APC11, respectively. In the four Zn5 native pairings, counts total 1/60 for APC2 and 3/60 for APC11. All residue-590 side-chain distances to either partner exceed 4 Å. The minimum distance between any examined Emi2 variable site (549/590) and APC2 variable site (632/654) is 33.72 Å. The occasional residue-549 contacts involve other partner positions; they are reported without inferring altered affinity.'),P('The current-server VV Zn0 and Zn5 jobs have identical protein constructs, seeds and template settings. Zn5 supplies two candidate ZBR and three APC11 ions. The remaining three Zn5 pairings were run only after the registered human-reconstruction and VV metal-site gates passed. Historical no-Zn S2b models remain a separate dataset; they are not pooled with this series.'),P('Five distinct ions were assigned to five candidate sites. Every prespecified donor distance had to lie between 1.5 and 3.0 Å. The second human EMI1 site uses its three observed protein donors in 9GAW; the Darevskia ZBR uses four expected donors per site. All ligand identities, atom names and distances are retained in metal_donors.csv. Site occupancy and geometry do not measure metal affinity.'),P('Human reconstruction: a single fit of APC2 C-alpha  residues 400-822 to 9GAW was applied to every chain. Primary limits were EMI1 ZBR pose RMSD &lt;=5 Å, APC11 pose RMSD &lt;=5 Å, locally fitted ZBR RMSD &lt;=3 Å, and valid five-site coordination simultaneously. At least 3/5 passing samples in at least 2/3 seeds were required. Templates were enabled; this is a technical reconstruction check, not blind validation.'),P('Human ZBR pose RMSD: '+val(human,'ZBR_pose_RMSD_A').replace('<br/>',' ')+' Å; APC11 pose RMSD: '+val(human,'APC11_pose_RMSD_A').replace('<br/>',' ')+' Å. Joint passes by seed: '+' / '.join(str(human['joint_pass_by_seed'][str(s)]) for s in (1,2,3))+'. Failures are included in the reported ranges.'),PageBreak(),Paragraph('Table S5. Conditional APC16 reconstruction control',styles['Heading2']),P('H4 contained the 10-aa Hsl1 peptide, full-length human CDC20, APC10 and APC1, two APC3 copies, and APC16. It was the prespecified conditional follow-up to H3. The original criteria and all 15 samples were retained.'),tbl([['D-box pose RMSD (Å)','APC10 pose RMSD (Å)','Reference contacts recovered','Joint passes<br/>(seeds 1 / 2 / 3)'],[val(h4,'dbox_pose_RMSD_A'),val(h4,'APC10_pose_RMSD_A'),val(h4,'reference_contact_recovery'),' / '.join(str(h4['joint_pass_by_seed'][str(s)]) for s in (1,2,3))]],[120,120,120,122]),Spacer(1,10),P('A single CDC20 C-alpha 168-471 fit to 5G04 was applied to all chains, without local Hsl1 or APC10 fitting. A joint pass required D-box backbone RMSD &lt;=2 Å, APC10-core pose RMSD &lt;=5 Å and at least 4/8 original Hsl1-APC10 residue-pair contacts at 4 Å. Repeatability required at least 3/5 passes in at least 2/3 seeds. Contact recovery is a fraction (0-1).'),P('H4 recovered approximate APC10 placement in part of the ensemble, but no H4 model passed the joint criterion. The registered stop rule therefore terminates scaffold expansion. These controls define the scope of the tested partial assemblies; they do not imply absence of biological APC10 binding or incompatibility of native Emi2 variants.'),P('Sources: PDB 5G04, 9GAW and 2RT9; exact input requests, seeds, references, archived outputs and the frozen evaluation protocol accompany the analysis. Every prediction is traced to its original archive and CIF SHA-256. Local 2RT9 fits concern the ZBR fold, separately from the pose of that region within APC/C.')]
 path=a.out/'Supplementary_Zn_APC16_controls.pdf';SimpleDocTemplate(str(path),pagesize=A4,leftMargin=20,rightMargin=20,topMargin=30,bottomMargin=30).build(story)
 (a.out/'manifest.json').write_text(json.dumps({'analysis_sha256':hashlib.sha256(a.analysis.read_bytes()).hexdigest(),'table_script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'models':105,'missing_jobs':[],'scope':'Registered technical controls; all samples retained; no functional or affinity test.'},indent=2)+'\n');print(path)
if __name__=='__main__':main()
