from pathlib import Path
import pandas as pd,numpy as np,tarfile,io,zipfile,re
from scipy.stats import rankdata,spearmanr,false_discovery_control as bh
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem import Descriptors,rdMolDescriptors,Crippen,FilterCatalog
P=Path(__file__).resolve().parents[1];R=P.parent;Q=P/'refs';T=P/'tables'
e=pd.read_csv(next(R.glob('chat_files/*/expression_normalized.tsv')),sep='\t',index_col=0);e.columns=e.columns.str.replace('.','-',regex=False)
r=pd.read_csv(R/'extension/inputs/archived_TCGA_risk.tsv',sep='\t').set_index('patient')
with tarfile.open(Q/'estimate.tar.gz') as t:
 gmt=t.extractfile('estimate/inst/extdata/SI_geneset.gmt').read().decode();com=pd.read_csv(t.extractfile('estimate/inst/extdata/common_genes.txt'),sep='\t').GeneSymbol
X=e.loc[e.index.intersection(com)].dropna();rank=rankdata(X.values,axis=0)*10000/len(X);order=np.argsort(-rank,axis=0,kind='stable');scores={};cov=[]
for line in gmt.splitlines():
 a=line.split('\t');g=set(a[2:]);mask=X.index.isin(g);hit=mask[order];corr=np.take_along_axis(rank,order,axis=0)**.25;pn=hit*corr;pn=pn/pn.sum(0);p0=(~hit)/(len(mask)-sum(mask));scores[a[0]]=np.cumsum(pn-p0,axis=0).sum(0);cov.append([a[0],len(g),sum(mask)])
d=pd.DataFrame(scores,index=X.columns);d['ESTIMATEScore']=d.sum(1);d.to_csv(T/'ESTIMATE_scores.tsv',sep='\t');pd.DataFrame(cov,columns=['signature','reference_n','matched_n']).to_csv(T/'ESTIMATE_coverage.tsv',sep='\t',index=False)
rows=[]
for x in d.columns:
 for lab,v in [('KPNA2',e.loc['KPNA2']),('archived_risk',r.risk)]:
  b=pd.concat([d[x],v],axis=1,join='inner').dropna();rho,p=spearmanr(b.iloc[:,0],b.iloc[:,1]);rows.append([x,lab,len(b),rho,p])
a=pd.DataFrame(rows,columns=['signature','predictor','n','rho','p']);a['FDR']=a.groupby('predictor').p.transform(bh);a.to_csv(T/'ESTIMATE_correlations.tsv',sep='\t',index=False)
print('ESTIMATE',cov,flush=True)
targets=['KPNA2','EZH2','AURKB']
for name in ['HPA_cancer','HPA_CPTAC','HPA_normal']:
 p=Q/(name+'.zip')
 if not p.exists():continue
 try:
  with zipfile.ZipFile(p) as z:d=pd.read_csv(z.open(z.namelist()[0]),sep='\t')
  if 'Cancer' in d.columns:
   print(name,'cancer types',d.Cancer.unique(),flush=True);d=d[d.Cancer.str.contains('liver|LIHC|HCC',case=False,na=False)]
  elif 'Tissue' in d.columns:d=d[d.Tissue.str.contains('liver',case=False,na=False)]
  d[d['Gene name'].isin(targets)].to_csv(T/(name+'_targets.tsv'),sep='\t',index=False)
 except Exception as ex:print(name,ex,flush=True)
# Original pose outputs, ligand SDF molecular properties and basic grid/receptor geometry.
z=zipfile.ZipFile(R/'raw/3 Dockings July.zip');rows=[];props=[]
params=FilterCatalog.FilterCatalogParams();params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS);catalog=FilterCatalog.FilterCatalog(params)
def atoms(s):
 a=[]
 for l in s.splitlines():
  if l.startswith(('ATOM  ','HETATM')):
   typ=l.split()[-1]
   if typ in ['H','HD','HS']:continue
   try:a.append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
   except:continue
 return np.array(a)
for f in z.namelist():
 if not re.search(r'/(AURKB|KPNA2|EZH2)/\d+/out.pdbqt$',f):continue
 base=f.rsplit('/',1)[0];target,run=base.split('/')[-2:];s=z.read(f).decode(errors='replace');scores=re.findall(r'REMARK VINA RESULT:\s+([-\d.]+)',s);pose=s.split('ENDMDL')[0];L=atoms(pose);rec=atoms(z.read(base+'/protein.pdbqt').decode(errors='replace'));cf=dict(re.findall(r'(\w+)\s*=\s*([^\r\n]+)',z.read(base+'/conf.txt').decode()))
 center=np.array([float(cf['center_'+p]) for p in 'xyz']);size=np.array([float(cf['size_'+p]) for p in 'xyz']);dist=cdist(L,rec);mind=dist.min(1)
 rows.append([target,run,len(scores),float(scores[0]),len(L),len(rec),float(mind.min()),int(sum(mind<1.5)),int(sum(mind<=4)),int(np.any(abs(L-center)>size/2,axis=1).sum()),*center,*size,cf.get('exhaustiveness','')])
 files=[p for p in z.namelist() if p.startswith(base+'/ZINC') and p.endswith('.sdf')];name=files[0].rsplit('/',1)[-1] if files else 'ligand.sdf';raw=z.read(files[0] if files else base+'/ligand.sdf')
 mol=next(iter(Chem.ForwardSDMolSupplier(io.BytesIO(raw),removeHs=True)),None)
 if mol is None:continue
 mw=Descriptors.MolWt(mol);logp=Crippen.MolLogP(mol);hbd=rdMolDescriptors.CalcNumHBD(mol);hba=rdMolDescriptors.CalcNumHBA(mol);psa=rdMolDescriptors.CalcTPSA(mol);rot=rdMolDescriptors.CalcNumRotatableBonds(mol)
 props.append([target,run,name,Chem.MolToSmiles(mol),mw,logp,hbd,hba,psa,rot,rdMolDescriptors.CalcFractionCSP3(mol),sum([mw>500,logp>5,hbd>5,hba>10]),psa<=140 and rot<=10,';'.join(x.GetDescription() for x in catalog.GetMatches(mol))])
pd.DataFrame(rows,columns=['target','run','poses','best_score','heavy_pose_atoms','heavy_receptor_atoms','min_distance_A','pose_atoms_under_1_5A','pose_atoms_within_4A','atoms_outside_grid','center_x','center_y','center_z','size_x','size_y','size_z','exhaustiveness']).to_csv(T/'docking_pose_audit.tsv',sep='\t',index=False)
pd.DataFrame(props,columns=['target','run','SDF','SMILES','MW','cLogP','HBD','HBA','TPSA','rotatable_bonds','Fsp3','Lipinski_violations','Veber_pass','PAINS_alerts']).to_csv(T/'ADME_physchem_screen.tsv',sep='\t',index=False)
print('docking',len(rows),'descriptors',len(props),flush=True)
