from pathlib import Path
import sys,hashlib,importlib.metadata as im
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors
import torch
from admet_ai import ADMETModel
from admet_ai.admet_info import get_admet_info
from admet_ai.constants import DEFAULT_MODELS_DIR
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
P=Path(__file__).resolve().parents[1]; T=P/'tables'; F=P/'figures'
torch.set_num_threads(2)
src=pd.read_csv(T/'ligand_input_records.tsv',sep='\t')
src['canonical_SMILES']=src.SMILES.map(lambda s:Chem.MolToSmiles(Chem.MolFromSmiles(s),isomericSmiles=True))
assert src.canonical_SMILES.notna().all()
unique=src.drop_duplicates('canonical_SMILES').copy()
assert len(unique)==12
model=ADMETModel(drugbank_path=None,num_workers=0,include_physchem=True)
pred=model.predict(unique.canonical_SMILES.to_list())
assert len(pred)==len(unique) and pred.index.is_unique
pred.index.name='canonical_SMILES'
info=get_admet_info().copy()
info=info[info.id.isin(pred.columns)]
assert set(info.id)==set(pred.columns)
assert np.isfinite(pred.to_numpy()).all()
cls=info.loc[info.task_type.eq('classification'),'id'].tolist()
assert ((pred[cls]>=0)&(pred[cls]<=1)).all().all()
info.to_csv(T/'endpoint_dictionary.tsv',sep='\t',index=False)
mapping=src[['target','run','SDF','canonical_SMILES']].rename(columns={'SDF':'ligand'})
mapping['ligand']=mapping.ligand.str.replace('.sdf','',regex=False)
mapping.to_csv(T/'ligand_target_mapping.tsv',sep='\t',index=False)
out=unique[['SDF','canonical_SMILES']].merge(pred.reset_index(),on='canonical_SMILES',validate='one_to_one')
out['SDF']=out.SDF.str.replace('.sdf','',regex=False)
out.to_csv(T/'ADMET_AI_all_endpoints.tsv',sep='\t',index=False)
mapping.merge(pred.reset_index(),on='canonical_SMILES',validate='many_to_one').to_csv(T/'ADMET_AI_by_docking_run.tsv',sep='\t',index=False)
long=out.melt(id_vars=['SDF','canonical_SMILES'],var_name='id',value_name='prediction').merge(info,on='id',validate='many_to_one')
long.to_csv(T/'ADMET_AI_long.tsv',sep='\t',index=False)
# Report extrapolation proxy and bounds only; no automatic interpretation as experimentally safe.
qc=[]
for _,r in info.iterrows():
 if pd.notna(r.minimum) and pd.notna(r.maximum):
  for s,v in zip(out.SDF,out[r.id]):
   if v<r.minimum or v>r.maximum:qc.append((s,r.id,v,r.minimum,r.maximum))
pd.DataFrame(qc,columns=['ligand','endpoint','prediction','metadata_min','metadata_max']).to_csv(T/'endpoint_bound_flags.tsv',sep='\t',index=False)
# Display selected endpoint probabilities on original scale, not normalized or risk scores.
sel=['HIA_Hou','Bioavailability_Ma','Pgp_Broccatelli','CYP3A4_Veith','CYP2D6_Veith','hERG','AMES','DILI','ClinTox']
x=out.set_index('SDF')[sel].T
labels=['Intestinal absorption','Oral bioavailability','P-gp inhibition','CYP3A4 inhibition','CYP2D6 inhibition','hERG block','AMES mutagenicity','Drug-induced liver injury','Clinical toxicity']
fig,ax=plt.subplots(figsize=(12.5,5.3));sns.heatmap(x,ax=ax,cmap='viridis',vmin=0,vmax=1,annot=True,fmt='.2f',linewidths=.3,cbar_kws={'label':'Predicted positive-class score'},yticklabels=labels,annot_kws={'size':7})
ax.set_xlabel('Archived ZINC identifier');ax.set_ylabel('ADMET-AI endpoint');ax.tick_params(axis='x',labelrotation=55,labelsize=8);ax.tick_params(axis='y',labelrotation=0,labelsize=9);fig.tight_layout()
fig.savefig(F/'ADMET_selected_endpoint_probabilities.png',dpi=600);fig.savefig(F/'ADMET_selected_endpoint_probabilities.pdf')
# Compare selected continuous properties, no rescaling
reg=['Solubility_AqSolDB','PPBR_AZ','Clearance_Hepatocyte_AZ','Half_Life_Obach']
fig,axs=plt.subplots(2,2,figsize=(12,8)); 
for ax,k in zip(axs.flat,reg):
 q=info.set_index('id').loc[k];ax.barh(out.SDF,out[k],color='#306f8a');ax.set_xlabel(str(q['units']));ax.set_title(q['name']);ax.tick_params(axis='y',labelsize=7);ax.axvline(0,color='black',lw=.5)
fig.tight_layout();fig.savefig(F/'ADMET_selected_continuous_endpoints.png',dpi=600);fig.savefig(F/'ADMET_selected_continuous_endpoints.pdf')
with (P/'logs'/'model_provenance.txt').open('w') as f:
 for pkg in ['admet-ai','torch','chemprop','lightning','rdkit','pandas','numpy','seaborn']:
  print(pkg,im.version(pkg),file=f)
 for m in sorted(DEFAULT_MODELS_DIR.rglob('*.pt')):
  print(m.relative_to(DEFAULT_MODELS_DIR),hashlib.sha256(m.read_bytes()).hexdigest(),file=f)
 print('Unique ligands:',len(out),'prediction endpoints:',len(pred.columns),'classification:',len(cls),'regression/physchem:',len(pred.columns)-len(cls),file=f)
 print('Out-of-metadata-bounds flags:',len(qc),file=f)
print('DONE',len(out),len(pred.columns),info.groupby('category').size().to_dict(),'flags',len(qc))
print(out[['SDF']+sel+reg].to_string(index=False))
