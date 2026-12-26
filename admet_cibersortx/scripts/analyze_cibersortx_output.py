"""Run ONLY on genuine CIBERSORTx relative-LM22 output, not synthetic scores."""
import argparse
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr,false_discovery_control
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('output',type=Path);p.add_argument('--outdir',type=Path,default=Path('CIBERSORTx_analysis'));a=p.parse_args()
root=Path(__file__).resolve().parents[1];a.outdir.mkdir(parents=True,exist_ok=True)
x=pd.read_csv(a.output,sep='\t');x.columns=x.columns.str.strip();x=x.rename(columns={x.columns[0]:'Mixture'})
cells=['B cells naive','B cells memory','Plasma cells','T cells CD8','T cells CD4 naive','T cells CD4 memory resting','T cells CD4 memory activated','T cells follicular helper','T cells regulatory (Tregs)','T cells gamma delta','NK cells resting','NK cells activated','Monocytes','Macrophages M0','Macrophages M1','Macrophages M2','Dendritic cells resting','Dendritic cells activated','Mast cells resting','Mast cells activated','Eosinophils','Neutrophils']
assert len(set(cells)&set(x.columns))==22, 'Not a verified relative LM22 output'
pv=next((c for c in x.columns if c.lower().replace('-','').replace(' ','')=='pvalue'),None);assert pv,'Missing permutation P-value'
x=x.set_index('Mixture');assert x.index.is_unique
vals=x[cells].apply(pd.to_numeric,errors='raise');assert np.isfinite(vals).all().all() and ((vals>=0)&(vals<=1)).all().all()
assert np.allclose(vals.sum(axis=1),1,atol=0.005),'Not relative fractions summing to one'
x[pv]=pd.to_numeric(x[pv]);assert x[pv].between(0,1).all()
link=pd.read_csv(root/'tables'/'CIBERSORTx_sample_linkage.tsv',sep='\t',index_col=0)
assert set(x.index)<=set(link.index),'Unmatched sample identifiers'
d=x.join(link);d.to_csv(a.outdir/'matched_results.tsv',sep='\t')
rows=[]
for subset,sub in [('all',d),('deconvolution_P_lt_0.05',d[d[pv]<.05])]:
 for pred in ['KPNA2_log2','risk']:
  for cell in cells:
   z=sub[[pred,cell]].dropna();n=len(z)
   rho,pp=spearmanr(z[pred],z[cell]) if n>=3 and z[cell].nunique()>1 and z[pred].nunique()>1 else (np.nan,np.nan)
   rows.append([subset,pred,cell,n,rho,pp])
r=pd.DataFrame(rows,columns=['subset','predictor','cell','n','rho','p']);r['FDR']=r.groupby(['subset','predictor']).p.transform(lambda s:false_discovery_control(s.fillna(1)));r.to_csv(a.outdir/'correlations.tsv',sep='\t',index=False)
for pred in ['KPNA2_log2','risk']:
 q=r[(r.subset=='all')&(r.predictor==pred)].sort_values('rho');fig,ax=plt.subplots(figsize=(7,7));ax.barh(q.cell,q.rho,color=['#36648b' if v<0 else '#b34f3b' for v in q.rho]);ax.axvline(0,color='black',lw=.7);ax.set_xlabel('Spearman rho');ax.set_title(pred+' vs LM22 relative immune fractions');fig.tight_layout();fig.savefig(a.outdir/(pred+'_LM22.pdf'));fig.savefig(a.outdir/(pred+'_LM22.png'),dpi=600);plt.close(fig)
fig,ax=plt.subplots(figsize=(13,5));d[cells].plot.bar(stacked=True,width=1,ax=ax,legend=False);ax.set_xticks([]);ax.set_ylabel('Relative leukocyte fraction');ax.set_xlabel('TCGA-LIHC primary tumours');ax.legend(loc='center left',bbox_to_anchor=(1,0.5),fontsize=7);fig.tight_layout();fig.savefig(a.outdir/'LM22_composition.pdf');fig.savefig(a.outdir/'LM22_composition.png',dpi=600)
print('Samples:',len(d),'P<0.05:',int((d[pv]<.05).sum()),'risk matched:',d.risk.notna().sum())
