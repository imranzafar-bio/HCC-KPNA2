from pathlib import Path
import hashlib
import pandas as pd,numpy as np
from scipy.stats import spearmanr,false_discovery_control
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parents[1];T=P/'tables';F=P/'figures'
source=P/'TCGA.Kallisto.fullIDs.cibersort.relative.tsv'
x=pd.read_csv(source,sep='\t')
cells=x.columns[2:24].tolist()
assert len(cells)==22
y=x.loc[x.CancerType.eq('LIHC')].copy()
y['patient']=y.SampleID.str.replace('.','-',regex=False).str[:12]
y['sample_type']=y.SampleID.str.split('.').str[3].str[:2]
y=y[y.sample_type.eq('01')].set_index('patient')
assert y.index.is_unique and len(y)==371
assert y[cells].notna().all().all() and y[cells].ge(0).all().all() and y[cells].le(1).all().all()
assert np.allclose(y[cells].sum(axis=1),1,atol=1e-8) and y['P.value'].between(0,1).all()
link=pd.read_csv(T/'sample_linkage.tsv',sep='\t',index_col=0)
assert set(link.index)==set(y.index)
d=y.join(link,validate='one_to_one')
d.to_csv(T/'GDC_LIHC_primary_matched.tsv',sep='\t')
rows=[]
for subset,sub in [('All primary tumours',d),('Deconvolution P < 0.05',d[d['P.value']<.05])]:
 for pred in ['KPNA2_log2','risk']:
  for cell in cells:
   z=sub[[pred,cell]].dropna(); n=len(z)
   rho,p=spearmanr(z[pred],z[cell]) if n>=3 and z[cell].nunique()>1 and z[pred].nunique()>1 else (np.nan,np.nan)
   rows.append((subset,pred,cell,n,rho,p))
r=pd.DataFrame(rows,columns=['subset','predictor','cell','n','rho','p'])
r['FDR']=r.groupby(['subset','predictor']).p.transform(lambda a:false_discovery_control(a.fillna(1)))
r.to_csv(T/'CIBERSORT_correlations.tsv',sep='\t',index=False)
r[r.FDR<.05].to_csv(T/'FDR_significant.tsv',sep='\t',index=False)
summary=[]
for subset,sub in [('All primary tumours',d),('Deconvolution P < 0.05',d[d['P.value']<.05])]:
 for c in cells:summary.append([subset,c,len(sub),sub[c].mean(),sub[c].median(),sub[c].quantile(.25),sub[c].quantile(.75),sum(sub[c]>0)])
pd.DataFrame(summary,columns=['subset','cell','n','mean','median','q25','q75','nonzero']).to_csv(T/'fraction_summary.tsv',sep='\t',index=False)
print('Raw rows',len(x),'LIHC all',sum(x.CancerType.eq('LIHC')),'Primary',len(d),'risk',d.risk.notna().sum(),'P<.05',sum(d['P.value']<.05),'P<.05 risk',d.loc[d['P.value']<.05,'risk'].notna().sum())
print(r[r.FDR<.05].to_string(index=False))
with (T/'QC.txt').open('w') as f:
 f.write(f'Source SHA256 {hashlib.sha256(source.read_bytes()).hexdigest()}\nPan-cancer rows {len(x)}\nLIHC rows {sum(x.CancerType.eq("LIHC"))}\nPrimary tumour 01 rows {len(d)}; unique patients {d.index.nunique()}\nMatched KPNA2 {d.KPNA2_log2.notna().sum()}; risk {d.risk.notna().sum()}\nFraction sum max absolute error {np.max(abs(d[cells].sum(axis=1)-1))}\nP<0.05 {sum(d["P.value"]<.05)}; risk matched {d.loc[d["P.value"]<.05,"risk"].notna().sum()}\n')
for pred in ['KPNA2_log2','risk']:
 fig,ax=plt.subplots(figsize=(10,7))
 q=r[(r.predictor==pred)&(r.subset=='All primary tumours')].sort_values('rho')
 s=r[(r.predictor==pred)&(r.subset=='Deconvolution P < 0.05')].set_index('cell').reindex(q.cell)
 t=np.arange(len(q));ax.barh(t-.18,q.rho,height=.36,color='#397796',label='All matched');ax.barh(t+.18,s.rho,height=.36,color='#d68a49',label='Deconvolution P < 0.05')
 ax.set_yticks(t,q.cell.str.replace('.',' ',regex=False));ax.axvline(0,color='#555555',lw=.7);ax.set_xlim(-.65,.65);ax.set_xlabel('Spearman rank correlation');ax.set_title(('KPNA2 expression' if pred=='KPNA2_log2' else 'Archived prognostic risk')+' vs published CIBERSORT fractions');ax.legend(loc='lower right',frameon=False)
 for i,(_,row) in enumerate(q.iterrows()):
  if row.FDR<.05:ax.text(row.rho+(.012 if row.rho>=0 else -.012),i-.18,'*',ha='left' if row.rho>=0 else 'right',va='center',fontsize=10)
 for i,(_,row) in enumerate(s.iterrows()):
  if row.FDR<.05:ax.text(row.rho+(.012 if row.rho>=0 else -.012),i+.18,'*',ha='left' if row.rho>=0 else 'right',va='center',fontsize=10)
 fig.text(.5,.01,'* BH-adjusted P < 0.05 within predictor and subset; descriptive associations',ha='center',fontsize=9)
 fig.tight_layout(rect=[0,.035,1,1]);fig.savefig(F/(pred+'_CIBERSORT.png'),dpi=600);fig.savefig(F/(pred+'_CIBERSORT.pdf'));plt.close(fig)
fig,ax=plt.subplots(figsize=(12,5));order=d.sort_values('KPNA2_log2');colors=plt.get_cmap('tab20').colors+('#333333','#aaaaaa');bottom=np.zeros(len(order))
for c,color in zip(cells,colors):
 ax.bar(np.arange(len(order)),order[c],bottom=bottom,width=1,label=c.replace('.',' '),color=color,linewidth=0);bottom+=order[c].values
ax.set(xlim=(-.5,len(order)-.5),ylim=(0,1),xlabel='371 primary tumours, ordered by KPNA2 expression',ylabel='Relative leukocyte fraction');ax.set_xticks([]);ax.legend(loc='center left',bbox_to_anchor=(1,.5),fontsize=7,frameon=False);fig.tight_layout();fig.savefig(F/'CIBERSORT_composition.png',dpi=600);fig.savefig(F/'CIBERSORT_composition.pdf');plt.close(fig)
