from pathlib import Path
import pandas as pd,numpy as np,re,io
from scipy import stats
from scipy.stats import false_discovery_control as bh
P=Path(__file__).resolve().parents[1];ROOT=P.parent;R=ROOT/'raw';T=P/'tables'
f=open(R/'GPL570_probe_annotation.txt')
for l in f:
 if l.startswith('ID\t'):break
a=pd.read_csv(f,sep='\t',names=l.strip().split('\t'),dtype=str,low_memory=False)
a=a[['ID','Gene symbol']].dropna();a=a[~a['Gene symbol'].str.contains('///',regex=False)].drop_duplicates('ID');mapping=a.set_index('ID')['Gene symbol']
old=pd.read_csv(ROOT/'extension/inputs/meta_DE.tsv',sep='\t').set_index('gene')
original={};correct={};sens={};counts=[];meta_rows=[]
for gse,log in [('GSE84402',True),('GSE101685',False),('GSE62232',True)]:
 meta={}
 with open(R/(gse+'_expression_clinical.txt')) as f:
  for l in f:
   if l.startswith('!Sample_'):
    a=l.rstrip('\n').split('\t');meta.setdefault(a[0],[]).append([v.strip('"') for v in a[1:]])
   if l.startswith('!series_matrix_table_begin'):break
  e=pd.read_csv(f,sep='\t',index_col=0);e=e.loc[e.index!='!series_matrix_table_end'].apply(pd.to_numeric,errors='coerce')
 src=meta['!Sample_source_name_ch1'][0];title=meta['!Sample_title'][0]
 tumor=np.array(['carcinoma' in s.lower() and not re.search('non.?cancer|non tumor|normal',s,re.I) for s in src])
 e=e.loc[e.index.intersection(mapping.index)]
 if log:e=np.log2(e.clip(lower=1)+1)
 # original max-IQR collapse
 iqr=e.quantile(.75,axis=1)-e.quantile(.25,axis=1)
 keep=iqr.groupby(mapping.loc[e.index]).idxmax();x=e.loc[keep.values].copy();x.index=keep.index
 a1=x.loc[:,tumor];b1=x.loc[:,~tumor]
 n1,n2=a1.shape[1],b1.shape[1];diff=a1.mean(1)-b1.mean(1);sd=np.sqrt((a1.var(1)+b1.var(1))/2);d=diff/sd
 original[gse]=pd.DataFrame({'d':d,'v':(n1+n2)/(n1*n2)+d*d/(2*(n1+n2))})
 # corrected median probe collapse and replicate collapse; use original normalized scale.
 z=e.groupby(mapping.loc[e.index]).median();z.columns=title
 if gse=='GSE62232':
  ids=[re.sub(r'\.rep\d+$','',i) for i in title]
  z=z.T.groupby(ids,sort=False).mean().T
  ta=[c for c in z.columns if c.endswith('T')];no=[c for c in z.columns if c.endswith('N')]
 elif gse=='GSE84402':
  ta=[v for v,b in zip(title,tumor) if b];no=[v for v,b in zip(title,tumor) if not b]
  # Explicit sample numbering and age/gender match.
  for t,n in zip(ta,no): assert int(re.search(r'sample(\d+)',n).group(1))==int(re.search(r'sample(\d+)',t).group(1))+1
 else:ta=[v for v,b in zip(title,tumor) if b];no=[v for v,b in zip(title,tumor) if not b]
 A=z[ta];B=z[no];n1,n2=A.shape[1],B.shape[1];fc=A.mean(1)-B.mean(1)
 if gse=='GSE84402':
  delta=A.values-B.values;v=pd.Series(np.nanvar(delta,axis=1,ddof=1)/n1,index=z.index);p=stats.ttest_rel(A.values,B.values,axis=1,nan_policy='omit').pvalue
 else:
  v=A.var(1)/n1+B.var(1)/n2;p=stats.ttest_ind(A,B,axis=1,equal_var=False,nan_policy='omit').pvalue
 # GSE101685 IDs overlap, but matching not asserted by GEO: sensitivity paired subset.
 if gse=='GSE101685':
  pm={re.match(r'(\d+)N$',n).group(1):n for n in no};tm={re.match(r'(\d+)T1$',t).group(1):t for t in ta if re.match(r'(\d+)T1$',t)};same=sorted(pm.keys()&tm.keys());delta=z[[tm[k] for k in same]].values-z[[pm[k] for k in same]].values
  sdelt=pd.Series(np.nanvar(delta,axis=1,ddof=1)/len(same),index=z.index);sens[gse]=pd.DataFrame({'d':delta.mean(1),'v':sdelt.values},index=z.index)
 out=pd.DataFrame({'d':fc,'v':v,'p':p}).replace([np.inf,-np.inf],np.nan).dropna();out=out[out.v>0];out['FDR']=bh(out.p);out.to_csv(T/f'{gse}_corrected_DE.tsv',sep='\t');correct[gse]=out[['d','v']]
 counts.append([gse,sum(tumor),sum(~tumor),n1,n2,len(out),int(((out.FDR<.05)&(out.d.abs()>=1)).sum())])
 print(counts[-1],flush=True)
def meta(D):
 genes=sorted(set.intersection(*[set(x.index) for x in D.values()]));ds=np.column_stack([x.loc[genes,'d'] for x in D.values()]);vs=np.column_stack([x.loc[genes,'v'] for x in D.values()]);good=np.isfinite(ds).all(1)&np.isfinite(vs).all(1)&(vs>0).all(1);ds=ds[good];vs=vs[good];genes=np.array(genes)[good];w=1/vs;k=ds.shape[1];mu=(w*ds).sum(1)/w.sum(1);Q=(w*(ds-mu[:,None])**2).sum(1);C=w.sum(1)-(w*w).sum(1)/w.sum(1);tau=np.maximum(0,(Q-(k-1))/C);wr=1/(vs+tau[:,None]);m=(wr*ds).sum(1)/wr.sum(1);se=1/np.sqrt(wr.sum(1));p=2*stats.norm.sf(abs(m/se));hk=np.sqrt(np.maximum(1,(wr*(ds-m[:,None])**2).sum(1)/(k-1))/wr.sum(1));ph=2*stats.t.sf(abs(m/hk),k-1)
 return pd.DataFrame({'d':m,'se':se,'p':p,'FDR':bh(p),'I2':np.maximum(0,(Q-(k-1))/np.maximum(Q,1e-12))*100,'conc':(np.sign(ds)==np.sign(m[:,None])).all(1),'tau2':tau,'HK_p':ph,'HK_FDR':bh(ph)},index=pd.Index(genes,name='gene'))
o=meta(original);c=meta(correct);o.to_csv(T/'meta_original_reproduction.tsv',sep='\t');c['immune']=c.index.isin(old.index[old.immune]);c.to_csv(T/'meta_corrected_log2FC.tsv',sep='\t')
om=o.join(old[['d','FDR']],lsuffix='_reproduced',rsuffix='_archived');print('original d corr',om.d_reproduced.corr(om.d_archived),'max_abs',abs(om.d_reproduced-om.d_archived).max(),flush=True)
summary=[]
for label,d,threshold in [('reproduced',o,.8),('corrected',c,1),('paired_subset_sensitivity',meta({**correct,**sens}),1)]+[(f'leave_out_{k}',meta({j:v for j,v in correct.items() if j!=k}),1) for k in correct]:
 s=d[(d.FDR<.05)&(d.d.abs()>=threshold)&d.conc];summary.append([label,len(d),len(s),sum(s.d>0),sum(s.d<0),sum(s.index.isin(old.index[old.immune])),int(((d.HK_FDR<.05)&(d.d.abs()>=threshold)&d.conc).sum())])
 d.to_csv(T/f'meta_{label}.tsv',sep='\t')
pd.DataFrame(summary,columns=['analysis','genes','DEG','up','down','immune_DEG','HK_DEG']).to_csv(T/'meta_sensitivity_summary.tsv',sep='\t',index=False)
pd.DataFrame(counts,columns=['cohort','tumor_records','normal_records','tumor_units','normal_units','genes','DEG']).to_csv(T/'GEO_sample_QC.tsv',sep='\t',index=False)
print(summary,flush=True)
