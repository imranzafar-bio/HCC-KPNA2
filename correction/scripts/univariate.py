from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import norm,false_discovery_control as bh
P=Path(__file__).resolve().parents[1];R=P.parent;T=P/'tables'
e=pd.read_csv(next(R.glob('chat_files/*/expression_normalized.tsv')),sep='\t',index_col=0);e.columns=e.columns.str.replace('.','-',regex=False)
r=pd.read_csv(R/'extension/inputs/archived_TCGA_risk.tsv',sep='\t').set_index('patient').sort_values('OS_months',ascending=False)
old=pd.read_csv(R/'extension/inputs/meta_DE.tsv',sep='\t');new=pd.read_csv(T/'meta_corrected_log2FC.tsv',sep='\t')
for name,m,threshold in [('archived',old,.8),('corrected',new,1)]:
 g=m[(m.FDR<.05)&(m.d.abs()>=threshold)&m.conc];genes=sorted(set(g.gene)&set(e.index));X=e.loc[genes,r.index].T.values;X=(X-X.mean(0))/X.std(0);valid=np.isfinite(X).all(0);X=X[:,valid];genes=np.array(genes)[valid];time=r.OS_months.values;ev=r.event.values.astype(bool);groups=[]
 for t in np.unique(time[ev]):
  ix=np.flatnonzero((time==t)&ev);last=np.flatnonzero(time>=t)[-1];groups.append((ix,last))
 b=np.zeros(X.shape[1])
 def calc(b):
  W=np.exp(np.clip(X*b,-50,50));s0=np.cumsum(W,0);s1=np.cumsum(W*X,0);s2=np.cumsum(W*X*X,0);U=np.zeros_like(b);I=np.zeros_like(b)
  for ix,last in groups:
   d=len(ix);U+=X[ix].sum(0);e0=W[ix].sum(0);e1=(W[ix]*X[ix]).sum(0);e2=(W[ix]*X[ix]**2).sum(0)
   for j in range(d):
    a=j/d;z0=s0[last]-a*e0;z1=s1[last]-a*e1;z2=s2[last]-a*e2;mean=z1/z0;U-=mean;I+=z2/z0-mean**2
  return U,I
 for i in range(30):
  U,I=calc(b);delta=np.divide(U,I,out=np.zeros_like(U),where=I>0);b+=np.clip(delta,-1,1)
  if max(abs(delta))<1e-8:break
 U,I=calc(b);se=1/np.sqrt(I);p=2*norm.sf(abs(b/se))
 d=pd.DataFrame({'gene':genes,'coef':b,'HR':np.exp(b),'lo':np.exp(b-1.96*se),'hi':np.exp(b+1.96*se),'p':p,'FDR':bh(p)}).sort_values('p');d.to_csv(T/f'univariate_{name}.tsv',sep='\t',index=False)
 print(name,len(d),sum(d.FDR<.05),'KPNA2',d[d.gene=='KPNA2'].to_dict('records'),'top',d.head(3).gene.tolist(),flush=True)
 if name=='archived':
  a=pd.read_csv(R/'original/supp/Supplementary_Tables/S6_univariate_cox.tsv',sep='\t');q=d.merge(a,on='gene',suffixes=('_new','_old'));print('HR max diff',abs(q.HR_new-q.HR_old).max(),'correlation',q.HR_new.corr(q.HR_old),flush=True)
