from pathlib import Path
import hashlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr,false_discovery_control
P=Path(__file__).resolve().parents[1];T=P/'tables'
x=pd.read_csv(P/'timer_tcga.csv.gz');x=x[x.cell_type.str.endswith('-01')].copy();x['patient']=x.cell_type.str[:12];assert x.patient.is_unique
link=pd.read_csv(T/'sample_linkage.tsv',sep='\t',index_col=0)
d=link.join(x.set_index('patient'),how='inner',validate='one_to_one')
rel=[c for c in x if c.endswith('_CIBERSORT')];abs_=[c for c in x if c.endswith('_CIBERSORT-ABS')];assert len(rel)==len(abs_)==22
cols=rel+abs_;d[['cell_type','KPNA2_log2','risk']+cols].to_csv(T/'TIMER2_matched_CIBERSORT.tsv',sep='\t')
print('TIMER matched:',len(d),'risk',d.risk.notna().sum(),'max sum deviation',abs(d[rel].sum(axis=1)-1).max())
rows=[]
for mode,cs in [('relative',rel),('absolute_score',abs_)]:
 for p in ['KPNA2_log2','risk']:
  for c in cs:
   q=d[[p,c]].dropna();n=len(q);rho,pv=spearmanr(q[p],q[c]) if n>=3 and q[c].nunique()>1 else (np.nan,np.nan)
   rows.append([mode,p,c,n,rho,pv])
r=pd.DataFrame(rows,columns=['mode','predictor','cell','n','rho','p']);r['FDR']=r.groupby(['mode','predictor']).p.transform(lambda v:false_discovery_control(v.fillna(1)));r.to_csv(T/'TIMER2_CIBERSORT_correlations.tsv',sep='\t',index=False)
print(r[(r.FDR<.05)&(r['mode']=='relative')].to_string(index=False))
map_={'B.cells.naive':'B cell naive','B.cells.memory':'B cell memory','Plasma.cells':'B cell plasma','T.cells.CD8':'T cell CD8+','T.cells.CD4.naive':'T cell CD4+ naive','T.cells.CD4.memory.resting':'T cell CD4+ memory resting','T.cells.CD4.memory.activated':'T cell CD4+ memory activated','T.cells.follicular.helper':'T cell follicular helper','T.cells.regulatory..Tregs.':'T cell regulatory (Tregs)','T.cells.gamma.delta':'T cell gamma delta','NK.cells.resting':'NK cell resting','NK.cells.activated':'NK cell activated','Monocytes':'Monocyte','Macrophages.M0':'Macrophage M0','Macrophages.M1':'Macrophage M1','Macrophages.M2':'Macrophage M2','Dendritic.cells.resting':'Myeloid dendritic cell resting','Dendritic.cells.activated':'Myeloid dendritic cell activated','Mast.cells.resting':'Mast cell resting','Mast.cells.activated':'Mast cell activated','Eosinophils':'Eosinophil','Neutrophils':'Neutrophil'}
g=pd.read_csv(T/'CIBERSORT_correlations.tsv',sep='\t');g=g[g.subset.eq('All primary tumours')].copy();g['timer_cell']=g.cell.map(map_)+'_CIBERSORT';g=g.merge(r[r['mode'].eq('relative')],left_on=['predictor','timer_cell'],right_on=['predictor','cell'],suffixes=('_GDC','_TIMER'),validate='one_to_one');g['both_FDR_significant_same_direction']=(g.FDR_GDC<.05)&(g.FDR_TIMER<.05)&(np.sign(g.rho_GDC)==np.sign(g.rho_TIMER));g.to_csv(T/'GDC_TIMER2_cross_source_comparison.tsv',sep='\t',index=False)
print('Consistent:',g[g.both_FDR_significant_same_direction][['predictor','cell_GDC','rho_GDC','rho_TIMER','FDR_GDC','FDR_TIMER']].to_string(index=False))
with (T/'TIMER2_QC.txt').open('w') as f:print('SHA256',hashlib.sha256((P/'timer_tcga.csv.gz').read_bytes()).hexdigest(),'matched',len(d),'risk',d.risk.notna().sum(),'relative fraction sum max deviation',abs(d[rel].sum(axis=1)-1).max(),'missing relative',d[rel].isna().sum().sum(),file=f)
