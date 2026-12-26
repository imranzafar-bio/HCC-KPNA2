from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import hypergeom,false_discovery_control
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import gseapy as gp
P=Path(__file__).resolve().parents[1]; I=P/'refs';T=P/'tables';F=P/'figures'
d=pd.read_csv(I/'meta_DE.tsv',sep='\t').dropna(subset=['d','se']).drop_duplicates('gene')
d=d[d.se>0].copy(); d['rank']=d.d/d.se
u=set(d.gene); imm=set(d.loc[d.immune,'gene'])
sig=d[(d.FDR<.05)&(d.d.abs()>=1)&(d.conc==1)]
libs={}
for p in I.glob('*.gmt'):
 if p.stem in ['TRRUST_Transcription_Factors_2019','miRTarBase_2017']:continue
 gs={}
 for line in p.read_text().splitlines():
  a=line.split('\t')
  if len(a)>2: gs[a[0]]=set(x.strip().split(',')[0] for x in a[2:] if x.strip())
 if len(gs)>10:libs[p.stem]=gs
results=[]
for lib,gs in libs.items():
 for group,bg,sub in [('all',u,sig),('immune',imm,sig[sig.immune])]:
  for direction,ss in [('up',sub[sub.d>0]),('down',sub[sub.d<0])]:
   query=set(ss.gene)&bg
   rows=[]
   for term,gg in gs.items():
    members=gg&bg; n=len(members); overlap=query&members; k=len(overlap)
    if not 10<=n<=500:continue
    rows.append([lib,group,direction,term,len(bg),len(query),n,k,hypergeom.sf(k-1,len(bg),n,len(query)),k/(n*len(query)/len(bg)), ';'.join(sorted(overlap))])
   if rows:
    df=pd.DataFrame(rows,columns=['library','universe','direction','term','background_n','query_n','set_n','overlap_n','p','fold_enrichment','genes']);df['FDR']=false_discovery_control(df.p);results.append(df)
r=pd.concat(results);r.to_csv(T/'ORA_all.tsv',sep='\t',index=False)
summary=r.groupby(['library','universe','direction']).agg(tested=('p','size'),significant=('FDR',lambda x:(x<.05).sum())).reset_index();summary.to_csv(T/'ORA_summary.tsv',sep='\t',index=False);print(summary.to_string(index=False),flush=True)
rnk=d[['gene','rank']].sort_values(['rank','gene'],ascending=[False,True]);rnk.to_csv(T/'GSEA_rank.tsv',sep='\t',index=False)
def savefig(fig,name):
 for ext in ('png','pdf'):fig.savefig(F/(name+'.'+ext),dpi=600,bbox_inches='tight')
 plt.close(fig)
for lib in libs:
 top=r[(r.library==lib)&(r.universe=='all')&(r.FDR<.05)].sort_values('FDR').groupby('direction',group_keys=False).head(6).copy()
 if top.empty:continue
 top=top.sort_values(['direction','FDR'],ascending=[True,False]);fig,ax=plt.subplots(figsize=(8,max(3,0.42*len(top)+1)));labels=[x[:75] for x in top.term]
 ax.barh(range(len(top)),-np.log10(top.FDR.clip(lower=1e-300)),color=['#B64242' if x=='up' else '#246B9B' for x in top.direction]);ax.set_yticks(range(len(top)),labels);ax.set_xlabel('−log10(BH FDR)');ax.set_title(lib.replace('_',' '));ax.spines[['top','right']].set_visible(False);savefig(fig,'ORA_'+lib)
for lib in ('MSigDB_Hallmark_2020','KEGG_2021_Human','Reactome_2022'):
 if lib not in libs:continue
 gs={k:sorted(v) for k,v in libs[lib].items()}
 pre=gp.prerank(rnk=rnk,gene_sets=gs,min_size=15,max_size=500,permutation_num=1000,seed=42,threads=4,outdir=None,verbose=False)
 res=pre.res2d.copy();res.to_csv(T/('GSEA_'+lib+'.tsv'),sep='\t',index=False);print(lib,len(res),'FDR<.05',sum(pd.to_numeric(res['FDR q-val'])<.05),flush=True)
 top=res.sort_values('FDR q-val').head(14).sort_values('NES');fig,ax=plt.subplots(figsize=(8,6));ax.barh(range(len(top)),top.NES.astype(float),color=['#B64242' if x>0 else '#246B9B' for x in top.NES.astype(float)]);ax.set_yticks(range(len(top)),[x[:70] for x in top.Term]);ax.axvline(0,color='black',lw=.6);ax.set_xlabel('Normalized enrichment score');ax.set_title(lib.replace('_',' '));ax.spines[['top','right']].set_visible(False);savefig(fig,'GSEA_'+lib)
 if lib=='MSigDB_Hallmark_2020':
  for term in res.sort_values('FDR q-val').head(2).Term:
   gp.gseaplot(rank_metric=pre.ranking,term=term,**pre.results[term],ofname=str(F/('GSEA_curve_'+term.replace('/','_')+'.pdf')))
