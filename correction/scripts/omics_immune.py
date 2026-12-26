from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr,hypergeom,false_discovery_control as bh
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import gseapy as gp
P=Path(__file__).resolve().parents[1];R=P.parent;T=P/'tables';F=P/'figures';Q=P/'refs'
def matrix(f):
 d=pd.read_csv(f,sep='\t',index_col=0);d.columns=d.columns.str.replace('.','-',regex=False);return d
e=matrix(next(R.glob('chat_files/*/expression_normalized.tsv')));cn=matrix(R/'raw/cnv_gistic.tsv');m=matrix(R/'raw/methylation_gene.tsv')
r=pd.read_csv(R/'extension/inputs/archived_TCGA_risk.tsv',sep='\t').set_index('patient')
clin=pd.read_csv(R/'raw/gdc_clinical.tsv',sep='\t')
common=sorted(set(e.columns)&set(cn.columns)&set(m.columns)&set(clin.submitter_id));print('4-way',len(common),'methyl raw min/max',m.min().min(),m.max().max(),'CNV categories',np.unique(cn.values[~np.isnan(cn.values)]),flush=True)
genes=['KPNA2','EZH2','AURKB']+list(pd.read_csv(R/'extension/inputs/model_rounded_coefficients.tsv',sep='\t').gene)
genes=list(dict.fromkeys(genes));rows=[]
for g in genes:
 if g not in cn.index or g not in m.index or g not in e.index:continue
 a=pd.DataFrame({'expr':e.loc[g,common],'CNV':cn.loc[g,common],'methyl_raw':m.loc[g,common]}).dropna()
 rhoC,pC=spearmanr(a.expr,a.CNV);rhoM,pM=spearmanr(a.expr,a.methyl_raw)
 rows.append([g,len(a),rhoC,pC,rhoM,pM,(a.CNV>=1).mean(),(a.CNV==2).mean(),(a.CNV<=-1).mean()])
 a.to_csv(T/f'omics_{g}_matched.tsv',sep='\t')
d=pd.DataFrame(rows,columns=['gene','n','rho_CNV','p_CNV','rho_methyl','p_methyl','gain_frac','amplification_frac','loss_frac']);d['FDR_CNV']=bh(d.p_CNV.fillna(1));d['FDR_methyl']=bh(d.p_methyl.fillna(1));d.to_csv(T/'omics_reanalysis.tsv',sep='\t',index=False)
mu=pd.read_csv(R/'raw/data_mutations.txt',sep='\t',usecols=['Hugo_Symbol','Tumor_Sample_Barcode','Variant_Classification','Chromosome','Start_Position','End_Position','Reference_Allele','Tumor_Seq_Allele2'])
mu['patient']=mu.Tumor_Sample_Barcode.str[:12];allp=mu.patient.unique();nonsyn=['Missense_Mutation','Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins','In_Frame_Del','In_Frame_Ins','Splice_Site','Translation_Start_Site','Nonstop_Mutation']
n=mu[mu.Variant_Classification.isin(nonsyn)].drop_duplicates(['patient','Chromosome','Start_Position','End_Position','Reference_Allele','Tumor_Seq_Allele2'])
top=n.groupby('Hugo_Symbol').patient.nunique().sort_values(ascending=False).rename('patients').to_frame();top['fraction_of_mutation_file_patients']=top.patients/len(allp);top.to_csv(T/'nonsynonymous_gene_frequency.tsv',sep='\t')
bur=n.groupby('patient').size().reindex(allp,fill_value=0);rr=r.join(bur.rename('nonsyn_count')).dropna(subset=['nonsyn_count']);rho,p=spearmanr(rr.risk,rr.nonsyn_count)
pd.DataFrame([['mutation_file_variants',len(mu)],['mutation_file_patients',len(allp)],['unique_nonsynonymous_variants',len(n)],['median_nonsyn_count',bur.median()],['matched_risk_n',len(rr)],['rho_risk_mutation_count',rho],['p',p]],columns=['metric','value']).to_csv(T/'mutation_QC.tsv',sep='\t',index=False);print('mutation',len(mu),len(allp),len(n),rho,p,flush=True)
# public MCPcounter formula: mean expression of matched markers, on supplied normalized log-scale matrix.
markers=pd.read_csv(Q/'MCPcounter_genes.txt',sep='\t');scores={};cov=[]
for k,b in markers.groupby('Cell population'):
 gs=set(b['HUGO symbols']);match=sorted(gs&set(e.index));scores[k]=e.loc[match].mean(0);cov.append([k,len(gs),len(match)])
mc=pd.DataFrame(scores);mc.to_csv(T/'MCPcounter_scores.tsv',sep='\t');pd.DataFrame(cov,columns=['cell_population','reference_markers','matched']).to_csv(T/'MCPcounter_coverage.tsv',sep='\t',index=False)
# Hallmark ssGSEA: local, no external submission
gmt=R/'extension/inputs/MSigDB_Hallmark_2020.gmt';gs={}
for l in gmt.read_text().splitlines():
 a=l.split('\t');gs[a[0]]=[x for x in a[2:] if x]
ss=gp.ssgsea(data=e,gene_sets=gs,min_size=15,max_size=500,sample_norm_method='rank',permutation_num=0,threads=4,seed=42,outdir=None,verbose=False)
sr=ss.res2d;sr.to_csv(T/'Hallmark_ssGSEA.tsv',sep='\t',index=False);wide=sr.pivot(index='Name',columns='Term',values='NES').astype(float)
# exploratory correlations in original score (same training cohort); separate families
rows=[]
for category,dat in [('MCPcounter',mc),('Hallmark_ssGSEA',wide),('checkpoint',e.loc[e.index.intersection(['PDCD1','CD274','PDCD1LG2','CTLA4','LAG3','TIGIT','HAVCR2','VSIR','CD276','ICOS','TNFRSF9'])].T)]:
 for label in dat.columns:
  for pred,xx in [('archived_risk',r.risk),('KPNA2',e.loc['KPNA2'])]:
   joined=pd.concat([dat[label],xx],axis=1,join='inner').dropna();rho,p=spearmanr(joined.iloc[:,0],joined.iloc[:,1]);rows.append([category,label,pred,len(joined),rho,p])
C=pd.DataFrame(rows,columns=['family','feature','predictor','n','rho','p']);C['FDR']=C.groupby(['family','predictor']).p.transform(lambda p:bh(p.fillna(1)));C.to_csv(T/'immune_pathway_checkpoint_correlations.tsv',sep='\t',index=False)
# TF and miRNA target enrichment: corrected DEGs vs tested background; descriptive annotations.
meta=pd.read_csv(T/'meta_corrected_log2FC.tsv',sep='\t');univ=set(meta.gene);sel=meta[(meta.FDR<.05)&(meta.d.abs()>=1)&meta.conc];reg=[];edges=[]
for lib in ['TRRUST_Transcription_Factors_2019','miRTarBase_2017']:
 for line in (Q/(lib+'.gmt')).read_text().splitlines():
  a=line.split('\t');term=a[0];g=set(x.split(',')[0] for x in a[2:] if x)&univ
  if lib.startswith('TRRUST') and not term.endswith(' human'):continue
  if lib.startswith('miRTarBase') and not term.lower().startswith('hsa-'):continue
  if not 10<=len(g)<=500:continue
  for direction,x in [('up',set(sel.loc[sel.d>0,'gene'])),('down',set(sel.loc[sel.d<0,'gene']))]:
   k=g&x;p=hypergeom.sf(len(k)-1,len(univ),len(g),len(x));reg.append([lib,term,direction,len(g),len(x),len(k),p,';'.join(sorted(k))])
  for target in g&{'KPNA2','EZH2','AURKB'}:edges.append([lib,term,target])
D=pd.DataFrame(reg,columns=['library','regulator','direction','set_size','query_size','overlap','p','genes']);D['FDR']=D.groupby(['library','direction']).p.transform(bh);D.to_csv(T/'regulator_ORA.tsv',sep='\t',index=False);pd.DataFrame(edges,columns=['library','regulator','target']).to_csv(T/'regulator_target_annotations.tsv',sep='\t',index=False)
fig,ax=plt.subplots(figsize=(8,5));x=C[(C.family=='MCPcounter')&(C.predictor=='KPNA2')].sort_values('rho');ax.barh(x.feature,x.rho,color=['#3979A2' if k<0 else '#C65347' for k in x.rho]);ax.axvline(0,color='black',lw=.6);ax.set(xlabel='Spearman rho',title='KPNA2 vs MCP-counter population scores');fig.tight_layout();fig.savefig(F/'MCPcounter_KPNA2.png',dpi=600);fig.savefig(F/'MCPcounter_KPNA2.pdf')
print('MCP populations',len(mc.columns),'ssGSEA sets',len(wide.columns),'regulator sets',len(D),flush=True)
