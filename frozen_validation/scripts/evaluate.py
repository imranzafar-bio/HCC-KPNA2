"""External assessment. No external outcome used to set weights, cutoff or scaling choice."""
from pathlib import Path
import gzip,io,json,hashlib,unicodedata,os
import numpy as np,pandas as pd
from lifelines import CoxPHFitter,KaplanMeierFitter
from lifelines.statistics import logrank_test,proportional_hazard_test
from lifelines.plotting import add_at_risk_counts
from sksurv.metrics import concordance_index_censored
from scipy.stats import norm
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parents[1];R=P.parent;T=P/'tables';F=P/'figures';I=P/'inputs';E=R/'extension/inputs'
M=pd.read_csv(T/'frozen_coefficients.tsv',sep='\t').set_index('gene');f=json.loads((T/'frozen_model.json').read_text());assert hashlib.sha256((T/'frozen_coefficients.tsv').read_bytes()).hexdigest()==f['sha256']['frozen_coefficients.tsv']
log2_only=os.environ.get('GSE76427_LOG2_ONLY')=='1'
if log2_only:
 T=T/'log2_GSE76427';F=F/'log2_GSE76427';T.mkdir(exist_ok=True);F.mkdir(exist_ok=True)
def read_geo(series,platform):
 meta={}
 with gzip.open(series,'rt') as fh:
  for l in fh:
   if l.startswith('!Sample_'):
    a=l.rstrip('\n').split('\t');meta.setdefault(a[0],[]).append([v.strip('"') for v in a[1:]])
   if l.startswith('!series_matrix_table_begin'):break
  x=pd.read_csv(fh,sep='\t',index_col=0);x=x.loc[x.index!='!series_matrix_table_end'].apply(pd.to_numeric,errors='coerce')
 with gzip.open(platform,'rt') as fh:
  for l in fh:
   if l.startswith('ID\t'):break
  a=pd.read_csv(fh,sep='\t',names=l.strip().split('\t'),dtype=str,low_memory=False)
 x.index=x.index.astype(str);a=a[['ID','Gene symbol']].dropna();a=a[~a['Gene symbol'].str.contains('///|//|;|,',regex=True)].drop_duplicates('ID');e=x.join(a.set_index('ID')['Gene symbol'],how='inner').groupby('Gene symbol').median()
 return e,meta
def stage(v):
 return pd.Series(v).astype(str).map(lambda s:unicodedata.normalize('NFKC',s)).str.extract(r'(IV|III|II|I)',expand=False).map({'I':1,'II':2,'III':3,'IV':4})
def load_cohorts():
 e,m=read_geo(E/'GSE14520_GPL3921_series_matrix.txt.gz',E/'GPL3921.annot.gz')
 c=pd.read_csv(E/'GSE14520_Extra_Supplement.txt.gz',sep='\t');c=c[c['Tissue Type']=='Tumor'].rename(columns={'Affy_GSM':'sample','ID':'patient','Survival months':'time','Survival status':'event','Age':'age','TNM staging':'stage'}).set_index('sample')
 c['stage']=stage(c.stage).values
 yield 'GSE14520',e,c[['patient','time','event','age','stage']]
 e,m=read_geo(E/'GSE76427_series_matrix.txt.gz',E/'GPL10558.annot.gz');chars={}
 for row in m['!Sample_characteristics_ch1']:
  a=[v.split(': ',1) for v in row];chars[a[0][0]]=[v[1] if len(v)>1 else '' for v in a]
 c=pd.DataFrame(chars,index=m['!Sample_geo_accession'][0]);c=c[c.tissue.str.lower().eq('primary hepatocellular carcinoma tumor')].copy();c['patient']=c['patient id'];c['time']=pd.to_numeric(c.duryears_os,errors='coerce')*12;c['event']=pd.to_numeric(c.event_os,errors='coerce');c['age']=pd.to_numeric(c['age (years)'],errors='coerce');c['stage']=stage(c.tnm_staging_clinical).values
 yield 'GSE76427',e,c[['patient','time','event','age','stage']]
 e,m=read_geo(I/'GSE116174_series_matrix.txt.gz',I/'GPL13158.annot.gz');a=pd.read_excel(io.BytesIO(gzip.open(I/'GSE116174_clinical.xls.gz','rb').read()),sheet_name='mRNA');a['mRNA.cel']=a['mRNA.cel'].astype(str);a=a.set_index('mRNA.cel')
 c=pd.DataFrame({'cel':m['!Sample_description'][0]},index=m['!Sample_geo_accession'][0]);c=c.join(a,on='cel',validate='one_to_one');c=c.rename(columns={'sampleID':'patient','Follow_up time(month)':'time','Event_death':'event','Age':'age','clinstage':'stage'});c['stage']=stage(c.stage).values
 yield 'GSE116174',e,c[['patient','time','event','age','stage']]
def ci(t,d,s):return concordance_index_censored(d.astype(bool),t,s)[0]
def auc(t,d,s,h):
 case=(t<=h)&(d==1);ctrl=t>h
 if case.sum()==0 or ctrl.sum()==0:return np.nan,int(case.sum()),int(ctrl.sum())
 km=KaplanMeierFitter().fit(t,event_observed=1-d);g=km.predict(np.nextafter(t[case],-np.inf)).to_numpy()
 if (g<=0).any():return np.nan,int(case.sum()),int(ctrl.sum())
 w=1/g;a=s[case,None];b=s[None,ctrl];return float((w[:,None]*((a>b)+.5*(a==b))).sum()/(w.sum()*ctrl.sum())),int(case.sum()),int(ctrl.sum())
out=[];horizon=[];coverage=[];adjust=[];qc=[];rng=np.random.default_rng(20261224)
for name,e,c in load_cohorts():
 if log2_only and name!='GSE76427':continue
 if log2_only:
  e=np.log2(e.where(e>0))
 c.index=c.index.astype(str);c=c.loc[c.index.intersection(e.columns)];assert c.index.is_unique and not c.patient.duplicated().any()
 genes=M.index.intersection(e.index);missing=M.index.difference(genes)
 for g in M.index:coverage.append([name,g,g in e.index])
 x=e.loc[genes,c.index].T
 means=x.mean();stds=x.std(ddof=0);available=genes[(stds>0).values & x.notna().all().values]
 complete=len(available)==len(M)
 qc.append([name,len(c),len(genes),len(available),';'.join(M.index.difference(available)),float(x.min().min()),float(x.max().max())])
 if not complete:
  print(name,'MISSING',list(M.index.difference(available)),flush=True)
 # Full model only; missing genes mean no full validation. Partial score reported clearly as exploratory.
 cols=available;adapt=(x[cols]-means[cols])/stds[cols]
 raw=(x[cols]-M.loc[cols,'training_mean'])/M.loc[cols,'training_scale']
 c['adapted_score']=adapt@M.loc[cols,'coefficient']-f['offset'];c['train_scaled_score']=raw@M.loc[cols,'coefficient']-f['offset']
 for k in ['time','event','age','stage']:c[k]=pd.to_numeric(c[k],errors='coerce')
 c=c[(c.time>0)&c.event.isin([0,1])].copy();c.to_csv(T/(name+'_scores.tsv'),sep='\t')
 pd.DataFrame({'gene':cols,'external_mean':means[cols],'external_SD':stds[cols]}).to_csv(T/(name+'_expression_scaling.tsv'),sep='\t',index=False)
 for score,mode in [('adapted_score','cohort_standardized'),('train_scaled_score','TCGA_scaler_direct_sensitivity')]:
  q=c.dropna(subset=[score]);t=q.time.to_numpy();d=q.event.astype(int).to_numpy();s=q[score].to_numpy();cut=f['training_median_cutoff'];high=s>cut
  b=pd.DataFrame({'time':t,'event':d,'score_train_SD':s/f['training_risk_sd']})
  fit=CoxPHFitter().fit(b,'time','event');z=fit.summary.loc['score_train_SD'];ph=proportional_hazard_test(fit,b,time_transform='rank').summary.loc['score_train_SD','p']
  cidx=ci(t,d,s);boot=[]
  for j in range(1000):
   k=rng.integers(0,len(q),len(q))
   try:boot.append(ci(t[k],d[k],s[k]))
   except ValueError:pass
  lo,hi=np.quantile(boot,[.025,.975]);lr=logrank_test(t[high],t[~high],d[high],d[~high]).p_value if high.any() and (~high).any() else np.nan
  tag=('full' if complete else 'partial')+'_'+mode
  out.append([name,tag,len(q),int(d.sum()),len(cols),float(z['exp(coef)']),float(z['exp(coef) lower 95%']),float(z['exp(coef) upper 95%']),float(z.p),float(ph),cidx,lo,hi,cut,int(high.sum()),int((~high).sum()),lr])
  for h in [12,36,60]:
   a,nca,nco=auc(t,d,s,h);horizon.append([name,tag,h,a,nca,nco])
  if mode=='cohort_standardized':
   adj=q[['time','event','age','stage',score]].dropna().rename(columns={score:'risk'});adj['risk']/=f['training_risk_sd']
   if len(adj)>=30 and adj.event.sum()>=10 and adj.stage.nunique()>1:
    try:
     af=CoxPHFitter().fit(adj,'time','event')
     for g,row in af.summary.iterrows():adjust.append([name,tag,len(adj),int(adj.event.sum()),g,row['exp(coef)'],row['exp(coef) lower 95%'],row['exp(coef) upper 95%'],row.p])
    except Exception as er:print('adjust model failed',name,str(er),flush=True)
   if high.any() and (~high).any():
    fig,ax=plt.subplots(figsize=(7.3,5.6));models=[]
    for mask,lab,color in [(~high,'Low risk','#246b9b'),(high,'High risk','#b74742')]:
     km=KaplanMeierFitter().fit(t[mask],d[mask],label=f'{lab} (n={mask.sum()})');km.plot_survival_function(ax=ax,ci_show=True,show_censors=True,color=color);models.append(km)
    ax.set(xlabel='Overall survival (months)',ylabel='Survival probability',title=f'{name}: {"full" if complete else "partial"} frozen score',ylim=(0,1.05));ax.text(.97,.96,f'Log-rank P = {lr:.3g}\nC-index = {cidx:.3f}',ha='right',va='top',transform=ax.transAxes)
    add_at_risk_counts(*models,ax=ax,rows_to_show=['At risk']);fig.tight_layout();fig.savefig(F/(name+'_KM.png'),dpi=600,bbox_inches='tight');fig.savefig(F/(name+'_KM.pdf'),bbox_inches='tight');plt.close(fig)
  print(name,tag,len(q),int(d.sum()),'HR',z['exp(coef)'],'p',z.p,'C',cidx,'CI',lo,hi,'group',high.sum(),flush=True)
res=pd.DataFrame(out,columns=['cohort','mode','n','events','genes','HR_per_training_SD','HR_lo','HR_hi','p','PH_p','C_index','C_lo','C_hi','cutoff','high_n','low_n','logrank_p']);res.to_csv(T/'external_validation.tsv',sep='\t',index=False)
pd.DataFrame(horizon,columns=['cohort','mode','months','AUC_IPCW','cases','controls']).to_csv(T/'time_dependent_AUC.tsv',sep='\t',index=False)
pd.DataFrame(coverage,columns=['cohort','gene','mapped']).to_csv(T/'gene_coverage.tsv',sep='\t',index=False)
pd.DataFrame(qc,columns=['cohort','tumour_expression_matched','mapped_genes','usable_genes','missing_or_constant','expression_min','expression_max']).to_csv(T/'cohort_QC.tsv',sep='\t',index=False)
pd.DataFrame(adjust,columns=['cohort','mode','n','events','covariate','HR','lo','hi','p']).to_csv(T/'adjusted_cox.tsv',sep='\t',index=False)
z=res[res['mode'].eq('full_cohort_standardized')].copy()
if len(z):
 fig,ax=plt.subplots(figsize=(7,3.6));y=np.arange(len(z));ax.errorbar(z.C_index,y,xerr=[z.C_index-z.C_lo,z.C_hi-z.C_index],fmt='o',color='#246b9b',capsize=4);ax.axvline(.5,color='gray',ls='--');ax.set_yticks(y,z.cohort);ax.set(xlabel='Harrell C-index (95% bootstrap CI)',title='External discrimination: frozen coefficients, cohort-standardized expression',xlim=(.35,.95));fig.tight_layout();fig.savefig(F/'external_C_index.png',dpi=600);fig.savefig(F/'external_C_index.pdf');plt.close(fig)
