from pathlib import Path
import numpy as np,pandas as pd, warnings
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sksurv.linear_model import CoxnetSurvivalAnalysis,CoxPHSurvivalAnalysis
from sksurv.util import Surv
from sksurv.metrics import concordance_index_censored,cumulative_dynamic_auc,brier_score
from sksurv.nonparametric import CensoringDistributionEstimator
from lifelines import CoxPHFitter,KaplanMeierFitter
from lifelines.statistics import proportional_hazard_test
from scipy.stats import norm
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parents[1];R=P.parent;T=P/'tables';F=P/'figures';warnings.filterwarnings('ignore')
e=pd.read_csv(next(R.glob('chat_files/*/expression_normalized.tsv')),sep='\t',index_col=0);e.columns=e.columns.str.replace('.','-',regex=False)
r=pd.read_csv(R/'extension/inputs/archived_TCGA_risk.tsv',sep='\t').set_index('patient')
c=pd.read_csv(R/'raw/gdc_clinical.tsv',sep='\t').drop_duplicates('submitter_id').set_index('submitter_id')
c['event']=(c['demographic.vital_status']=='Dead').astype(int);c['time']=np.where(c.event==1,pd.to_numeric(c['demographic.days_to_death'],errors='coerce'),pd.to_numeric(c['diagnoses.0.days_to_last_follow_up'],errors='coerce'))/30.4375
c=c[(c.time>0)&c['demographic.vital_status'].isin(['Alive','Dead'])];c=c.loc[c.index.intersection(e.columns)];print('clinical n/events',len(c),sum(c.event),'archived overlap',len(c.index.intersection(r.index)),flush=True)
chk=c.join(r[['OS_months','event']],rsuffix='_archive');print('max OS diff',abs(chk.time-chk.OS_months).max(),'events diff',sum(chk.event!=chk.event_archive),flush=True)
c['age']=pd.to_numeric(c['diagnoses.0.age_at_diagnosis'],errors='coerce')/365.25;c['stage']=c['diagnoses.0.ajcc_pathologic_stage'].str.extract(r'Stage (IV|III|II|I)')[0].map({'I':1,'II':2,'III':3,'IV':4})
c=c.loc[r.index.intersection(c.index)]
y=Surv.from_arrays(c.event.astype(bool),c.time);C=c[['age','stage']].values
m=pd.read_csv(T/'meta_corrected_log2FC.tsv',sep='\t');sel=m[(m.FDR<.05)&(m.d.abs()>=1)&m.conc&m.immune];genes=sorted(set(sel.gene)&set(e.index));print('corrected immune candidates',len(genes),flush=True)
X=e.loc[genes,c.index].T.values
def scale(tr,te):
 med=np.nanmedian(tr,axis=0);a=np.where(np.isfinite(tr),tr,med);b=np.where(np.isfinite(te),te,med);sc=StandardScaler().fit(a);return sc.transform(a),sc.transform(b)
def screen(a,y,k=50):
 time=y['time'];event=y['event'];U=np.zeros(a.shape[1]);V=U.copy()
 for t in np.unique(time[event]):
  risk=a[time>=t];deaths=a[(time==t)&event];U+=deaths.sum(0)-len(deaths)*risk.mean(0);V+=len(deaths)*risk.var(0)
 z=np.divide(U,np.sqrt(V),out=np.zeros_like(U),where=V>0);return np.argsort(-abs(z))[:min(k,a.shape[1])]
ratios=[.08,.2,.4,.7]
def path(a,b,ya,k=50):
 a,b=scale(a,b);ix=screen(a,ya,k);mod=CoxnetSurvivalAnalysis(l1_ratio=1,n_alphas=35,alpha_min_ratio=.04,fit_baseline_model=True,max_iter=100000).fit(a[:,ix],ya)
 alphas=[mod.alphas_[np.argmin(abs(np.log(mod.alphas_/mod.alphas_[0])-np.log(q)))] for q in ratios];return mod,b[:,ix],ix,alphas
def ci(y,s):return concordance_index_censored(y['event'],y['time'],s)[0]
def clin(tr,te):
 a=C[tr];b=C[te];x,y0=scale(a,b);return np.column_stack([x,np.isnan(a)]),np.column_stack([y0,np.isnan(b)])
folds=list(StratifiedKFold(5,shuffle=True,random_state=42).split(X,c.event));out=[];metrics=[];coefs=[];timepoints=[12,36,60]
for j,(tr,te) in enumerate(folds,1):
 inner=list(StratifiedKFold(3,shuffle=True,random_state=100+j).split(X[tr],c.event.iloc[tr]));cv=[]
 for a,b in inner:
  mod,Z,ix,als=path(X[tr[a]],X[tr[b]],y[tr[a]])
  cv.append([ci(y[tr[b]],mod.predict(Z,alpha=al)) for al in als])
 best=int(np.argmax(np.mean(cv,0)));mod,Z,ix,als=path(X[tr],X[te],y[tr]);alpha=als[best];risk=mod.predict(Z,alpha=alpha);coef=mod.coef_[:,np.argmin(abs(mod.alphas_-alpha))]
 for k,v in zip(ix,coef):
  if v!=0:coefs.append([j,genes[k],v])
 ca,cb=clin(tr,te);cl=CoxPHSurvivalAnalysis(alpha=1).fit(ca,y[tr]);cr=cl.predict(cb)
 # baseline+outcome-trained clinical model and gene signature separate; no held-out outcomes used.
 sf=mod.predict_survival_function(Z,alpha=alpha);cf=cl.predict_survival_function(cb)
 censor=CensoringDistributionEstimator().fit(y[tr]);tt=y[te]['time'];ev=y[te]['event']
 for k,(patient,t,d) in enumerate(zip(c.index[te],tt,ev)):
  row={'patient':patient,'fold':j,'time':t,'event':int(d),'risk':risk[k],'clinical_risk':cr[k]}
  for h in timepoints:
   try:
    row[f'prob{h}']=1-float(sf[k](h));row[f'clinical_prob{h}']=1-float(cf[k](h))
    if t<=h and d:row[f'w{h}']=1/max(.001,float(censor.predict_proba([np.nextafter(t,-np.inf)])[0]));row[f'case{h}']=1
    elif t>h:row[f'w{h}']=1/max(.001,float(censor.predict_proba([h])[0]));row[f'case{h}']=0
    else:row[f'w{h}']=0;row[f'case{h}']=0
   except ValueError:row[f'w{h}']=np.nan;row[f'case{h}']=np.nan
  out.append(row)
 metrics.append([j,len(tr),len(te),int(ev.sum()),ratios[best],alpha,int((coef!=0).sum()),ci(y[te],risk),ci(y[te],cr)])
 print('fold',metrics[-1],flush=True)
D=pd.DataFrame(out);D.to_csv(T/'nested_OOF_predictions.tsv',sep='\t',index=False);M=pd.DataFrame(metrics,columns=['fold','train_n','test_n','events','alpha_ratio','alpha','selected_genes','gene_C','clinical_C']);M.to_csv(T/'nested_fold_metrics.tsv',sep='\t',index=False);pd.DataFrame(coefs,columns=['fold','gene','coef']).to_csv(T/'nested_selected_genes.tsv',sep='\t',index=False)
# OOF metrics with training-fold IPC weights; pooled risk probability at each horizon 
summ=[];dca=[];cal=[]
for h in timepoints:
 q=D.dropna(subset=[f'prob{h}',f'w{h}',f'case{h}']);w=q[f'w{h}'].values;z=q[f'case{h}'].values;case=(z==1)&(w>0);ctrl=(z==0)&(w>0)
 for kind in ['gene','clinical']:
  prob=q[f'prob{h}' if kind=='gene' else f'clinical_prob{h}'].values;auc=np.sum((w[case,None]*w[None,ctrl])*((prob[case,None]>prob[None,ctrl])+.5*(prob[case,None]==prob[None,ctrl])))/(w[case].sum()*w[ctrl].sum());brier=np.sum(w*(z-prob)**2)/len(q)
  summ.append([h,kind,len(q),sum(case),sum(ctrl),auc,brier])
  for b in pd.qcut(prob,4,duplicates='drop').categories:
   mask=(prob>b.left)&(prob<=b.right);km=KaplanMeierFitter().fit(q.time[mask],q.event[mask]);cal.append([h,kind,sum(mask),prob[mask].mean(),1-km.predict(h)])
  for th in np.arange(.05,.51,.05):
   pred=prob>=th;nb=np.sum(w*pred*(z-(1-z)*th/(1-th)))/len(q);dca.append([h,kind,th,nb])
 for th in np.arange(.05,.51,.05):
  dca += [[h,'treat_all',th,np.sum(w*(z-(1-z)*th/(1-th)))/len(q)],[h,'treat_none',th,0]]
pd.DataFrame(summ,columns=['months','model','n','cases','controls','IPCW_AUC','IPCW_Brier']).to_csv(T/'nested_horizon_metrics.tsv',sep='\t',index=False);pd.DataFrame(cal,columns=['months','model','n','mean_predicted','KM_observed']).to_csv(T/'nested_calibration.tsv',sep='\t',index=False);pd.DataFrame(dca,columns=['months','model','threshold','net_benefit']).to_csv(T/'nested_DCA.tsv',sep='\t',index=False)
# archived model PH and missing covariates sensitivity, descriptive not new validation
a=c.join(r[['risk']]);a['KPNA2']=(e.loc['KPNA2',a.index]-e.loc['KPNA2',a.index].mean())/e.loc['KPNA2',a.index].std()
ph=[]
for var in ['risk','KPNA2']:
 for lab,b in [('complete_case',a[['time','event',var,'age','stage']].dropna()),('indicator_median',a[['time','event',var,'age','stage']].copy())]:
  if lab=='indicator_median':
   for col in ['age','stage']:
    b[col+'_missing']=b[col].isna().astype(int);b[col]=b[col].fillna(b[col].median())
   b=b.loc[:,b.nunique()>1]
  mod=CoxPHFitter().fit(b,'time','event');phx=proportional_hazard_test(mod,b,time_transform='rank').summary
  for cov,s in mod.summary.iterrows():ph.append([var,lab,len(b),sum(b.event),cov,s['exp(coef)'],s['exp(coef) lower 95%'],s['exp(coef) upper 95%'],s.p,phx.loc[cov,'p']])
pd.DataFrame(ph,columns=['predictor','strategy','n','events','covariate','HR','lo','hi','p','PH_p']).to_csv(T/'PH_missingness_sensitivity.tsv',sep='\t',index=False)
fig,ax=plt.subplots(1,2,figsize=(10,4));ax[0].plot(M.fold,M.gene_C,'o-',label='Nested expression');ax[0].plot(M.fold,M.clinical_C,'s-',label='Clinical');ax[0].axhline(.5,color='gray',ls='--');ax[0].set(xlabel='Outer fold',ylabel='Harrell C-index',ylim=(.4,.9));ax[0].legend(frameon=False)
dd=pd.DataFrame(dca,columns=['months','model','threshold','net_benefit'])
for k,b in dd[dd.months==36].groupby('model'):ax[1].plot(b.threshold,b.net_benefit,label=k)
ax[1].set(xlabel='3-year risk threshold',ylabel='IPCW net benefit');ax[1].legend(frameon=False);fig.tight_layout();fig.savefig(F/'nested_validation.png',dpi=600);fig.savefig(F/'nested_validation.pdf')
print(M.to_string(index=False),pd.DataFrame(summ).to_string(index=False),flush=True)
