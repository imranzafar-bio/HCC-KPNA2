"""Training only. Run before external evaluation. No external input access."""
from pathlib import Path
import json,hashlib,platform,importlib.metadata as im
import numpy as np,pandas as pd
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sksurv.linear_model import CoxnetSurvivalAnalysis
from sksurv.util import Surv
from sksurv.metrics import concordance_index_censored
P=Path(__file__).resolve().parents[1];R=P.parent;T=P/'tables'
ef=next(R.glob('chat_files/*/expression_normalized.tsv'));cf=R/'raw/gdc_clinical.tsv';rf=R/'extension/inputs/archived_TCGA_risk.tsv';mf=R/'correction/tables/meta_corrected_log2FC.tsv'
e=pd.read_csv(ef,sep='\t',index_col=0);e.columns=e.columns.str.replace('.','-',regex=False)
r=pd.read_csv(rf,sep='\t').set_index('patient')
c=pd.read_csv(cf,sep='\t').drop_duplicates('submitter_id').set_index('submitter_id')
c['event']=(c['demographic.vital_status']=='Dead').astype(int);c['time']=np.where(c.event==1,pd.to_numeric(c['demographic.days_to_death'],errors='coerce'),pd.to_numeric(c['diagnoses.0.days_to_last_follow_up'],errors='coerce'))/30.4375
c=c[(c.time>0)&c['demographic.vital_status'].isin(['Alive','Dead'])];c=c.loc[c.index.intersection(e.columns)];c=c.loc[r.index.intersection(c.index)]
assert len(c)==304 and c.event.sum()==130 and np.allclose(c.time,r.loc[c.index,'OS_months']) and np.array_equal(c.event,r.loc[c.index,'event'])
m=pd.read_csv(mf,sep='\t');sel=m[(m.FDR<.05)&(m.d.abs()>=1)&m.conc&m.immune];genes=sorted(set(sel.gene)&set(e.index))
assert len(genes)==165
X=e.loc[genes,c.index].T.values;y=Surv.from_arrays(c.event.astype(bool),c.time)
ratios=[.08,.2,.4,.7]
def screen(a,y,k=50):
 time=y['time'];event=y['event'];U=np.zeros(a.shape[1]);V=U.copy()
 for t in np.unique(time[event]):
  risk=a[time>=t];deaths=a[(time==t)&event];U+=deaths.sum(0)-len(deaths)*risk.mean(0);V+=len(deaths)*risk.var(0)
 z=np.divide(U,np.sqrt(V),out=np.zeros_like(U),where=V>0);return np.argsort(-abs(z))[:min(k,a.shape[1])]
def train(a,ya):
 med=np.nanmedian(a,axis=0);az=np.where(np.isfinite(a),a,med);sc=StandardScaler().fit(az);az=sc.transform(az);ix=screen(az,ya)
 mod=CoxnetSurvivalAnalysis(l1_ratio=1,n_alphas=35,alpha_min_ratio=.04,fit_baseline_model=True,max_iter=100000).fit(az[:,ix],ya)
 als=[mod.alphas_[np.argmin(abs(np.log(mod.alphas_/mod.alphas_[0])-np.log(q)))] for q in ratios]
 return med,sc,ix,mod,als
cv=[]
for k,(a,b) in enumerate(StratifiedKFold(3,shuffle=True,random_state=142).split(X,c.event),1):
 med,sc,ix,mod,als=train(X[a],y[a]);Z=sc.transform(np.where(np.isfinite(X[b]),X[b],med))[:,ix]
 for ratio,al in zip(ratios,als):
  risk=mod.predict(Z,alpha=al);ci=concordance_index_censored(y[b]['event'],y[b]['time'],risk)[0];cv.append([k,ratio,al,ci])
v=pd.DataFrame(cv,columns=['fold','ratio','alpha','C_index']);v.to_csv(T/'training_inner_cv.tsv',sep='\t',index=False)
best=v.groupby('ratio').C_index.mean().reindex(ratios).idxmax()
med,sc,ix,mod,als=train(X,y);alpha=als[ratios.index(best)];i=int(np.argmin(abs(mod.alphas_-alpha)));coef=mod.coef_[:,i];offset=float(mod.offset_[i]);Z=sc.transform(np.where(np.isfinite(X),X,med))[:,ix];risk=mod.predict(Z,alpha=alpha)
assert np.allclose(risk,Z@coef-offset,atol=1e-10)
keep=coef!=0
M=pd.DataFrame({'gene':np.array(genes)[ix][keep],'coefficient':coef[keep],'training_mean':sc.mean_[ix][keep],'training_scale':sc.scale_[ix][keep],'training_median':med[ix][keep]})
M.to_csv(T/'frozen_coefficients.tsv',sep='\t',index=False,float_format='%.17g')
s0=mod.predict_survival_function(np.zeros((1,len(ix))),alpha=alpha)[0]
baseline=pd.DataFrame({'months':s0.x,'survival_at_zero_scaled_features':s0.y});baseline.to_csv(T/'frozen_baseline.tsv',sep='\t',index=False)
pd.DataFrame({'patient':c.index,'time':c.time.values,'event':c.event.values,'risk':risk}).to_csv(T/'training_scores.tsv',sep='\t',index=False)
manifest={'procedure':'same revised fold-specific univariate Cox score screening top 50, L1 Coxnet path, full training-only 3-fold CV seed 142; final refit','candidate_n':len(genes),'training_n':len(c),'events':int(c.event.sum()),'ratio':float(best),'alpha':float(alpha),'offset':offset,'training_median_cutoff':float(np.median(risk)),'training_risk_sd':float(np.std(risk,ddof=0)),'selected_n':int(keep.sum()),'training_apparent_C':float(concordance_index_censored(y['event'],y['time'],risk)[0]),'sha256':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in [ef,cf,rf,mf,T/'frozen_coefficients.tsv',T/'frozen_baseline.tsv']},'versions':{p:im.version(p) for p in ['scikit-survival','scikit-learn','pandas','numpy']}}
(T/'frozen_model.json').write_text(json.dumps(manifest,indent=2))
print(json.dumps(manifest,indent=2));print(M.to_string(index=False));print(v.groupby('ratio').C_index.mean())
