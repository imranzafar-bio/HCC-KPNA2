from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
from scipy.optimize import brentq
from scipy.stats import norm,chi2
P=Path(__file__).resolve().parents[1];T=P/'tables'
model=json.loads((T/'frozen_model.json').read_text())
for name in ('frozen_coefficients.tsv','frozen_baseline.tsv'):
 if name=='frozen_baseline.tsv' and not (T/name).exists(): continue
 assert hashlib.sha256((T/name).read_bytes()).hexdigest()==model['sha256'][name]
rows=[]
for D in [T,T/'log2_GSE76427']:
 for row in pd.read_csv(D/'external_validation.tsv',sep='\t').itertuples():
  a=pd.read_csv(D/(row.cohort+'_scores.tsv'),sep='\t')
  assert len(a)==row.n and a.event.sum()==row.events and a.patient.is_unique
  t=a.time.to_numpy();d=a.event.to_numpy().astype(bool)
  s=a['adapted_score' if 'standardized' in row.mode else 'train_scaled_score'].to_numpy()
  x=s/model['training_risk_sd'];x=x/x.std()
  h=s>model['training_median_cutoff'];assert sum(h)==row.high_n
  mask=d[:,None]&((t[:,None]<t[None,:])|((t[:,None]==t[None,:])&~d[None,:]))
  dif=(s[:,None]-s[None,:])[mask];c=((dif>1e-8)+.5*(abs(dif)<=1e-8)).mean()
  terms=[];U=V=0.
  for tt in np.unique(t[d]):
   deaths=(t==tt)&d;at=t>=tt;m=deaths.sum();n=at.sum();p=h[at].mean()
   U+=h[deaths].sum()-m*p
   if n>1:V+=m*p*(1-p)*(n-m)/(n-1)
   for j in range(m):terms.append((x[at],1-deaths[at]*j/m))
  def calc(b):
   score=x[d].sum();info=0.
   for v,w in terms:
    z=w*np.exp(b*v);z/=z.sum();mu=z@v;score-=mu;info+=z@((v-mu)**2)
   return score,info
  b=brentq(lambda v:calc(v)[0],-5,5);se=calc(b)[1]**-.5
  hr=np.exp(b/(s/model['training_risk_sd']).std());p=2*norm.sf(abs(b/se));lr=chi2.sf(U*U/V,1)
  assert abs(c-row.C_index)<1e-10 and abs(hr-row.HR_per_training_SD)<.0001 and abs(p-row.p)<.0001 and abs(lr-row.logrank_p)<1e-8
  for q in pd.read_csv(D/'time_dependent_AUC.tsv',sep='\t').query('cohort==@row.cohort and mode==@row.mode').itertuples():
   controls=s[t>q.months];case=(t<=q.months)&d;ws=[];acc=[]
   for ti,si in zip(t[case],s[case]):
    g=np.prod([1-((t==u)&~d).sum()/(t>=u).sum() for u in np.unique(t[(t<ti)&~d])])
    ws.append(1/g);acc.append(((si>controls)+.5*(si==controls)).mean())
   assert abs(np.average(acc,weights=ws)-q.AUC_IPCW)<1e-10
  rows.append([D.name,row.cohort,row.mode,hr,p,c,lr,'PASS'])
pd.DataFrame(rows,columns=['folder','cohort','mode','HR','Wald_P','C','logrank_P','check']).to_csv(T/'verification.tsv',sep='\t',index=False)
print('Verified',len(rows),'rows and 24 AUC estimates')
