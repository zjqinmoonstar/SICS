from pathlib import Path
import pandas as pd, numpy as np, json, math, hashlib
B=Path(__file__).resolve().parent
R=B.parent.parent/'2026-11-18'
S=R/'AllMethods_intercept_comparison'/'TXMS_full'
P=S/'calendar_interpolated.csv'
assert hashlib.sha256(P.read_bytes()).hexdigest()=='9519ccca3eb4174d7c51294971a555a7b8b08771541f5d865d7d6d8763e9ef64'
p=pd.read_csv(P,float_precision='round_trip')
y=p.TARGET_Y.to_numpy(); months=p.month_id.to_numpy()
assert np.all(np.diff(months)==1)
dates={d:i for i,d in enumerate(p.raw_month)}
x=p.drop(columns=['TARGET_Y','month_id','raw_month'])
names={n:i for i,n in enumerate(x.columns)}
X=x.to_numpy()
src=[r for r in json.loads((S/'combined_results.json').read_text()) if r['method'] in ['MS','TX'] and r['intercept'] is False]
assert len(src)==2448 and all(r['status']=='computed' for r in src)
def fit(x,y,xp,intercept):
 if intercept: x=np.column_stack((np.ones(len(y)),x));xp=np.r_[1.,xp]
 if x.shape[1]==0:return 0.,0,0,0.
 sc=np.linalg.norm(x,axis=0);sc[sc==0]=1.;a=x/sc; t=xp/sc
 u,s,v=np.linalg.svd(a,full_matrices=False)
 idx=s>max(a.shape)*np.finfo(float).eps*s[0]
 v=v[idx];res=np.linalg.norm(t-(t@v.T)@v)/max(1.,np.linalg.norm(t))
 return float((t@v.T)@((u[:,idx].T@y)/s[idx])),int(idx.sum()),x.shape[1],float(res)
out=[]
for r in src:
 h=r['h'];t=dates[r['target']];origin=dates[r['rolling_origin']]
 assert t-h==origin-1 and dates[r['test_feature']]==t-h and dates[r['train_response_cutoff']]==t-h
 ix=np.arange(t-2*h+1)
 ix=ix[np.isfinite(X[ix]).all(axis=1)&np.isfinite(y[ix+h])]
 assert len(ix)==r['training_pairs'] and abs(y[t]-r['actual'])<1e-14
 bs=r.get('breaks') or [];bs=bs if isinstance(bs,list) else [bs]
 start=max([1]+bs)-1
 assert 0<=start<len(ix)
 if r['method']=='TX':assert t-h-(ix[start]+h)+1>=40
 a=r.get('support_names') or [];a=a if isinstance(a,list) else [a]
 j=[names[n] for n in a];xi=X[ix[start:],:][:,j];yi=y[ix[start:]+h];xt=X[t-h,j]
 old,_,_,_=fit(xi,yi,xt,False);gap=abs(old-r['prediction'])
 pred,rank,cols,res=fit(xi,yi,xt,True)
 out.append(dict(method=r['method'],rolling_origin=r['rolling_origin'],h=h,target=r['target'],actual=r['actual'],prediction=pred,replay_gap=gap,rank=rank,cols=cols,relative_null=res,original_prediction=r['prediction'],support=';'.join(a),breaks=';'.join(map(str,bs)),fit_n=len(yi),selection_intercept=False,forecast_intercept=True))
d=pd.DataFrame(out);d.to_csv(B/'predictions.csv',index=False)
print(d.groupby('method')[['replay_gap','relative_null']].max()); print(d[d.relative_null>1e-10][['method','rolling_origin','h','relative_null','rank','cols']])
assert d.replay_gap.max()<1e-8 and d.relative_null.max()<=1e-10
assert not d.duplicated(['method','rolling_origin','h']).any() and d.groupby(['method','h']).size().eq(408).all()
m=[]
for method,k in d.groupby('method'):
 vals=[]
 for lo,hi,n in [('1990','2000',120),('2000','2010',120),('2010','2024',168),('1990','2024',408)]:
  for h in [1,2,3]:
   q=k[(k.rolling_origin>=lo)&(k.rolling_origin<hi)&(k.h==h)];assert len(q)==n
   vals.append(100*math.sqrt(math.fsum(float(z)**2 for z in q.prediction-q.actual)/n))
 m.append((method,vals))
(B/'new_rows.json').write_text(json.dumps(dict(m),indent=2));print(dict(m))
