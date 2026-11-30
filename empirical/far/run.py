import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,json,time,math,hashlib,copy
import numpy as np,pandas as pd
from scipy.linalg import lstsq
B=Path(__file__).resolve().parent;R=B.parent;S=R.parent/'2026-11-12'/'major20_user_benchmarks_v2';sys.path.insert(0,str(S));from forecastkit import core as c
D=c.CalendarData.from_csv(S/'calendar_interpolated.csv',information_note='existing frozen retrospective panel');spec=c.ModelSpec('FAR','pca',information_mode='strict_h_step');start=time.time();rows=[];audits=[]
for origin in pd.date_range('1990-01-01','2023-12-01',freq='MS').strftime('%Y-%m-%d'):
 cut=c.month_id(origin)-1;panel=D.frame.loc[D.frame.index<=cut,list(D.features)].dropna().to_numpy();mu=panel.mean(0);sd=panel.std(0);active=sd>np.finfo(float).eps*np.maximum(1,np.abs(mu));z=(panel[:,active]-mu[active])/sd[active];n,N=z.shape;u,sv,vt=np.linalg.svd(z,full_matrices=False);v=np.r_[np.cumsum((sv*sv)[::-1])[::-1],0]/(n*N);ic=np.log(v[:9])+np.arange(9)*(n+N)/(n*N)*np.log(min(n,N));k=int(np.argmin(ic))
 for h in [1,2,3]:
  target=c.date_label(cut+h);x,y,xp,meta=c.make_case(D,target,h,spec);dates=np.array([c.month_id(a)for a in meta['train_feature_dates']]);f=(x[:,active]-mu[active])/sd[active]@vt[:k].T;fp=(xp[active]-mu[active])/sd[active]@vt[:k].T
  for lag in [0,1,2]:
   w=D.frame.TARGET_Y.reindex(dates-lag).to_numpy();keep=np.isfinite(w);a=np.c_[f[keep],w[keep]];yy=y[keep];ap=np.r_[fp,D.frame.at[cut-lag,'TARGET_Y']];coef,_,rank,_=np.linalg.lstsq(a,yy,rcond=None);coef2,_,rank2,_=lstsq(a,yy,lapack_driver='gelsy');assert rank==rank2==k+1;pred=float(ap@coef);gap=abs(pred-float(ap@coef2));assert gap<1e-10
   assert np.max(dates[keep]+h)<=cut and cut-lag<=cut
   rows.append(dict(method='FAR_W_y_lag'+str(lag),lag=lag,intercept=False,rolling_origin=origin,h=h,target=target,prediction=pred,actual=float(D.frame.at[cut+h,'TARGET_Y']),k=k,n_train=len(yy),rank=rank,qr_svd_gap=gap,test_W_date=c.date_label(cut-lag),train_response_cutoff=meta['estimation_cutoff'],status='computed'))
   if origin in ['1990-01-01','2020-05-01','2023-12-01']:
    alt=copy.deepcopy(D);alt.frame.loc[alt.frame.index>cut,:]=98765;xx,y2,pp,_=c.make_case(alt,target,h,spec);assert np.array_equal(x,xx)and np.array_equal(y,y2)and np.array_equal(xp,pp);assert np.array_equal(w,alt.frame.TARGET_Y.reindex(dates-lag).to_numpy(),equal_nan=True);assert alt.frame.at[cut-lag,'TARGET_Y']==ap[-1];assert np.array_equal(panel,alt.frame.loc[alt.frame.index<=cut,list(D.features)].dropna().to_numpy());audits.append([origin,h,lag])
 if len(rows)%360==0:print(len(rows),flush=True)
d=pd.DataFrame(rows);d.to_csv(B/'predictions_3672.csv',index=False);ours=pd.read_csv(R/'Ours_nointercept_selection_intercept_prediction'/'predictions_1224.csv',float_precision='round_trip');ref=ours.set_index(['rolling_origin','h']);assert len(d)==3672 and not d.duplicated(['lag','rolling_origin','h']).any() and np.isfinite(d[['actual','prediction']]).all().all()
metrics=[];summary=[]
for lag in [0,1,2]:
 q=d[d.lag==lag].set_index(['rolling_origin','h']);assert set(q.index)==set(ref.index)and(q.target==ref.loc[q.index].target).all()and(q.actual==ref.loc[q.index].actual).all();cells=[]
 for period,l,u,n in [('1990-1999',1990,2000,120),('2000-2009',2000,2010,120),('2010-2023',2010,2024,168),('Full',1990,2024,408)]:
  for h in [1,2,3]:
   rr=d[(d.lag==lag)&(d.h==h)&d.rolling_origin.str[:4].astype(int).between(l,u-1)];oo=ours[(ours.h==h)&ours.rolling_origin.str[:4].astype(int).between(l,u-1)];assert len(rr)==len(oo)==n
   v=100*math.sqrt(math.fsum(float(a)**2 for a in rr.prediction-rr.actual)/n);ov=100*math.sqrt(math.fsum(float(a)**2 for a in oo.prediction-oo.actual)/n);cell=dict(lag=lag,period=period,h=h,n=n,FAR_RMSFE100=v,Ours_RMSFE100=ov,Ours_strictly_lower=ov<v,exact_tie=ov==v);cells.append(cell);metrics.append(cell)
 summary.append(dict(lag=lag,Ours_strict_lower_count=sum(x['Ours_strictly_lower']for x in cells),exact_ties=sum(x['exact_tie']for x in cells),cells=cells))
pd.DataFrame(metrics).to_csv(B/'metrics_comparison.csv',index=False);(B/'COMPARISON.json').write_text(json.dumps(summary,indent=2));report=dict(status='PASS',rows=len(d),source_sha256=D.source_sha256,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),model='y[t+h]=factor[t] beta+gamma*y[t-lag]+error, no constant, lag separately0/1/2',selected_counts=d.k.value_counts().to_dict(),max_QR_SVD_gap=d.qr_svd_gap.max(),future_mutation_checks=len(audits),full408_dates_truth_matched_Ours=True,Ours_source=str(R/'Ours_nointercept_selection_intercept_prediction'/'predictions_1224.csv'),risk='Frozen retrospective two-sided interpolation retained; algorithm cutoff checks do not remove preprocessing lookahead',seconds=time.time()-start);(B/'VALIDATION.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2));print(pd.DataFrame(metrics).to_string(index=False));print([(x['lag'],x['Ours_strict_lower_count'])for x in summary])
