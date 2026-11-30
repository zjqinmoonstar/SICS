import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,json,csv,time,hashlib,concurrent.futures
import numpy as np
B=Path(__file__).parent
S=Path(r'C:\Users\86180\Documents\Codex\2026-11-12\major20_user_benchmarks_v2')
sys.path.insert(0,str(S));from forecastkit import core as c
D=c.CalendarData.from_csv(S/'calendar_interpolated.csv',information_note='same frozen retrospective panel')
drop=['COMPAPFFx','TB3SMFFM','TB6SMFFM','T1YFFM','T5YFFM','T10YFFM','AAAFFM','BAAFFM']
names=tuple(v for v in D.features if v not in drop)
specs={'AR2':c.ModelSpec('AR2','ar',ar_lags=(0,1),information_mode='strict_h_step',min_train=40),'PCR':c.ModelSpec('PCR','pca',information_mode='strict_h_step',min_train=40)}
for w in [180,240]:specs['RW'+str(w)]=c.ModelSpec('RW'+str(w),'ols',features=names,window_months=w,min_train=40,information_mode='strict_h_step')
def fits(x,y,xp):
 out=[]
 for intercept in [False,True]:
  a=np.column_stack([np.ones(len(y)),x]) if intercept else x
  ap=np.r_[1.,xp] if intercept else xp
  beta,_,rank,sv=np.linalg.lstsq(a,y,rcond=None)
  assert rank==a.shape[1],(rank,a.shape)
  pred=float(ap@beta)
  out.append((intercept,pred,int(rank),float(sv[0]/sv[-1]) if len(sv) else 1.))
 return out
def job(origin):
 rows=[];cut=c.month_id(origin)-1
 panel=D.frame.loc[D.frame.index<=cut,list(D.features)].dropna().to_numpy()
 mu=panel.mean(0);sd=panel.std(0);active=sd>np.finfo(float).eps*np.maximum(1,np.abs(mu))
 z=(panel[:,active]-mu[active])/sd[active];n,p=z.shape
 _,sv,vt=np.linalg.svd(z,full_matrices=False);ks=np.arange(min(10,p-1,n-2)+1)
 v=np.maximum(np.sum(sv*sv)-np.r_[0.,np.cumsum(sv[:len(ks)-1]**2)],np.finfo(float).tiny)/(n*p)
 ic=np.log(v)+ks*(n+p)/(n*p)*np.log(min(n,p));k=int(np.argmin(ic))
 for h in [1,2,3]:
  target=c.date_label(c.month_id(origin)+h-1);actual=float(D.frame.at[c.month_id(target),'TARGET_Y'])
  designs={}
  for method,spec in specs.items():
   x,y,xp,meta=c.make_case(D,target,h,spec)
   assert meta['estimation_cutoff']==c.date_label(cut)
   if method=='PCR':
    m=x.mean(0);s=x.std(0);aa=s>np.finfo(float).eps*np.maximum(1,np.abs(m));zz=(x[:,aa]-m[aa])/s[aa];pp=(xp[aa]-m[aa])/s[aa]
    _,_,vv=np.linalg.svd(zz,full_matrices=False)
    for kk in [1,2,3]:designs['PCR'+str(kk)]=(zz@vv[:kk].T,y,pp@vv[:kk].T,meta,kk)
    designs['PCRSW']=(((x[:,active]-mu[active])/sd[active])@vt[:k].T,y,((xp[active]-mu[active])/sd[active])@vt[:k].T,meta,k)
   elif method.startswith('RW'):
    s=x.std(0);assert np.all(s>0)
    designs[method]=(x/s,y,xp/s,meta,None)
   else:designs[method]=(x,y,xp,meta,None)
  for method,(x,y,xp,meta,nf) in designs.items():
   for intercept,pred,rank,cond in fits(x,y,xp):
    rows.append(dict(method=method,intercept=intercept,h=h,rolling_origin=origin,target=target,actual=actual,prediction=pred,squared_error=(pred-actual)**2,status='computed',n_train=len(y),rank=rank,condition=cond,k=nf,pair_sha256=meta['pair_sha256']))
 return rows
if __name__=='__main__':
 start=time.time();rows=[]
 manifest=dict(methods=['AR2','PCR1','PCR2','PCR3','PCRSW','RW180','RW240'],n_origins=408,h=[1,2,3],intercepts=[False,True],RW_note='Same drop8 dictionaries and windows; uncentered scale-only X ensures no-intercept means zero raw intercept. With-intercept raw scaled fit is equivalent to existing centered standardized fit.',PCR_note='Same centered training standardized PCA; only final factor regression intercept toggled; no-intercept adds no y mean.',SW_note='Same available-X-panel ICp2 0..10 selection, no response lags; final regression intercept toggled.',source_sha256=D.source_sha256,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 (B/'manifest.json').write_text(json.dumps(manifest,indent=2))
 with concurrent.futures.ProcessPoolExecutor(max_workers=4) as ex:
  futures=[ex.submit(job,f'{y}-{m:02d}-01') for y in range(1990,2024) for m in range(1,13)]
  for i,fu in enumerate(concurrent.futures.as_completed(futures),1):
   rows.extend(fu.result())
   if i%12==0:(B/'progress.json').write_text(json.dumps(dict(done_origins=i,total=408,rows=len(rows),seconds=time.time()-start)))
 rows.sort(key=lambda r:(r['method'],r['intercept'],r['h'],r['rolling_origin']))
 with (B/'predictions_17136.csv').open('w',newline='',encoding='utf8') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 assert len(rows)==17136 and len({(r['method'],r['intercept'],r['h'],r['rolling_origin']) for r in rows})==17136
 metrics=[]
 for method in manifest['methods']:
  for intercept in [False,True]:
   for period,lo,hi in [('1990-1999',1990,1999),('2000-2009',2000,2009),('2010-2023',2010,2023),('Full',1990,2023)]:
    for h in [1,2,3]:
     rr=[r for r in rows if r['method']==method and r['intercept']==intercept and r['h']==h and lo<=int(r['rolling_origin'][:4])<=hi]
     metrics.append(dict(method=method,intercept=intercept,period=period,h=h,n=len(rr),RMSFE100=100*np.sqrt(np.mean([r['squared_error'] for r in rr]))))
 with (B/'metrics.csv').open('w',newline='',encoding='utf8') as f:w=csv.DictWriter(f,fieldnames=metrics[0]);w.writeheader();w.writerows(metrics)
 (B/'COMPLETE.json').write_text(json.dumps(dict(rows=len(rows),metrics=len(metrics),seconds=time.time()-start),indent=2))
 print('COMPLETE',len(rows),time.time()-start,flush=True)
