"""One independent fit. Binary input contains only y and observed design, never truth."""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[name]='1'
import sys,json,time,traceback,hashlib,platform
from pathlib import Path
import numpy as np
import qs_gfl as g

def save(path,value):
 tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(value,indent=2,allow_nan=False));os.replace(tmp,path)

def runtime_info():
 info=dict(python=sys.version,numpy=np.__version__,platform=platform.platform(),numpy_only=os.environ.get('QS_DISABLE_NUMBA')=='1',cpu_seconds=time.process_time())
 try:
  import resource
  info['peak_rss_platform_units']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
 except ImportError:pass
 return info

def main():
 src=Path(sys.argv[1]);n=int(sys.argv[2]);p=int(sys.argv[3]);out=Path(sys.argv[4]);out.mkdir(parents=True,exist_ok=True)
 if (out/'result.json').exists():raise RuntimeError('refusing_existing_result')
 raw=src.read_bytes();matrix=np.frombuffer(raw,dtype='<f8').reshape((n,p+1),order='F').copy()
 prep=g.prepare(matrix[:,0],matrix[:,1:]);grid=prep[-1]*np.exp(np.linspace(0,np.log(.01),20))
 start=time.monotonic();th=None;reports=[];best=None
 try:
  for index,lam in enumerate(grid):
   th,cert=g.solve(prep,float(lam),th,tol=1e-7,maxiter=20000,maxseconds=900)
   np.savez_compressed(out/('lambda_%02d.npz'%index),theta=th,lambda_value=lam)
   br,smooth=g.matlab_peaks(th,min_distance=p+1);post,reason=g.post_ols(prep[0],prep[1],br)
   rec=dict(index=index,lambda_value=float(lam),lambda_ratio=float(lam/prep[-1]),certificate=cert,breaks=br.tolist(),ic=None if post is None else post['ic'],invalid_reason=reason)
   reports.append(rec);save(out/'progress.json',dict(pid=os.getpid(),elapsed=time.monotonic()-start,completed=reports))
   if post is not None and (best is None or post['ic']<best['ic'] or (post['ic']==best['ic'] and lam<best['lambda_value'])):
    best=dict(**post,breaks=br,lambda_value=float(lam),index=index)
  if best is None:raise RuntimeError('no_admissible_postOLS_candidate')
  np.asarray(best['path'],order='F').ravel(order='F').astype('<f8').tofile(out/'path.bin')
  (out/'breaks.txt').write_text('\n'.join(map(str,best['breaks'].tolist())))
  save(out/'result.json',dict(status='ok',runtime=runtime_info(),n=n,p=p,index=best['index'],lambda_value=best['lambda_value'],lambda_max=prep[-1],rss=best['rss'],ic=best['ic'],breaks=best['breaks'].tolist(),elapsed=time.monotonic()-start,input_sha256=hashlib.sha256(raw).hexdigest(),reports=reports))
 except Exception as exc:
  save(out/'result.json',dict(status='failure',runtime=runtime_info(),error=repr(exc),index=index,lambda_value=float(lam),elapsed=time.monotonic()-start,input_sha256=hashlib.sha256(raw).hexdigest(),reports=reports))
  traceback.print_exc();return 1
 return 0
if __name__=='__main__':sys.exit(main())
