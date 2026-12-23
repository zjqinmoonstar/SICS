import json,sys
import numpy as np
import qs_gfl as g
matrix=np.array(json.load(sys.stdin))
p=matrix.shape[1]-1
prep=g.prepare(matrix[:,0],matrix[:,1:])
grid=prep[-1]*np.exp(np.linspace(0,np.log(.01),20))
th=best=None
for lam in grid:
    th,_=g.solve(prep,float(lam),th,tol=1e-7,maxiter=20000,maxseconds=900)
    br,_=g.matlab_peaks(th,min_distance=p+1)
    post,_=g.post_ols(prep[0],prep[1],br)
    if post is not None and (best is None or post['ic']<=best['ic']):
        best=dict(**post,breaks=br)
if best is None:raise ArithmeticError('Fusion')
print(json.dumps(dict(path=best['path'][:,1:].tolist(),breaks=best['breaks'].tolist()),allow_nan=False))
