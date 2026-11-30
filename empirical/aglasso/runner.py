import numpy as np
import csv
import argparse
from pathlib import Path

def fit(D,y,x,groups):
    yscale=np.linalg.norm(y); assert yscale>0
    yy=y/yscale
    # Accurate default Moore-Penrose OLS on the original coefficient scale.
    # Group scale and spectral rotations below are solver preconditioners only.
    ls0,_,rank,_=np.linalg.lstsq(D,yy,rcond=None)
    R=yy-D@ls0; s2=(R@R)/(len(yy)-rank); assert s2>0
    p=D.shape[1]; group_sizes=np.array([len(ix) for ix in groups])
    sc=np.ones(p); sp=[]
    for ix in groups:
        ss=np.linalg.svd(D[:,ix],compute_uv=False)
        assert ss[0]>0
        sc[ix]=ss[0]
    Z=D/sc
    w=np.array([1/(np.linalg.norm(ls0[ix])*sc[ix[0]]) for ix in groups])
    assert np.isfinite(w).all()
    wscale=np.median(w); w/=wscale
    G=Z.T@Z; c=Z.T@yy
    blockG=[G[np.ix_(ix,ix)] for ix in groups]
    sp=[np.linalg.eigh(m) for m in blockG]
    sp=[(np.maximum(e,0.),q) for e,q in sp]
    lsn=np.array([np.linalg.norm(ls0[ix]*sc[ix]) for ix in groups])
    lmax=max(np.linalg.norm(c[ix])/wj for ix,wj in zip(groups,w))
    eye=np.eye(p)
    def ng(a): return np.array([np.linalg.norm(a[ix]) for ix in groups])
    def prox_exact(eg,q,z,t):
        nz=np.linalg.norm(z)
        if nz<=t: return np.zeros_like(z)
        a=q.T@z
        # strictly monotone dual-norm equation, root in (0, hi].
        hi=max(eg[-1]*t/(nz-t),1e-18)
        lo=0.
        for _ in range(52):
            m=(lo+hi)/2
            b=a/(eg+m)
            if m*np.linalg.norm(b)>t: hi=m
            else: lo=m
        return q@(a/(eg+(lo+hi)/2))
    def path_one(lam,b):
        sw=lam*w
        for it in range(9000):
            g=c-G@b
            for ix,Q,(e,q),pen in zip(groups,blockG,sp,sw):
                z=Q@b[ix]+g[ix]
                bnew=prox_exact(e,q,z,pen)
                g-=G[:,ix]@(bnew-b[ix])
                b[ix]=bnew
            bn=ng(b); bn0=bn>0
            grad=g.copy()
            for ix,pen,r in zip(groups,sw,bn):
                if r: grad[ix]-=b[ix]*(pen/r)
            gn=ng(grad)
            res=float(np.max(np.where(bn0,gn,np.maximum(0,gn-sw))))
            if res<3e-10: return b,res
            if it%2==0 and bn0.any():
                H=G.copy(); active=np.zeros(p,dtype=bool)
                for ix,pen,r in zip(groups,sw,bn):
                    if r:
                        u=b[ix]/r; iix=np.ix_(ix,ix)
                        H[iix]+=pen/r*(eye[iix]-np.outer(u,u)); active[ix]=True
                HH=H[np.ix_(active,active)]
                try: direction=np.linalg.solve(HH,grad[active])
                except np.linalg.LinAlgError: continue
                d=np.zeros(p); d[active]=direction
                gd=grad@d
                if gd<=0: continue
                grad0=-g@d; curvature=.5*d@(G@d); merit=-1e-4*gd
                for mult in 0.5**np.arange(24):
                    bb=b+mult*d
                    inc=mult*grad0+mult**2*curvature+sw@(ng(bb)-bn)
                    if inc<=mult*merit:
                        b=bb; break
        raise RuntimeError(('agLASSO KKT',lam,res))
    # Deterministic grid; paper supplies criteria but no numeric grid.
    fractions=np.r_[np.geomspace(1.,1e-5,81),0.]
    b=np.zeros(p); results=[]
    for ind,f in enumerate(fractions):
        lam=lmax*f
        if ind==0: b=np.zeros(p); kkt=0.
        elif f==0: b=ls0*sc; kkt=np.linalg.norm(c-G@b,np.inf)
        else: b,kkt=path_one(lam,b.copy())
        rr=yy-Z@b; rss=rr@rr
        bn=ng(b)
        df=float(np.sum((bn>0)+(group_sizes-1)*bn/lsn))
        n=len(yy); lc=np.log(rss*yscale**2/n)
        criteria=[lc+np.log(n)*df/n,rss/s2-n+2*df,rss*yscale**2/(1-df/n)**2,lc+2*df/n]
        results.append((criteria,b.copy(),df,lam,kkt))
    criteria=np.array([x[0] for x in results])
    winners=np.argmin(criteria,axis=0)
    j=int(winners[0]); scl=(yscale**2)/(len(yy)*wscale)
    _,v,d,lam,kkt=results[j]; bh=v/sc*yscale
    pred=x@bh
    assert abs(pred-(x/sc)@v*yscale)<1e-11
    # SVD check of selected-fit prediction uniqueness under rank deficiency.
    fproj=0.
    if fractions[j]==0 and rank<p:
        _,_,vh=np.linalg.svd(D,full_matrices=False)
        fproj=float(np.linalg.norm(vh[rank:]@x))
    elif fractions[j]!=0 and j:
        residual=yy-Z@v; F=[]; ftest=[]
        for ix,wj in zip(groups,w):
            dual=Z[:,ix].T@residual; r=np.linalg.norm(dual)
            if r and abs(r-lam*wj)<1e-9:
                u=dual/r; F.append(Z[:,ix]@u); ftest.append((x[ix]/sc[ix])@u)
        if F:
            F=np.stack(F,axis=1); _,fv,fh=np.linalg.svd(F,full_matrices=False)
            rankF=int(np.sum(fv>fv[0]*max(F.shape)*np.finfo(float).eps))
            if rankF<len(ftest): fproj=float(np.linalg.norm(fh[rankF:]@ftest))
    curve=[dict(lambda_fraction=float(f),lambda_raw=float(results[i][3]*scl),
                BIC=float(criteria[i,0]),Cp=float(criteria[i,1]),GCV=float(criteria[i,2]),
                AIC=float(criteria[i,3]),df=float(results[i][2]),kkt_solver=float(results[i][4]))
           for i,f in enumerate(fractions)]
    return bh,pred,dict(lambda_raw=float(lam*scl),lambda_grid_index=j+1,
            lambda_fraction=float(fractions[j]),BIC=float(criteria[j,0]),df=d,rank=int(rank),
            effective_p=p,sigma2=s2*yscale**2,max_path_kkt=float(max(z[4] for z in results)*yscale),
            nonzero_groups=int(np.sum(ng(v)>0)),forecast_null_projection=fproj,
            **{f'{name}_prediction':float((x/sc)@results[i][1]*yscale) for name,i in zip(('Cp','GCV','AIC'),winners[1:])},
            **{f'{name}_grid_index':int(i+1) for name,i in zip(('Cp','GCV','AIC'),winners[1:])}),curve

def main():
    a=argparse.ArgumentParser()
    a.add_argument('--panel',required=True); a.add_argument('--groups',required=True)
    a.add_argument('--start',type=int,required=True); a.add_argument('--end',type=int,required=True)
    a.add_argument('--out',type=Path,required=True); a=a.parse_args()
    with open(a.panel,encoding='utf-8-sig',newline='') as f:
        rd=csv.DictReader(f)
        obs=[nm for nm in rd.fieldnames if nm not in {'raw_month','month_id','TARGET_Y','CPIAUCSL'}]
        rr=list(rd)
    with open(a.groups,encoding='utf-8-sig',newline='') as f:
        m=list(csv.reader(f))[1:]
    g={a:b for a,b in m}; assert len(g)==len(m)
    assert len(obs)==120 and set(obs)==set(g)
    assert set(g.values())==set('12345678')
    assert np.all(np.diff([int(r['month_id']) for r in rr])==1)
    def num(x): return float(x) if x not in ('','NA','NaN') else np.nan
    Y=np.array([num(r['TARGET_Y']) for r in rr])
    X=np.array([[num(r[nm]) for nm in obs] for r in rr])
    dates=np.array([r['raw_month'] for r in rr])
    assert np.allclose(Y,[num(r['CPIAUCSL']) for r in rr],equal_nan=True,atol=0,rtol=0)
    groups=[np.array([i for i,nm in enumerate(obs) if int(g[nm])==j]) for j in range(1,9)]
    ix0=np.flatnonzero((dates>='1990-01-01')&(dates<='2023-12-01'))
    assert len(ix0)==408 and 1<=a.start<=a.end<=408
    rows=[]; bb=[]; paths=[]
    for origin in ix0[a.start-1:a.end]:
        for h in (1,2,3):
            target=origin+h-1
            candidates=np.arange(0,target-2*h+1); train=candidates[np.isfinite(X[candidates]).all(axis=1)&np.isfinite(Y[candidates+h])]
            assert len(train)>0 and train[-1]+h==origin-1 and np.all(train+h<origin)
            xx=X[origin-1,:]
            assert np.isfinite(X[train]).all() and np.isfinite(Y[train+h]).all() and np.isfinite(xx).all()
            b,v,metadata,curve=fit(X[train],Y[train+h],xx,groups)
            key=dict(rolling_origin=dates[origin],h=h,target=dates[target])
            rows.append(dict(method='Adaptive Group LASSO',**key,actual=Y[target],prediction=v,window_type='expanding',incomplete_pairs_excluded=len(candidates)-len(train),
                             n_train=len(train),train_first_feature=dates[train[0]],train_last_feature=dates[train[-1]],
                             train_last_response=dates[origin-1],test_feature=dates[origin-1],intercept=0,
                             **metadata))
            paths.extend(dict(**key,**c) for c in curve)
            bb.append(dict(**key,**dict(zip(obs,b))))
        if len(rows)%12==0: print(len(rows),'forecasts completed',flush=True)
    a.out.mkdir(parents=True,exist_ok=True)
    for name,data in [('predictions',rows),('coefficients',bb),('path',paths)]:
        target=a.out/f'{name}_{a.start}.csv'
        tmp=target.with_suffix('.tmp')
        with tmp.open('w',newline='') as f:
            wr=csv.DictWriter(f,fieldnames=list(data[0]))
            wr.writeheader()
            wr.writerows(data)
        tmp.replace(target)
    print('finished rows',len(rows),flush=True)

def y_norm(y):
    return np.linalg.norm(y)

if __name__=='__main__': main()

