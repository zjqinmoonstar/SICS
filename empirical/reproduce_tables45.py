from pathlib import Path
import json, re, sys, hashlib
import numpy as np, pandas as pd
from scipy.linalg import toeplitz
here=Path(__file__).resolve().parent
res=Path(sys.argv[1]) if len(sys.argv)>1 else here.parents[1]/'simulation results autodl'/'empirical'
fore=res/'forecasts'
key=['rolling_origin','h','target']
old=pd.read_csv(fore/'historical_verified_13464.csv')
ar=pd.read_csv(fore/'AR1_intercept.csv').assign(method='AR(1)')
ag=pd.read_csv(fore/'AGLASSO_gamma1_coarse.csv').assign(method='AGLASSO')
f=pd.concat([old[old.method.ne('AR(1)')],ar,ag],ignore_index=True)[['method']+key+['actual','prediction']]
methods=['Ours','MS','TX','AR(1)','PCR(1)','PCR(2)','PCR(3)','PCR(SW)','FAR','RW(240)','RW(180)','AGLASSO']
assert set(f.method)==set(methods) and len(f)==12*1224 and not f.duplicated(['method']+key).any()
assert f.groupby(['method','h']).size().eq(408).all() and np.isfinite(f[['actual','prediction']]).all().all()
a=f.pivot(index=key,columns='method',values='actual')
assert np.max(np.abs(a.to_numpy()-a[['Ours']].to_numpy()))<1e-13
assert len(a)==1224
actual=a.Ours
pred=f.pivot(index=key,columns='method',values='prediction')[methods]
d=pred.subtract(actual,axis=0).abs()
yrs=d.index.get_level_values('rolling_origin').str[:4].astype(int)
pr=[('1990--1999',1990,1999),('2000--2009',2000,2009),('2010--2023',2010,2023),('Full',1990,2023)]
r4=pd.DataFrame({(q,h):100*d.loc[(yrs>=l)&(yrs<=u)&(d.index.get_level_values('h')==h)].mean() for q,l,u in pr for h in [1,2,3]})
loss={f'{name}_h{h}':(d.xs(h,level='h').Ours-d.xs(h,level='h')[name]).droplevel('target') for name in methods[1:] for h in (1,2,3)}
F=pd.DataFrame(loss).reset_index(); assert len(F)==408 and F.rolling_origin.is_unique
X=F[list(loss)].to_numpy()
n=408; B=50000; seed=20261120
b=1.5*n**(1/3); bw=.25*n**(-2/5)
z=6*np.pi*np.arange(1,n)/(5*b); w=np.r_[1,3*(np.sin(z)/z-np.cos(z))/z**2]
K=toeplitz(np.exp(-.5*(np.arange(n)/(n*bw))**2)); K/=K.sum(1,keepdims=True)
I=np.eye(n)-K; M=I.T@toeplitz(w)@I
def denom(x): return ((M@x)*x).sum(0)/n
rng=np.random.default_rng(seed)
draws=[]
for _ in range(B//500):
 Z=rng.standard_normal((500,n)).T
 draws.extend(np.sqrt(n)*Z.mean(0)/np.sqrt(denom(Z)))
t=np.sqrt(n)*X.mean(0)/np.sqrt(denom(X))
ct=(np.array(draws)[:,None]<=t).sum(0)
p=(ct+1)/(B+1)
r5=pd.DataFrame(dict(comparison=list(loss),T_obs=t,lower_tail_count=ct,p_one_sided=p))
# Independent unrounded tail-count controls: historical matrix for unchanged
# rows, current AR-only comparison, selected gamma=1 coarse AGLASSO only.
control=pd.read_csv(res/'historical_verified/published/table5_p_values.csv')
control=control[~control.comparison.str.startswith('AR(1)_')]
ar_control=pd.read_csv(res/'current_benchmark/AR1_intercept/score_ar1_intercept_20261123/table5_ar1_intercept_with_aglasso_coarse.csv')
ar_control=ar_control[ar_control.comparison.str.startswith('AR(1)_')]
ag_control=pd.read_csv(res/'current_benchmark/AGLASSO_gamma1_coarse/score/table5_with_Adaptive_Group_LASSO.csv')
ag_control=ag_control[ag_control.comparison.str.startswith('Adaptive_Group_LASSO_')].copy()
ag_control['comparison']=ag_control.comparison.str.replace('Adaptive_Group_LASSO','AGLASSO',regex=False)
control=pd.concat([control,ar_control,ag_control]).set_index('comparison').reindex(list(loss))
assert np.array_equal(ct,control.lower_tail_count), (r5,control)

h5={}
for name in methods[1:]:
 for h in (1,2,3):
  h5[(name,h)]=p[list(loss).index(f'{name}_h{h}')]
tex=(res/'live_table_excerpts.tex').read_text(encoding='utf-8')
s4,s5=tex.split('%% TABLE5')
rows=[l for l in s4.splitlines() if '&' in l and len(re.findall(r'\d+\.\d{3}',l))==12]
assert len(rows)==12
for name,row in zip(methods,rows):
 assert [f'{v:.3f}' for v in r4.loc[name]]==re.findall(r'\d+\.\d{3}',row),(name,row,r4.loc[name])
t5=[l for l in s5.splitlines() if '&' in l and re.search(r'h=[123]',l)]
assert len(t5)==3
for h,row in enumerate(t5,1):
 vals=re.findall(r'(<0\.001|\d+\.\d{3})',row)
 exp=['<0.001' if h5[(name,h)]<.001 else f'{h5[(name,h)]:.3f}' for name in methods[1:]]
 assert exp==vals,(h,exp,vals)
assert (r4.idxmin()=='Ours').sum()==11 and (p<.05).sum()==28
out=res/'recomputed'; out.mkdir(exist_ok=True)
f.to_csv(out/'current_predictions_14688.csv',index=False)
r4.to_csv(out/'table4_rmae_x100.csv')
F.to_csv(out/'table5_paired_losses_408x33.csv',index=False)
r5.to_csv(out/'table5_hlz.csv',index=False)
result=dict(origins=408,methods=12,forecast_rows=len(f),table4_exact_rounded=144,table5_exact_printed=33,table5_exact_tail_count=33,
        ours_rmae_minimum=11,nominal_p_under_0_05=28,other_minimum=r4.idxmin().to_dict())
result['other_minimum']={str(k):v for k,v in result['other_minimum'].items()}
(out/'validation.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,indent=2))


