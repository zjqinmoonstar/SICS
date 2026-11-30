from pathlib import Path
import json,math,statistics,csv,sys
B=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
old=json.loads((B/'OLD_RESULTS.json').read_text());jobs=json.loads((B/'JOBS.json').read_text());out=B/'report';out.mkdir(exist_ok=True)
def arr(x):return [] if x is None else x if isinstance(x,list) else [x]
def job(r):return r['job'][0] if isinstance(r['job'],list) else r['job']
def eq(x,y):assert math.isclose(x,y,rel_tol=2e-9,abs_tol=2e-9),(x,y)
def mean(v):return statistics.mean(v) if v else None
def se(v):return statistics.stdev(v)/math.sqrt(len(v)) if len(v)>1 else None
def safe(v):
 if isinstance(v,float) and not math.isfinite(v):return 'Inf' if v>0 else '-Inf' if v<0 else None
 if isinstance(v,dict):return {k:safe(x) for k,x in v.items()}
 if isinstance(v,list):return [safe(x) for x in v]
 return v
def metrics(r):
 j=job(r);i=j['id'];assert j==nextjobs[i]
 if not r['ok']:return dict(id=i,cell=j['cell'],ok=False,PCE=0,error=r.get('error',''))
 bp=arr(r['breaks']);tb=arr(r['truth_breaks']);K=len(tb)+1;n=j['T'];true=r['truth_beta'];regs=r['regimes'];p=len(true[0]);pt=[1]+bp+[n+1];tp=[1]+tb+[n+1]
 correct=len(bp)==len(tb);assert correct==r['PCE'];support=arr(r.get('truth_support')) or [k+1 for k in range(p) if any(v[k]!=0 for v in true)];recall=len(set(arr(r['screen']))&set(support))/len(support)
 if 'CR' in r:eq(recall,r['CR'])
 hd=max([min(abs(x-y) for y in tb) for x in bp]+[min(abs(y-x) for x in bp) for y in tb]) if bp else math.inf
 assert r['HD_infinite']==math.isinf(hd)
 if math.isfinite(hd):eq(hd,r['HD'])
 selected_error=0.;path_error=0.
 for k,g in enumerate(regs):
  beta=[0.]*p
  for col,b in zip(arr(g['selected']),arr(g['fit']['beta'])):beta[col-1]=b
  if correct:selected_error+=sum((beta[col-1]-true[k][col-1])**2 for col in arr(g['selected']))
  for z in range(K):
   length=max(0,min(pt[k+1],tp[z+1])-max(pt[k],tp[z]));path_error+=length*sum((x-y)**2 for x,y in zip(beta,true[z]))/n
 rm=math.sqrt(selected_error/K) if correct else None
 if correct:eq(rm,r['RMSE'])
 if 'path_mse' in r:eq(path_error,r['path_mse'])
 return dict(id=i,cell=j['cell'],ok=True,empty_estimate=not bool(bp),PCE=int(correct),CR=100*recall,HD100=100*hd/n,RMSE=rm,MSE=path_error,full_path_RMSE=math.sqrt(path_error),under=int(len(bp)<len(tb)),over=int(len(bp)>len(tb)))
nextjobs={j['id']:j for j in jobs};rows=[];base=[];cv_audits=0
for j in jobs:
 i=j['id'];r=json.loads((B/f'results/job_{i:05d}.json').read_text());o=old[str(i)];assert r.get('input_sha')==o['input_sha'];rows.append(metrics(r));base.append(metrics(o))
 if not r['ok']:continue
 cv=json.loads((B/f'results/cv_{i:05d}.json').read_text());h=cv['joint'];L=h['loss'];g=h['grid'];Q=h['fold_q'];good=[k for k,v in enumerate(L) if all(x is not None and math.isfinite(x) for x in v)]
 scores=[mean(v) if k in good else math.inf for k,v in enumerate(L)];best=min(good,key=lambda k:(scores[k],g[k]['ah'],g[k]['Ch'],g[k]['a1']));tol=statistics.stdev(L[best])/math.sqrt(10);eq(tol,h['tolerance']);eligible=[k for k in good if scores[k]<=scores[best]+tol];selected=min(eligible,key=lambda k:(mean(Q[k]),scores[k],g[k]['ah'],g[k]['Ch'],g[k]['a1']));assert selected+1==h['selected'];assert best+1==h['min_loss_index']
 for a in cv['a2']:
  ll=a['loss'];gg=[k for k,v in enumerate(ll) if all(x is not None and math.isfinite(x) for x in v)];ss=min(gg,key=lambda k:(math.sqrt(mean([x*x for x in ll[k]])),mean(ll[k]),k));assert ss+1==a['selected']
 cv_audits+=1
table=[];pairs=[]
for cell in range(1,28):
 rr=[r for r in rows if r['cell']==cell];bb=[r for r in base if r['cell']==cell];assert len(rr)==len(bb)==200;ok=[r for r in rr if r['ok']];j=nextjobs[rr[0]['id']]
 cr=[r['CR'] for r in ok];pc=[100*r['PCE'] for r in rr];hd=[r['HD100'] for r in ok];finite=[v for v in hd if math.isfinite(v)];rm=[r['RMSE'] for r in ok if r['PCE']];m=[r['MSE'] for r in ok];ur=math.sqrt(mean(m)) if m else None
 row=dict(cell=cell,T=j['T'],jp=j['jp'],dgp=j['dgp'],attempts=200,returned=len(ok),failures=200-len(ok),CR=mean(cr),CR_MCSE=se(cr),PCE=mean(pc),PCE_MCSE=se(pc),HD100='Inf' if len(finite)<len(hd) else mean(hd),HD100_MCSE=None if len(finite)<len(hd) else se(hd),HD_finite_mean=mean(finite),HD_finite_n=len(finite),HD_inf=len(hd)-len(finite),RMSE=mean(rm),RMSE_MCSE=se(rm),Rc=len(rm),URMSE=ur,URMSE_MCSE=se(m)/(2*ur) if ur and se(m)!=None else None,under=sum(r['under'] for r in ok),over=sum(r['over'] for r in ok));row.update(empty_estimates=sum(r['empty_estimate'] for r in ok),nonempty_returned=sum(not r['empty_estimate'] for r in ok),numerical_failures=200-len(ok),PCE_denominator=200,HD_denominator=len(ok),URMSE_denominator=len(ok),RMSE_denominator=len(rm),full_path_mean_RMSE=mean([r['full_path_RMSE'] for r in ok]),full_path_mean_RMSE_MCSE=se([r['full_path_RMSE'] for r in ok]),original_fixed_sample=True);table.append(row)
 common=[(a,b) for a,b in zip(rr,bb) if a['ok'] and b['ok']];dpc=[100*(a['PCE']-b['PCE']) for a,b in zip(rr,bb)];dhd=[a['HD100']-b['HD100'] for a,b in common if math.isfinite(a['HD100']) and math.isfinite(b['HD100'])];drm=[a['RMSE']-b['RMSE'] for a,b in common if a['PCE'] and b['PCE']];dm=[a['MSE']-b['MSE'] for a,b in common]
 pairs.append(dict(cell=cell,paired_attempts=200,paired_returned=len(common),PCE_delta_pp=mean(dpc),PCE_paired_MCSE=se(dpc),HD_finite_pair_n=len(dhd),HD_finite_delta=mean(dhd),HD_finite_paired_MCSE=se(dhd),common_correct=len(drm),RMSE_common_correct_delta=mean(drm),RMSE_paired_MCSE=se(drm),MSE_delta=mean(dm),MSE_paired_MCSE=se(dm)))
 bok=[b for b in bb if b['ok']];brm=[b['RMSE'] for b in bok if b['PCE']];bhd=[b['HD100'] for b in bok];bfinite=[x for x in bhd if math.isfinite(x)]
 new_common=math.sqrt(mean([a['MSE'] for a,b in common])) if common else None;old_common=math.sqrt(mean([b['MSE'] for a,b in common])) if common else None
 influence=[a['MSE']/(2*new_common)-b['MSE']/(2*old_common) for a,b in common] if new_common and old_common else []
 pairs[-1].update(old_returned=len(bok),old_failures=200-len(bok),old_CR=mean([b['CR'] for b in bok]),old_PCE=mean([100*b['PCE'] for b in bb]),old_HD100='Inf' if len(bfinite)<len(bhd) else mean(bhd),old_HD_inf=len(bhd)-len(bfinite),old_HD_finite_n=len(bfinite),old_RMSE=mean(brm),old_Rc=len(brm),old_URMSE=math.sqrt(mean([b['MSE'] for b in bok])) if bok else None,new_URMSE=ur,common_returned_new_URMSE=new_common,common_returned_old_URMSE=old_common,URMSE_common_returned_delta=new_common-old_common if common else None,URMSE_paired_MCSE_delta=se(influence))
for name,data in [('TABLE',table),('PAIRED',pairs),('PER_INPUT',rows)]:
 (out/(name+'.json')).write_text(json.dumps(safe(data),indent=2,allow_nan=False))
 keys=list(dict.fromkeys(k for r in data for k in r))
 with (out/(name+'.csv')).open('w',newline='',encoding='utf-8') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(data)
index={(r['T'],r['jp'],r['dgp']):r for r in table}
lines=[r'% Candidate only; fixed joint1SE; do not overwrite manuscript automatically.',r'\begin{table}[htbp]',r'\centering\small\setlength{\tabcolsep}{3pt}\renewcommand{\arraystretch}{1.6}',r'\begin{tabular}{|c|c|*{9}{c|}}\hline',r'\multicolumn{2}{|c|}{} & \multicolumn{3}{c|}{$T=400$} & \multicolumn{3}{c|}{$T=500$} & \multicolumn{3}{c|}{$T=600$} \\ \cline{3-11}',r'\multicolumn{2}{|c|}{} & DGP1 & DGP2 & DGP3 & DGP1 & DGP2 & DGP3 & DGP1 & DGP2 & DGP3 \\ \hline']
for metric,label in [('CR','CR'),('PCE','PCE'),('HD100','HD'),('RMSE','RMSE')]:
 for jp in [2,3,4]:
  cells=[]
  for T in [400,500,600]:
   for dgp in [1,2,3]:
    row=index[T,jp,dgp];v=row[metric];s=row[metric+'_MCSE'];vs=r'$\infty$' if v=='Inf' else '--' if v is None else f'{v:.1f}';ss='--' if s is None else f'{s:.3f}';cells.append(r'\textcolor{red}{\shortstack{\strut '+vs+r'\\\strut ('+ss+')}}')
  lines.append((r'\multirow{3}{*}{'+label+'}' if jp==2 else '')+f' & $j_p={jp}$ & '+' & '.join(cells)+r' \\ '+(r'\hline' if jp==4 else r'\cline{2-11}'))
lines.extend([r'\end{tabular}',r'\caption{Simulation results using \textcolor{red}{joint1SE CV}\rcommentnote{Major15}. Parentheses contain Monte Carlo standard errors.}',r'\label{tab123}',r'\par\footnotesize\textcolor{red}{Each configuration retains all 200 original attempts, including empty breakpoint estimates; supplemental draws do not replace these observations. PCE uses denominator200; CR and HD use returned fits. Infinite HD is retained. RMSE is the mean replication-level selected-coordinate RMSE conditional on the correct break count. Failures, finite-HD summaries, $R_c$, and full-path URMSE are reported in the accompanying audit table.}',r'\end{table}'])
(out/'TABLE1_CANDIDATE.tex').write_text('\n'.join(lines))
(out/'AUDIT.json').write_text(json.dumps(dict(passed=True,attempts=len(rows),independent_metrics=len(rows),CV_selection_checks=cv_audits,failures=[r for r in rows if not r['ok']],empty_estimate_ids=[r['id'] for r in rows if r['ok'] and r['empty_estimate']],supplements_excluded_from_original_table=True,interpretation='Paired reuse of development inputs, not independent confirmation. Baseline A differs in training-fold d as well as joint h/Ch/a1 CV. Current manuscript r06 table is a distinct historical result.'),indent=2))
print(json.dumps(dict(passed=True,attempts=len(rows),returned=sum(r['ok'] for r in rows),CV_checked=cv_audits)))
