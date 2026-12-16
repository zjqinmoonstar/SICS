from pathlib import Path
import csv, hashlib, json, math, statistics, collections, datetime

BASE=Path(r'C:\Users\86180\Documents\Codex\2026-11-03\task-2\Major15_TABLE1_JOINT_handoff_20261103')
OUT=Path(__file__).resolve().parent
def load(p): return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def arr(x): return [] if x is None else x if isinstance(x,list) else [x]
def mean(x): return statistics.mean(x)
def se(x): return statistics.stdev(x)/math.sqrt(len(x)) if len(x)>1 else None
manifest={}
for host in ['066','cqa']:
    manifest.update(load(BASE/f'collected_{host}'/'RESULT_MANIFEST.json'))
jobs=load(BASE/'JOBS.json')
assert len(jobs)==5400 and {x['id'] for x in jobs}==set(range(1,5401))
allrows=[]; mismatches=[]; maxdiff=0.0
for job in jobs:
    i=job['id']; p=BASE/'combined'/'results'/f'job_{i:05d}.json'
    assert sha(p)==manifest[f'results/{p.name}'],('HASH',i)
    q=load(p); jq=q['job'][0] if isinstance(q['job'],list) else q['job']
    assert jq==job and q['ok'] and q['independent_IC1_verified'],i
    T=job['T']; tb=arr(q['truth_breaks']); eb=arr(q['breaks'])
    # This check uses only the frozen per-job records, not the retired candidate table.
    correct_break_count = int(len(eb) == len(tb))
    assert correct_break_count == int(q['PCE']), (i, 'PCE')
    truth=q['truth_beta']; pwidth=len(truth[0]); truth_pts=[1]+tb+[T+1]; est_pts=[1]+eb+[T+1]
    assert len(truth)==len(tb)+1 and len(q['regimes'])==len(eb)+1,i
    ts=[{j+1 for j,b in enumerate(v) if b!=0} for v in truth]
    true_union=set().union(*ts); assert true_union==set(arr(q['truth_support'])),i
    est_union=set(); fp=fdp=esr=path_mse=0.0
    for k,reg in enumerate(q['regimes']):
        selected=arr(reg['selected']); beta=arr(reg['fit']['beta']); selected_set=set(selected)
        assert len(selected)==len(beta) and len(selected_set)==len(selected),i
        assert selected_set<=set(arr(q['screen'])),i
        est_union|=selected_set
        coefficients=dict(zip(selected,beta))
        for j,true_beta in enumerate(truth):
            length=max(0,min(est_pts[k+1],truth_pts[j+1])-max(est_pts[k],truth_pts[j]))
            if not length:continue
            false=len(selected_set-ts[j]); fp+=length*false/T
            fdp+=length*false/max(1,len(selected_set))/T
            esr+=length*(selected_set==ts[j])/T
            path_mse+=length/T*sum((coefficients.get(v+1,0)-b)**2 for v,b in enumerate(true_beta))
    diff=abs(path_mse-q['path_mse']);maxdiff=max(maxdiff,diff)
    assert diff<1e-9+1e-9*abs(q['path_mse']),(i,diff)
    row={**job,'p':pwidth,'returned':1,'failed':0,'SSP':int(true_union<=est_union),'MSS':len(est_union),'FP':fp,'FDP':fdp,'ESR':esr,'path_mse':path_mse,'PCE':correct_break_count,'HD_infinite':int(q['HD_infinite']),'HD100':None if q['HD_infinite'] else 100*q['HD']/T,'CR':q['CR'],'input_sha':q['input_sha'],'source_json_sha256':sha(p)}
    assert row['SSP']<=int(true_union<=set(arr(q['screen']))),i
    allrows.append(row)
groups=collections.defaultdict(list)
for row in allrows:groups[row['cell']].append(row)
summary=[]
for cell,rs in sorted(groups.items()):
    assert len(rs)==200 and len({x['rep'] for x in rs})==200,cell
    row={k:rs[0][k] for k in ['cell','T','jp','p','dgp']}
    row.update(attempts=200,returned=200,failed=0,HD_infinite=sum(x['HD_infinite'] for x in rs))
    for metric in ['SSP','MSS','FP','FDP','ESR','CR','PCE']:
        vals=[x[metric] for x in rs]; scale=100 if metric in ['SSP','FDP','ESR','CR','PCE'] else 1
        row[metric]=mean(vals)*scale; row[metric+'_MCSE']=se(vals)*scale
    mses=[x['path_mse'] for x in rs];row['URMSE']=math.sqrt(mean(mses));row['URMSE_MCSE_delta']=se(mses)/(2*row['URMSE'])
    hs=[x['HD100'] for x in rs if x['HD100'] is not None];row['finite_HD_n']=len(hs);row['HD100_finite_mean']=mean(hs) if hs else None
    summary.append(row)
def save(name,value): (OUT/name).write_text(json.dumps(value,ensure_ascii=False,indent=2),encoding='utf-8')
def csvsave(name,rows):
    with (OUT/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
save('PER_INPUT.json',allrows);save('SUMMARY.json',summary);csvsave('PER_INPUT.csv',allrows);csvsave('SUMMARY.csv',summary)
receipt={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'source':str(BASE),'method_joint_sha256':sha(BASE/'package'/'joint_core.R'),'original_attempts':5400,'returned':5400,'failed':0,'unique_ids':5400,'source_job_hashes_verified':5400,'independent_final_support_metrics':5400,'independent_full_path_MSE_max_abs_difference':maxdiff,'cells':27,'reps_per_cell':200,'infinite_HD':sum(x['HD_infinite'] for x in allrows),'PCE_replications_matching_archived_records':5400,'supplements_excluded':True,'new_fits':0,'audit_scope':'Read-only identity/hash validation and independent metrics reconstructed from saved JSON coefficients, dates and truth; not new CV or fit replay. Previous full joint-CV audits remain separate evidence.','denominator':'All original returned fits, including all ten infinite-HD fits and incorrect break counts. No replacements or supplements.','limitations':['Paired developmental inputs reused; not independent confirmation.','URMSE unconditional on correct break count but conditional on returning a fitted path.','Runtime/memory not estimated from production elapsed; separate controlled benchmark required.']}
save('ACCEPTANCE.json',receipt)
lines=[r'\begin{tabular}{|r|r|r|c|r|r|r|r|r|r|r|}\hline',r'$T$ & $j_p$ & $p$ & DGP & $R_f/R$ & SSP (\%) & MSS & FP & FDP (\%) & ESR (\%) & URMSE \\ \hline']
for s in summary:
    cells=[str(s['T']),str(s['jp']),str(s['p']),str(s['dgp']),'200/200']
    for metric in ['SSP','MSS','FP','FDP','ESR','URMSE']:
        key=metric+'_MCSE' if metric!='URMSE' else 'URMSE_MCSE_delta'
        cells.append(f"{s[metric]:.1f} ({s[key]:.3f})")
    lines.append(' & '.join(cells)+r' \\ \hline')
lines.append(r'\end{tabular}')
(OUT/'TABLE_CANDIDATE.tex').write_text('\n'.join(lines)+'\n',encoding='utf-8')
print(json.dumps(receipt,indent=2));print('RANGES',json.dumps({k:[min(s[k] for s in summary),max(s[k] for s in summary)] for k in ['SSP','MSS','FP','FDP','ESR','URMSE']},indent=2))
