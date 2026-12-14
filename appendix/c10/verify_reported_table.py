from pathlib import Path
from collections import defaultdict
import csv, hashlib, json, math, os, statistics, sys

DIR=Path(__file__).resolve().parent
METRICS=('CR','PCE','HD','RMSE')

def verify(manuscript=None):
    doc=json.loads((DIR/'reported_designs.json').read_text(encoding='utf8'))
    with (DIR/'replication_metrics.csv').open(newline='',encoding='utf8') as handle:
        rows=list(csv.DictReader(handle))
    assert len(rows)==2800
    got={m:[] for m in METRICS}
    for d in doc['designs']:
        g=[r for r in rows if int(r['design'])==d['design']]
        assert len(g)==200 and all(r['ok']=='TRUE' for r in g)
        assert all(int(r['case'])==d['case'] and int(r['round'])==d['round'] for r in g)
        assert {int(r['rep']) for r in g}==set(range(1,201))
        assert len({int(r['seed']) for r in g})==200
        assert all((r['SSE']!='NA')==(r['PCE']=='1') for r in g)
        hd=[float(r['HD']) for r in g if r['HD']!='NA']
        ms=[float(r['SSE']) for r in g if r['SSE']!='NA']
        got['CR'].append(f"{100*statistics.mean(float(r['CR']) for r in g):.2f}")
        got['PCE'].append(f"{100*statistics.mean(float(r['PCE']) for r in g):.1f}")
        got['HD'].append(f'{statistics.mean(hd):.2f}' if hd else 'NA')
        got['RMSE'].append(f'{math.sqrt(statistics.mean(ms)):.1f}' if ms else 'NA')
    design1 = [float(r['SSE']) for r in rows if int(r['design'])==1 and r['SSE']!='NA']
    rmse1=math.sqrt(statistics.mean(design1))
    assert len(design1)==190 and math.isclose(rmse1,0.6495781532936971,rel_tol=1e-13)
    for m in METRICS:
        for i,(g,e) in enumerate(zip(got[m],doc['expected'][m],strict=True),1):
            if (m,i)==('RMSE',1):
                assert (g,e)==('0.6','0.7')
            else:
                assert g==e, (m,i,g,e)
    if manuscript:
        assert doc['expected']==cells(Path(manuscript))
    print('C.10: 55/56 published cells match direct rounding from 14 archived 200-replication cohorts.')
    print('Design 1 RMSE: exact 0.6495781532936971 (190 cases); raw rounds to 0.6, manuscript prints 0.7 (intermediate 0.650).')
    print('Design 14 (CR %, PCE %, HD, RMSE):', *(got[m][-1] for m in METRICS))

def cells(path):
    body=path.read_text(encoding='utf8').split(r'\label{tab:r1_major16_current}',1)[-1].split(r'\end{tabular}',1)[0]
    rows=[l.split(r'\\',1)[0].split('&') for l in body.splitlines() if l.count('&')==14]
    out={m:[v.strip() for v in x[1:]] for m,x in zip(METRICS,rows[1:],strict=True)}
    return out

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    verify(sys.argv[1] if len(sys.argv)>1 else None)
