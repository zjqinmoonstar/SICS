"""Reconstruct the PCE, finite HD and time-weighted FDP of both C.8 arms."""
import argparse
import json
import re
import sys
from pathlib import Path

TRUE = (167, 334)
T = 500
SCALES = (0.6, 0.8, 1.0)

def coverage(breaks, groups, true_groups):
    fdp = 0.0
    for l, u, chosen in zip((1,*breaks), (*breaks,T+1), groups, strict=True):
        chosen = set(chosen)
        for start, end, truth in zip((1,*TRUE), (*TRUE,T+1), true_groups, strict=True):
            fdp += max(0,min(u,end)-max(l,start))*len(chosen-set(truth))/max(1,len(chosen))
    return fdp / T

def hdist(b):
    if not b:
        return None
    dist = lambda a,c:max(min(abs(i-j) for j in c) for i in a)
    return max(dist(b,TRUE),dist(TRUE,b))

def replay(rows):
    assert len(rows)==600 and {r['id'] for r in rows}==set(range(1,601))
    out = {}
    for c in SCALES:
        cohort = [r for r in rows if r['scale']==c]
        assert len(cohort)==200 and {r['rep'] for r in cohort}==set(range(1,201))
        values = []
        for arm in ('original','normalized'):
            x = [r[arm] for r in cohort]
            hd = [hdist(s['breaks']) for s in x]
            hd = [d for d in hd if d is not None]
            fdp = sum(coverage(s['breaks'],s['selected'],r['truth']) for s,r in zip(x,cohort,strict=True))
            values += [f'{100*sum(len(s["breaks"])==2 for s in x)/len(x):.1f}',
                       f'{100*sum(hd)/len(hd)/T:.3f}', f'{100*fdp/len(x):.2f}']
        out[f'{c:.1f}'] = values
    return out

def manuscript_cells(path):
    text = path.read_text(encoding='utf8')
    table = text.split(r'\label{tab:r1_major15_scale}',1)[0].rsplit(r'\begin{tabular}',1)[1]
    rows = {}
    for line in table.splitlines():
        parts = line.split('&')
        if len(parts)!=7 or not re.fullmatch(r'\d\.\d',parts[0].strip()):
            continue
        rows[parts[0].strip()] = [re.search(r'\d+\.\d+',v)[0] for v in parts[1:]]
    assert list(rows)==['0.6','0.8','1.0']
    return rows


def read_pair(original, normalized, job):
    id = job["id"]
    a,b = [json.loads((directory / f"job_{id:05}.json").read_text())
           for directory in (original, normalized)]
    assert a["ok"] and b["ok"] and a["input_sha"]==b["input_sha"]
    assert a["truth_breaks"]==b["truth_breaks"]==list(TRUE)
    assert a["truth_beta"]==b["truth_beta"]
    def support(beta):
        return [i for i,x in enumerate(beta,1) if x != 0]
    def sequence(x):
        return [] if x is None else x if isinstance(x,list) else [x]
    def record(d):
        return {"breaks": sequence(d["breaks"]), "selected": [sequence(r["selected"]) for r in d["regimes"]]}
    return {"id":id,"rep":job["rep"],"scale":job["scale"],
            "truth":[support(beta) for beta in a["truth_beta"]],
            "original":record(a),"normalized":record(b)}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("original",type=Path)
    parser.add_argument("normalized",type=Path)
    parser.add_argument("--manuscript",type=Path)
    args=parser.parse_args()
    jobs=json.loads(Path(__file__).with_name("normalized").joinpath("JOBS.json").read_text())
    got=replay([read_pair(args.original,args.normalized,job) for job in jobs])
    if args.manuscript:
        assert got==manuscript_cells(args.manuscript)
    for scale,cells in got.items(): print(scale,*cells)

if __name__=="__main__":
    main()

