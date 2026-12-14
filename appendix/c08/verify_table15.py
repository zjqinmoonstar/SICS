"""Reconstruct the PCE, finite HD and time-weighted FDP of both C.8 arms."""
import json
import re
import sys
from pathlib import Path

FROZEN = Path(__file__).resolve().with_name('paired_supports.json')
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

def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    data=json.loads(FROZEN.read_text(encoding='utf8'))
    got=replay(data['pairs'])
    assert got==data['expected'], (got,data['expected'])
    if len(sys.argv)>1:
        assert got==manuscript_cells(Path(sys.argv[1]))
    for c, cells in got.items():
        print(c,*cells)
    print('Verified all 18 printed C.8 cells.')

if __name__=='__main__':
    main()
