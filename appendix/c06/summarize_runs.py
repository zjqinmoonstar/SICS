import argparse
import json
import math
from pathlib import Path
from statistics import mean, stdev

p=argparse.ArgumentParser()
p.add_argument("jsonl",type=Path)
a=p.parse_args()
rows=[json.loads(l) for l in a.jsonl.read_text().splitlines() if l.strip()]
assert len(rows)==800
for rho in (0,.3,.6,.9):
    x=[r for r in rows if r["rho"]==rho]
    assert len(x)==200 and {r["rep"] for r in x}==set(range(1,201))
    def se(v):
        return stdev(v)/math.sqrt(len(v))
    cr=[100*r["CR"] for r in x]
    pce=mean(r["PCE"] for r in x)
    hd=[r["HD"] for r in x if r["HD"] is not None]
    sse=[r["SSE"] for r in x if r["PCE"]]
    rmse=math.sqrt(mean(sse))
    print(f"{rho}: CR {mean(cr):.2f} ({se(cr):.2f}); PCE {100*pce:.2f} ({100*math.sqrt(pce*(1-pce)/len(x)):.2f}); HD {mean(hd):.2f} ({se(hd):.2f}); RMSE {rmse:.1f} ({se(sse)/(2*rmse):.1f})")
