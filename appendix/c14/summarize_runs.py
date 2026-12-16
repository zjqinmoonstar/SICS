import argparse
import json
from pathlib import Path
from statistics import mean
from math import sqrt

p=argparse.ArgumentParser()
p.add_argument("run",type=Path)
a=p.parse_args()
for d in ("A","B","AB"):
    rows=[json.loads((a.run/"results"/f"{d}_{i:03}.json").read_text()) for i in range(1,201)]
    assert all(r["ok"] and r["rep"] == i and r["design"] == d for i,r in enumerate(rows,1))
    x=[r["metrics"] for r in rows]
    rmse=f"{sqrt(mean(r['full_MSE'] for r in x)):.1f}"
    if d=="A":
        print(d,"-","--",rmse,f"{100*mean(r['mhat']==0 for r in x):.1f}")
    else:
        print(d,f"{mean(r['PCE'] for r in x):.4f}",f"{mean(r['HD100'] for r in x if not r['HD_infinite']):.4f}",rmse,"-")
