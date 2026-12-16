"""Generate Tables 4-5 from the official September 2025 FRED-MD vintage."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
COLS = ["method", "rolling_origin", "h", "target", "actual", "prediction"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw_vintage", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--rscript", default="Rscript", help="Rscript executable")
    p.add_argument("--workers", type=int, default=4, help="concurrent independent fit processes")
    a = p.parse_args()
    if a.workers < 1:
        p.error("--workers must be positive")
    out = a.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    panel = out / "calendar.csv"
    env = {**os.environ, **dict.fromkeys(("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"), "1")}

    def run(*cmd):
        subprocess.run([str(x) for x in cmd], check=True, cwd=ROOT, env=env)

    def py(path, *args):
        run(sys.executable, f"empirical/{path}", *args)

    def r(path, *args):
        run(a.rscript, "--vanilla", f"empirical/{path}", *args)

    py("prepare_panel.py", a.raw_vintage.resolve(), panel)
    py("fit_ar1.py", panel, out / "ar1.csv")
    py("pcr_rw/run.py", panel, out / "pcr_rw.csv", "--workers", a.workers)
    py("far/run.py", panel, out / "far.csv")
    files = [out / x for x in ("ar1.csv", "pcr_rw.csv", "far.csv")]

    # The jobs are independent by origin and horizon; produce a separate file per shard.
    def shards(n):
        count = min(a.workers, n)
        return [(n*i//count + 1, n*(i+1)//count) for i in range(count)]

    for method in ("aglasso", "ms_tx", "ours"):
        tasks = shards(408 if method == "aglasso" else 1224)

        def fit_shard(bounds):
            lo, hi = bounds
            if method == "aglasso":
                folder = out / "aglasso"
                py("aglasso/runner.py", "--panel", panel, "--groups", ROOT / "empirical/aglasso/groups.csv",
                   "--start", lo, "--end", hi, "--out", folder)
                return folder / f"predictions_{lo}.csv"
            target = out / method / f"predictions_{lo}.csv"
            ids = ",".join(map(str, range(lo, hi + 1)))
            r("ms_tx/run.R" if method == "ms_tx" else "ours/eta075/run.R", panel, target, ids)
            return target

        with ThreadPoolExecutor(max_workers=a.workers) as pool:
            files.extend(pool.map(fit_shard, tasks))
    rows = pd.concat([pd.read_csv(x, float_precision="round_trip")[COLS] for x in files], ignore_index=True)
    rows["method"] = rows["method"].replace({"Adaptive Group LASSO": "AGLASSO"})
    dest = out / "paired_forecasts.csv"
    rows.to_csv(dest, index=False)
    py("score_forecasts.py", dest, out / "tables")


if __name__ == "__main__":
    main()
