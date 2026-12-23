import os, sys, io, subprocess
sys.dont_write_bytecode = True
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'
from pathlib import Path
import pandas as pd
from panel import prepare, tables
from scores import scores
import pcr_rw, ar1, far
from aglasso.runner import predict
root = Path(__file__).resolve().parent
raw = root / 'FRED-MD_2025m09.csv'

def compute(start=1, end=408):
    panel = prepare(raw).reset_index()
    panel['raw_month'] = panel.raw_month.dt.strftime('%Y-%m-%d')
    origins = pd.date_range('1990-01-01', '2023-12-01', freq='MS').strftime('%Y-%m-%d').tolist()[start - 1:end]
    pcr_rw.initialize(panel)
    ar = ar1.forecast(panel)
    frames = [ar[ar.rolling_origin.isin(origins)], pd.DataFrame([row for origin in origins for row in pcr_rw.origin_rows(origin)]), far.far(panel, origins), pd.DataFrame(predict(panel, root / 'aglasso/groups.csv', origins))]
    for script in ('ms_tx.R', 'ours.R'):
        r = subprocess.run([os.getenv('RSCRIPT', 'Rscript'), '--vanilla', script, str(start), str(end)], input=panel.to_csv(index=False, lineterminator='\n'), cwd=root, text=True, stdout=subprocess.PIPE, check=True)
        frames.append(pd.read_csv(io.StringIO(r.stdout)))
    return pd.concat(frames, ignore_index=True)
if __name__ == '__main__':
    if sys.argv[1:] == ['panel']:
        tables(raw)
    elif len(sys.argv) > 1:
        print(compute(*map(int, sys.argv[1:])).to_string(index=False))
    else:
        for table in scores(compute()):
            print(table.to_string())
