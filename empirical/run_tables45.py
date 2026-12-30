import os, sys, io, subprocess, shutil
sys.dont_write_bytecode = True
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'
from pathlib import Path
import pandas as pd
from panel import prepare, tables
root = Path(__file__).resolve().parent
raw = root / 'FRED-MD_2025m09.csv'

def rscript_path():
    explicit = os.getenv('RSCRIPT')
    if explicit:
        exe = shutil.which(explicit)
        if not exe:
            raise FileNotFoundError(f"Cannot run RSCRIPT={explicit}")
        return os.path.abspath(exe)
    exe = shutil.which('Rscript')
    if exe:
        return os.path.abspath(exe)
    homes = []
    if os.getenv('R_HOME'):
        homes.append(Path(os.environ['R_HOME']))
    if os.name == 'nt' and os.getenv('ProgramFiles'):
        homes.extend(sorted((Path(os.environ['ProgramFiles']) / 'R').glob('R-*'), reverse=True))
    for home in homes:
        exe = home / 'bin' / ('Rscript.exe' if os.name == 'nt' else 'Rscript')
        if exe.is_file() and os.access(exe, os.X_OK):
            return str(exe.resolve())
    raise FileNotFoundError("Set RSCRIPT to the Rscript executable or add Rscript to PATH.")

def compute(start=1, end=408):
    import pcr_rw, ar1, far
    from aglasso.runner import predict
    rscript = rscript_path()
    panel = prepare(raw).reset_index()
    panel['raw_month'] = panel.raw_month.dt.strftime('%Y-%m-%d')
    origins = pd.date_range('1990-01-01', '2023-12-01', freq='MS').strftime('%Y-%m-%d').tolist()[start - 1:end]
    pcr_rw.initialize(panel)
    ar = ar1.forecast(panel)
    frames = [ar[ar.rolling_origin.isin(origins)], pd.DataFrame([row for origin in origins for row in pcr_rw.origin_rows(origin)]), far.far(panel, origins), pd.DataFrame(predict(panel, root / 'aglasso/groups.csv', origins))]
    for script in ('ms_tx.R', 'ours.R'):
        r = subprocess.run([rscript, '--vanilla', script, str(start), str(end)], input=panel.to_csv(index=False, lineterminator='\n'), cwd=root, text=True, stdout=subprocess.PIPE, check=True)
        frames.append(pd.read_csv(io.StringIO(r.stdout)))
    return pd.concat(frames, ignore_index=True)
if __name__ == '__main__':
    if sys.argv[1:] == ['panel']:
        tables(raw)
    elif sys.argv[1:] == ['--check']:
        subprocess.run([rscript_path(), '--version'], check=True)
    elif len(sys.argv) > 1:
        print(compute(*map(int, sys.argv[1:])).to_string(index=False))
    else:
        from scores import scores
        for table in scores(compute()):
            print(table.to_string())
