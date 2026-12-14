from pathlib import Path
import csv, hashlib, json, re, subprocess, sys, tempfile
import pandas as pd

ROOT = Path(__file__).resolve().parent
REPLAY = ROOT / "replay"
METHODS = ['Ours','MS','TX','AR(1)','PCR(1)','PCR(2)','PCR(3)','PCR(SW)','FAR','RW(240)','RW(180)','AGLASSO']
PERIODS = ['1990--1999','2000--2009','2010--2023','Full']
HORIZONS = [1,2,3]
FORECASTS = REPLAY / 'paired_forecasts.csv'

def manuscript_cells(path):
    text = path.read_text(encoding="utf-8")
    def table(label):
        return text.split(r'\label{' + label + '}', 1)[1].split(r'\end{table}', 1)[0]
    def rows(body, n, pattern):
        result = []
        for line in body.splitlines():
            if '&' not in line:
                continue
            label, remainder = line.split('&', 1)
            cells = re.findall(pattern, remainder)
            if len(cells) == n:
                label = label.strip().strip('{}').replace(r'\(', '').replace(r'\)', '')
                result.append(('PCR(SW)' if label == 'SW' else label, cells))
        return result
    t4 = rows(table('tab:oos_common408'), 12, r'\d+\.\d{3}')
    t5 = rows(table('tab:oos_dm_adjusted'), 11, r'<0\.001|\d+\.\d{3}')
    assert [name for name, _ in t4] == METHODS
    assert [name for name, _ in t5] == [f'h={h}' for h in HORIZONS]
    return dict(table4=dict(t4), table5=dict(t5))

def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled (no -O or PYTHONOPTIMIZE).')
    expected = json.loads((REPLAY / 'expected_tables45.json').read_text(encoding='utf-8'))
    assert hashlib.sha256(FORECASTS.read_bytes()).hexdigest() == expected['forecast_sha256']
    if len(sys.argv) > 1:
        cells = manuscript_cells(Path(sys.argv[1]))
        for key in ('table4', 'table5'):
            assert cells[key] == expected[key], f'Changed manuscript cells: {key}'
    with tempfile.TemporaryDirectory() as d:
        out = Path(d)
        subprocess.run([sys.executable, str(ROOT/'score_forecasts.py'), str(FORECASTS), d], check=True)
        t4 = pd.read_csv(out/'table4_rmae_x100.csv', header=[0,1], index_col=0)
        cols = [(p, str(h)) for p in PERIODS for h in HORIZONS]
        got4 = {m:[f'{v:.3f}' for v in t4.loc[m,cols]] for m in METHODS}
        assert got4 == expected['table4'], 'Table 4 printed RMAE cells differ'
        t5 = pd.read_csv(out/'table5_hlz.csv').set_index('comparison')
        got5 = {f'h={h}':[] for h in HORIZONS}
        for h in HORIZONS:
            for m in METHODS[1:]:
                k = f'{m}_h{h}'
                assert t5.at[k,'lower_tail_count'] == expected['tail_counts'][k], f'Table 5 count differs: {k}'
                p = t5.at[k,'p_one_sided']
                got5[f'h={h}'].append('<0.001' if p < .001 else f'{p:.3f}')
        assert got5 == expected['table5'], 'Table 5 printed p-values differ'
        assert t4.idxmin().eq('Ours').sum() == 11
        assert t5.p_one_sided.lt(.05).sum() == 28
    print('Verified: 144 Table 4 cells, 33 Table 5 cells and all 33 archived lower-tail counts.')

if __name__ == '__main__':
    main()
