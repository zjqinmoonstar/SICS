import os
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'
import numpy as np
import pandas as pd
import calendar_data as c
DROP = ['GS1', 'GS5', 'T1YFFM', 'T5YFFM', 'CP3Mx', 'FEDFUNDS', 'COMPAPFFx', 'AAA', 'TB3MS', 'AAAFFM', 'TB3SMFFM', 'TB6MS', 'TB6SMFFM', 'GS10', 'BAA', 'T10YFFM', 'BAAFFM']

def initialize(calendar):
    global data, pcr, rw
    data = c.CalendarData.from_frame(calendar)
    features = tuple((v for v in data.features if v not in DROP))
    pcr = c.ModelSpec('PCR', 'pca')
    rw = {f'RW({w})': c.ModelSpec(f'RW({w})', 'ols', features=features, window_months=w) for w in (180, 240)}

def forecast(x, y, xp):
    beta, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    assert rank == x.shape[1], (rank, x.shape)
    return float(xp @ beta)

def origin_rows(origin):
    cut = c.month_id(origin) - 1
    panel = data.frame.loc[data.frame.index <= cut, list(data.features)].dropna().to_numpy()
    mu, sd = (panel.mean(0), panel.std(0))
    active = sd > np.finfo(float).eps * np.maximum(1, np.abs(mu))
    z = (panel[:, active] - mu[active]) / sd[active]
    n, p = z.shape
    _, sv, vt = np.linalg.svd(z, full_matrices=False)
    ks = np.arange(min(10, p - 1, n - 2) + 1)
    v = np.maximum(np.sum(sv * sv) - np.r_[0.0, np.cumsum(sv[:len(ks) - 1] ** 2)], np.finfo(float).tiny) / (n * p)
    k = int(np.argmin(np.log(v) + ks * (n + p) / (n * p) * np.log(min(n, p))))
    rows = []
    for h in (1, 2, 3):
        target = c.date_label(cut + h)
        actual = float(data.frame.at[cut + h, 'TARGET_Y'])
        x, y, xp, meta = c.make_case(data, target, h, pcr)
        assert meta['estimation_cutoff'] == c.date_label(cut)
        m, s = (x.mean(0), x.std(0))
        aa = s > np.finfo(float).eps * np.maximum(1, np.abs(m))
        zz, pp = ((x[:, aa] - m[aa]) / s[aa], (xp[aa] - m[aa]) / s[aa])
        _, _, vv = np.linalg.svd(zz, full_matrices=False)
        preds = {f'PCR({j})': forecast(zz @ vv[:j].T, y, pp @ vv[:j].T) for j in (1, 2, 3)}
        preds['PCR(SW)'] = forecast((x[:, active] - mu[active]) / sd[active] @ vt[:k].T, y, (xp[active] - mu[active]) / sd[active] @ vt[:k].T)
        for method, spec in rw.items():
            x, y, xp, meta = c.make_case(data, target, h, spec)
            assert meta['estimation_cutoff'] == c.date_label(cut)
            s = x.std(0)
            assert np.all(s > 0)
            preds[method] = forecast(x / s, y, xp / s)
        rows.extend((dict(method=m, rolling_origin=origin, h=h, target=target, actual=actual, prediction=pred) for m, pred in preds.items()))
    return rows
