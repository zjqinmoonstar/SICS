import numpy as np
import pandas as pd
from scipy.linalg import toeplitz

def scores(frame):
    key = ['rolling_origin', 'h', 'target']
    f = frame[['method', *key, 'actual', 'prediction']]
    expected = pd.date_range('1990-01-01', '2023-12-01', freq='MS').strftime('%Y-%m-%d')
    for (method, h), g in f.groupby(['method', 'h']):
        if h not in (1, 2, 3) or sorted(g.rolling_origin) != list(expected):
            raise ValueError(f'Unexpected forecast origins for {method}, h={h}')
        targets = (pd.to_datetime(g.rolling_origin).dt.to_period('M') + (h - 1)).dt.to_timestamp()
        if not targets.dt.strftime('%Y-%m-%d').eq(g.target).all():
            raise ValueError(f'Misaligned targets for {method}, h={h}')
    methods = ['Ours', 'MS', 'TX', 'AR(1)', 'PCR(1)', 'PCR(2)', 'PCR(3)', 'PCR(SW)', 'FAR', 'RW(240)', 'RW(180)', 'AGLASSO']
    assert set(f.method) == set(methods) and len(f) == 12 * 1224 and (not f.duplicated(['method'] + key).any())
    assert f.groupby(['method', 'h']).size().eq(408).all() and np.isfinite(f[['actual', 'prediction']]).all().all()
    a = f.pivot(index=key, columns='method', values='actual')
    assert np.max(np.abs(a.to_numpy() - a[['Ours']].to_numpy())) < 1e-13
    assert len(a) == 1224
    actual = a.Ours
    pred = f.pivot(index=key, columns='method', values='prediction')[methods]
    d = pred.subtract(actual, axis=0).abs()
    yrs = d.index.get_level_values('rolling_origin').str[:4].astype(int)
    pr = [('1990--1999', 1990, 1999), ('2000--2009', 2000, 2009), ('2010--2023', 2010, 2023), ('Full', 1990, 2023)]
    r4 = pd.DataFrame({(q, h): 100 * d.loc[(yrs >= l) & (yrs <= u) & (d.index.get_level_values('h') == h)].mean() for q, l, u in pr for h in [1, 2, 3]})
    loss = {f'{name}_h{h}': (d.xs(h, level='h').Ours - d.xs(h, level='h')[name]).droplevel('target') for name in methods[1:] for h in (1, 2, 3)}
    F = pd.DataFrame(loss).reset_index()
    assert len(F) == 408 and F.rolling_origin.is_unique
    X = F[list(loss)].to_numpy()
    n = 408
    B = 50000
    b = 1.5 * n ** (1 / 3)
    bw = 0.25 * n ** (-2 / 5)
    z = 6 * np.pi * np.arange(1, n) / (5 * b)
    w = np.r_[1, 3 * (np.sin(z) / z - np.cos(z)) / z ** 2]
    K = toeplitz(np.exp(-0.5 * (np.arange(n) / (n * bw)) ** 2))
    K /= K.sum(1, keepdims=True)
    I = np.eye(n) - K
    M = I.T @ toeplitz(w) @ I

    def denom(x):
        return (M @ x * x).sum(0) / n
    rng = np.random.default_rng()
    draws = []
    for _ in range(B // 500):
        Z = rng.standard_normal((500, n)).T
        draws.extend(np.sqrt(n) * Z.mean(0) / np.sqrt(denom(Z)))
    variance = denom(X)
    valid = np.isfinite(variance) & (variance > 0) & np.any(X != X[:1, :], axis=0)
    t = np.full(X.shape[1], np.nan)
    t[valid] = np.sqrt(n) * X.mean(0)[valid] / np.sqrt(variance[valid])
    valid &= np.isfinite(t)
    t[~valid] = np.nan
    ct = pd.array([pd.NA] * X.shape[1], dtype='Int64')
    ct[valid] = (np.array(draws)[:, None] <= t[valid]).sum(0)
    p = (ct + 1) / (B + 1)
    r5 = pd.DataFrame(dict(comparison=list(loss), T_obs=t, lower_tail_count=ct, p_one_sided=p))
    return (r4, r5)
