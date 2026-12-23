import numpy as np
import csv

def fit(D, y, x, groups):
    yscale = np.linalg.norm(y)
    assert yscale > 0
    yy = y / yscale
    ls0, _, rank, _ = np.linalg.lstsq(D, yy, rcond=None)
    p = D.shape[1]
    group_sizes = np.array([len(ix) for ix in groups])
    sc = np.ones(p)
    sp = []
    for ix in groups:
        ss = np.linalg.svd(D[:, ix], compute_uv=False)
        assert ss[0] > 0
        sc[ix] = ss[0]
    Z = D / sc
    w = np.array([1 / (np.linalg.norm(ls0[ix]) * sc[ix[0]]) for ix in groups])
    assert np.isfinite(w).all()
    wscale = np.median(w)
    w /= wscale
    G = Z.T @ Z
    c = Z.T @ yy
    blockG = [G[np.ix_(ix, ix)] for ix in groups]
    sp = [np.linalg.eigh(m) for m in blockG]
    sp = [(np.maximum(e, 0.0), q) for e, q in sp]
    lsn = np.array([np.linalg.norm(ls0[ix] * sc[ix]) for ix in groups])
    lmax = max((np.linalg.norm(c[ix]) / wj for ix, wj in zip(groups, w)))
    eye = np.eye(p)

    def ng(a):
        return np.array([np.linalg.norm(a[ix]) for ix in groups])

    def prox_exact(eg, q, z, t):
        nz = np.linalg.norm(z)
        if nz <= t:
            return np.zeros_like(z)
        a = q.T @ z
        hi = max(eg[-1] * t / (nz - t), 1e-18)
        lo = 0.0
        for _ in range(52):
            m = (lo + hi) / 2
            b = a / (eg + m)
            if m * np.linalg.norm(b) > t:
                hi = m
            else:
                lo = m
        return q @ (a / (eg + (lo + hi) / 2))

    def path_one(lam, b):
        sw = lam * w
        for it in range(9000):
            g = c - G @ b
            for ix, Q, (e, q), pen in zip(groups, blockG, sp, sw):
                z = Q @ b[ix] + g[ix]
                bnew = prox_exact(e, q, z, pen)
                g -= G[:, ix] @ (bnew - b[ix])
                b[ix] = bnew
            bn = ng(b)
            bn0 = bn > 0
            grad = g.copy()
            for ix, pen, r in zip(groups, sw, bn):
                if r:
                    grad[ix] -= b[ix] * (pen / r)
            gn = ng(grad)
            res = float(np.max(np.where(bn0, gn, np.maximum(0, gn - sw))))
            if res < 3e-10:
                return (b, res)
            if it % 2 == 0 and bn0.any():
                H = G.copy()
                active = np.zeros(p, dtype=bool)
                for ix, pen, r in zip(groups, sw, bn):
                    if r:
                        u = b[ix] / r
                        iix = np.ix_(ix, ix)
                        H[iix] += pen / r * (eye[iix] - np.outer(u, u))
                        active[ix] = True
                HH = H[np.ix_(active, active)]
                try:
                    direction = np.linalg.solve(HH, grad[active])
                except np.linalg.LinAlgError:
                    continue
                d = np.zeros(p)
                d[active] = direction
                gd = grad @ d
                if gd <= 0:
                    continue
                grad0 = -g @ d
                curvature = 0.5 * d @ (G @ d)
                merit = -0.0001 * gd
                for mult in 0.5 ** np.arange(24):
                    bb = b + mult * d
                    inc = mult * grad0 + mult ** 2 * curvature + sw @ (ng(bb) - bn)
                    if inc <= mult * merit:
                        b = bb
                        break
        raise RuntimeError(('agLASSO KKT', lam, res))
    fractions = np.r_[np.geomspace(1.0, 1e-05, 81), 0.0]
    b = np.zeros(p)
    results = []
    for ind, f in enumerate(fractions):
        lam = lmax * f
        if ind == 0:
            b = np.zeros(p)
            kkt = 0.0
        elif f == 0:
            b = ls0 * sc
            kkt = np.linalg.norm(c - G @ b, np.inf)
        else:
            b, kkt = path_one(lam, b.copy())
        rr = yy - Z @ b
        rss = rr @ rr
        bn = ng(b)
        df = float(np.sum((bn > 0) + (group_sizes - 1) * bn / lsn))
        n = len(yy)
        lc = np.log(rss * yscale ** 2 / n)
        results.append((lc + np.log(n) * df / n, b.copy()))
    _, v = min(results, key=lambda q: q[0])
    bh = v / sc * yscale
    pred = x @ bh
    assert abs(pred - x / sc @ v * yscale) < 1e-11
    return pred

def y_norm(y):
    return np.linalg.norm(y)

def predict(frame, groupsfile, origins):
    rr = frame.to_dict('records')
    obs = [nm for nm in frame.columns if nm not in {'raw_month', 'month_id', 'TARGET_Y', 'CPIAUCSL'}]
    with open(groupsfile, encoding='utf-8-sig', newline='') as f:
        m = list(csv.reader(f))[1:]
    g = {a: b for a, b in m}
    assert len(g) == len(m)
    assert len(obs) == 120 and set(obs) == set(g)
    assert set(g.values()) == set('12345678')
    assert np.all(np.diff([int(r['month_id']) for r in rr]) == 1)

    def num(x):
        return float(x) if x not in ('', 'NA', 'NaN') else np.nan
    Y = np.array([num(r['TARGET_Y']) for r in rr])
    X = np.array([[num(r[nm]) for nm in obs] for r in rr])
    dates = np.array([r['raw_month'] for r in rr])
    assert np.allclose(Y, [num(r['CPIAUCSL']) for r in rr], equal_nan=True, atol=0, rtol=0)
    groups = [np.array([i for i, nm in enumerate(obs) if int(g[nm]) == j]) for j in range(1, 9)]
    ix0 = np.flatnonzero((dates >= '1990-01-01') & (dates <= '2023-12-01'))
    rows = []
    for origin in ix0:
        if dates[origin] not in origins:
            continue
        for h in (1, 2, 3):
            target = origin + h - 1
            candidates = np.arange(0, target - 2 * h + 1)
            train = candidates[np.isfinite(X[candidates]).all(axis=1) & np.isfinite(Y[candidates + h])]
            assert len(train) > 0 and train[-1] + h == origin - 1 and np.all(train + h < origin)
            xx = X[origin - 1, :]
            assert np.isfinite(X[train]).all() and np.isfinite(Y[train + h]).all() and np.isfinite(xx).all()
            v = fit(X[train], Y[train + h], xx, groups)
            key = dict(rolling_origin=dates[origin], h=h, target=dates[target])
            rows.append(dict(method='AGLASSO', **key, actual=Y[target], prediction=v))
    return rows
