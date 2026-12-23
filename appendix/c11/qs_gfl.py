import os
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'
import time
import numpy as np
from qs_gfl_newton import active_newton
try:
    if os.environ.get('QS_DISABLE_NUMBA') == '1':
        raise ImportError('explicit numpy backend')
    from numba import njit
except ImportError:

    def njit(*args, **kwargs):
        return lambda f: f

@njit(cache=False)
def _block(q, vals, V, c):
    p = len(q)
    norm = np.sqrt(np.sum(q * q))
    if norm <= c:
        return np.zeros(p)
    z = V.T @ q
    lo = 0.0
    hi = max(1.0, np.max(vals))
    while np.sum((hi * z / (vals + hi)) ** 2) < c * c:
        hi *= 2.0
    for _ in range(80):
        mu = (lo + hi) / 2
        if np.sum((mu * z / (vals + mu)) ** 2) > c * c:
            hi = mu
        else:
            lo = mu
    return V @ (z / (vals + (lo + hi) / 2))

@njit(cache=False)
def _sweep(y, X, pinv, th, e, vals, vecs, active, c):
    n, p = X.shape
    delta = pinv @ e
    th[0] += delta
    e -= X @ delta
    for j in range(1, n):
        if not active[j]:
            continue
        old = th[j].copy()
        partial = e[j:] + X[j:] @ old
        q = X[j:].T @ partial
        new = _block(q, vals[j], vecs[j], c)
        th[j] = new
        e[j:] = partial - X[j:] @ new
        if np.sum(new * new) == 0:
            active[j] = False
    delta = pinv @ e
    th[0] += delta
    e -= X @ delta
    return (th, e, active)

@njit(cache=False)
def _cert(y, X, th, e, lam):
    n, p = X.shape
    score = np.zeros(p)
    maxscore = 0.0
    kk = 0.0
    reg = 0.0
    worst = -1
    worstv = 0.0
    for j in range(n - 1, 0, -1):
        score += 2 / n * X[j] * e[j]
        sn = np.sqrt(np.sum(score * score))
        maxscore = max(maxscore, sn)
        tn = np.sqrt(np.sum(th[j] * th[j]))
        reg += tn
        if tn > 0:
            err = np.sqrt(np.sum((score - lam * th[j] / tn) ** 2))
        else:
            err = max(0.0, sn - lam)
            if err > worstv:
                worstv = err
                worst = j
        kk = max(kk, err)
    score += 2 / n * X[0] * e[0]
    kk = max(kk, np.sqrt(np.sum(score * score)))
    c = min(1.0, lam / max(maxscore, 1e-300))
    ed = c * e
    obj = np.sum(e * e) / n + lam * reg
    dual = (2 * np.sum(y * ed) - np.sum(ed * ed)) / n
    return (obj, obj - dual, kk, worst, worstv)

def prepare(y, X):
    y = np.ascontiguousarray(y, dtype=np.float64)
    X = np.ascontiguousarray(X, dtype=np.float64)
    n, p = X.shape
    u, s, vh = np.linalg.svd(X, full_matrices=False)
    if min(s) <= 1e-10 * max(s):
        raise ValueError('full_design_rank_failure')
    pinv = np.ascontiguousarray(vh.T / s @ u.T)
    H = np.zeros((p, p))
    vals = np.zeros((n, p))
    vecs = np.zeros((n, p, p))
    for j in range(n - 1, -1, -1):
        H += np.outer(X[j], X[j])
        v, V = np.linalg.eigh(H)
        if min(v) < -1e-10 * max(1.0, max(v)):
            raise ValueError('negative_gram_eigenvalue')
        vals[j] = np.maximum(v, 0)
        vecs[j] = V
    e = y - X @ (pinv @ y)
    scores = 2 / n * np.cumsum(X * e[:, None], axis=0)[:-1]
    lm = float(np.max(np.linalg.norm(scores, axis=1)))
    return (y, X, pinv, vals, vecs, lm)
NEWTON_DENSE_LIMIT = 1600

def independent_certificate(y, X, th, lam):
    n = len(y)
    e = y - np.sum(X * np.cumsum(th, axis=0), axis=1)
    score = 2 / n * np.cumsum((X * e[:, None])[::-1], axis=0)[::-1]
    norms = np.linalg.norm(th[1:], axis=1)
    sn = np.linalg.norm(score[1:], axis=1)
    errs = np.maximum(sn - lam, 0)
    nz = norms > 0
    errs[nz] = np.linalg.norm(score[1:][nz] - lam * th[1:][nz] / norms[nz, None], axis=1)
    kkt = max(float(np.linalg.norm(score[0])), float(max(errs)))
    obj = float(e @ e / n + lam * sum(norms))
    dual_residual = e - X @ np.linalg.lstsq(X, e, rcond=1e-10)[0]
    dual_scores = 2 / n * np.cumsum((X * dual_residual[:, None])[::-1], axis=0)[::-1]
    dual_norms = np.linalg.norm(dual_scores[1:], axis=1)
    scale = min(1.0, lam / max(float(max(dual_norms)), 1e-300))
    ed = dual_residual * scale
    gap = obj - float((2 * y @ ed - ed @ ed) / n)
    return dict(independent_objective=obj, independent_gap=gap, independent_kkt=kkt, pooled_score_norm=float(np.linalg.norm(score[0])), dual_max_group_norm=float(max(dual_norms) * scale), dual_pooled_score_norm=float(np.linalg.norm(2 / n * X.T @ ed)), normalized_kkt=kkt / (1 + lam), normalized_gap=abs(gap) / (1 + obj))

def solve(prep, lam, th=None, tol=1e-07, maxiter=20000, maxseconds=900):
    y, X, pinv, vals, vecs, _ = prep
    n, p = X.shape
    if th is None:
        th = np.zeros((n, p))
        th[0] = pinv @ y
    else:
        th = th.copy()
    e = y - np.sum(X * np.cumsum(th, axis=0), axis=1)
    active = np.linalg.norm(th, axis=1) > 0
    active[0] = True
    start = time.monotonic()
    newton_steps = 0
    certificate_refreshes = 0
    for it in range(maxiter):
        th, e, active = _sweep(y, X, pinv, th, e, vals, vecs, active, n * lam / 2)
        if it > 0 and it % 10 == 0:
            th, e, used = active_newton(y, X, th, e, lam)
            newton_steps += int(used)
            active = np.linalg.norm(th, axis=1) > 0
        obj, gap, kkt, worst, worstv = _cert(y, X, th, e, lam)
        if not np.isfinite(obj + gap + kkt):
            raise FloatingPointError('nonfinite_certificate')
        if gap >= -tol * (1 + obj) and gap / (1 + obj) <= tol and (kkt / (1 + lam) <= tol):
            independent = independent_certificate(y, X, th, lam)
            if not all((np.isfinite(v) for v in independent.values())):
                raise FloatingPointError('nonfinite_independent_certificate')
            if independent['dual_pooled_score_norm'] > tol * (1 + lam) or independent['independent_kkt'] / (1 + lam) > tol * 1.01 or abs(independent['independent_gap']) / (1 + obj) > tol * 1.01:
                e = y - np.sum(X * np.cumsum(th, axis=0), axis=1)
                correction = pinv @ e
                th[0] += correction
                e -= X @ correction
                active = np.linalg.norm(th, axis=1) > 0
                active[0] = True
                certificate_refreshes += 1
            else:
                return (th, dict(objective=obj, duality_gap=gap, kkt=kkt, iterations=it + 1, newton_steps=newton_steps, certificate_refreshes=certificate_refreshes, seconds=time.monotonic() - start, **independent))
        if worst >= 0 and worstv > tol * (1 + lam):
            active[worst] = True
        if time.monotonic() - start > maxseconds:
            raise RuntimeError(f'lambda_time_limit: iterations={it + 1}, objective={obj:.12g}, gap={gap:.12g}, kkt={kkt:.12g}, active={int(active.sum())}')
    raise RuntimeError(f'lambda_iteration_limit: iterations={it + 1}, objective={obj:.12g}, gap={gap:.12g}, kkt={kkt:.12g}, active={int(active.sum())}')

def matlab_peaks(theta, h=1.0, min_distance=None):
    n, p = theta.shape
    if min_distance is None:
        min_distance = p + 1
    magnitude = np.linalg.norm(theta[1:], axis=1)
    k = np.arange(-(n - 2), n - 1, dtype=float)
    kernel = np.exp(-0.5 * (k / h) ** 2) / np.sqrt(2 * np.pi)
    smooth = np.convolve(magnitude, kernel, mode='full')[n - 2:2 * n - 3]
    candidates = []
    i = 1
    while i < len(smooth) - 1:
        j = i
        while j + 1 < len(smooth) and smooth[j + 1] == smooth[i]:
            j += 1
        if smooth[i] > smooth[i - 1] and j + 1 < len(smooth) and (smooth[j] > smooth[j + 1]):
            candidates.append(i)
        i = j + 1
    keep = []
    for i in sorted(candidates, key=lambda j: (-smooth[j], j)):
        if all((abs(i - j) >= min_distance for j in keep)):
            keep.append(i)
    return (np.array(sorted((j + 2 for j in keep)), dtype=int), smooth)

def post_ols(y, X, breaks, rank_tol=1e-10):
    n, p = X.shape
    points = np.r_[1, np.asarray(breaks, dtype=np.int64), n + 1].astype(np.int64)
    path = np.zeros_like(X)
    rss = 0.0
    conditions = []
    for a, b in zip(points[:-1], points[1:]):
        A = X[a - 1:b - 1]
        z = y[a - 1:b - 1]
        if len(z) <= p:
            return (None, 'segment_no_positive_df')
        scales = np.sqrt(np.sum(A * A, axis=0))
        if min(scales) <= np.finfo(float).eps:
            return (None, 'segment_zero_column')
        u, s, vh = np.linalg.svd(A / scales, full_matrices=False)
        if min(s) <= rank_tol * max(s):
            return (None, 'segment_rank_failure')
        beta = vh.T @ (u.T @ z / s) / scales
        e = z - A @ beta
        rss += e @ e
        path[a - 1:b - 1] = beta
        conditions.append(float(max(s) / min(s)))
    return (dict(path=path, rss=float(rss), ic=float(np.log(rss / n) + p * (len(breaks) + 1) / np.sqrt(n)), conditions=conditions), None)
