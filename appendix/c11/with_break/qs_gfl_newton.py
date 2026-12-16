"""Cumulative-sum Newton products and diagonal-PCG for the reported Qian–Su fit."""
import numpy as np

NEWTON_DENSE_LIMIT = 1600


class ActiveDesign:
    """Implicit A = [1{t >= j} X_t] for the sorted active group indices."""

    def __init__(self, X, groups):
        self.X = np.asarray(X, dtype=np.float64)
        self.groups = np.asarray(groups, dtype=np.int64)
        self.n, self.p = self.X.shape
        self.m = len(self.groups)
        if (not self.m or self.groups[0] != 0
                or np.any(np.diff(self.groups) <= 0)
                or self.groups[-1] >= self.n):
            raise ValueError('groups must be strictly increasing, start at 0, and be < n')
        self.owner = np.searchsorted(self.groups, np.arange(self.n), side='right') - 1

    def forward(self, w):
        coefficients = np.cumsum(np.asarray(w).reshape(self.m, self.p), axis=0)
        return np.einsum('ij,ij->i', self.X, coefficients[self.owner])

    def transpose(self, z):
        suffix = np.cumsum((self.X * np.asarray(z)[:, None])[::-1], axis=0)[::-1]
        return suffix[self.groups].reshape(-1)

    def diagonal(self):
        suffix = np.cumsum((self.X * self.X)[::-1], axis=0)[::-1]
        return (2.0 / self.n * suffix[self.groups]).reshape(-1)



def pcg_direction(design, theta_active, grad, lam,
                  linear_rtol=1e-4, linear_atol=1e-12, maxiter=None):
    """Solve the ORIGINAL Hessian system approximately; return delta, info.

    The default residual metric and tolerance equal original diagonal-PCG:
    sqrt(r' diag(H)^-1 r) <= max(1e-12, 1e-4 * initial_norm).
    We explicitly re-evaluate the true residual before declaring convergence.
    """
    p = design.p
    theta_active = np.asarray(theta_active, dtype=np.float64)
    norms = np.linalg.norm(theta_active[1:], axis=1)
    if not np.isfinite(lam) or lam < 0 or np.any(norms < 1e-12):
        raise ValueError('invalid lambda or nonsmooth active group')
    dirs = theta_active[1:] / norms[:, None]
    weights = lam / norms
    diagonal = design.diagonal()
    diagonal[p:] += (weights[:, None] * (1.0 - dirs * dirs)).reshape(-1)
    diagonal = np.maximum(diagonal, 1e-14)

    def hv(w):
        out = (2.0 / design.n) * design.transpose(design.forward(w))
        tail = w[p:].reshape(-1, p)
        out[p:] += (weights[:, None] *
                    (tail - dirs * np.sum(dirs * tail, axis=1)[:, None])).reshape(-1)
        return out

    def precondition(r):
        return r / diagonal

    rhs = -np.asarray(grad, dtype=np.float64)
    delta = np.zeros_like(rhs)
    residual = rhs.copy()
    def residual_norm(r):
        squared = float(r @ (r / diagonal))
        return float(np.sqrt(max(0.0, squared))) if np.isfinite(squared) else float('inf')
    initial_norm = residual_norm(residual)
    target = max(linear_atol, linear_rtol * initial_norm)
    maxiter = min(1000, len(rhs)) if maxiter is None else int(maxiter)
    status = 'iteration_limit'
    iterations = 0
    restarts = 0
    z = precondition(residual)
    direction = z.copy()
    rz = float(residual @ z)
    if initial_norm <= target:
        status = 'converged'
    else:
        for it in range(maxiter):
            iterations = it + 1
            hdir = hv(direction)
            den = float(direction @ hdir)
            if not np.isfinite(den + rz) or den <= 0 or rz <= 0:
                status = 'nonpositive_or_nonfinite_curvature'
                break
            alpha = rz / den
            delta += alpha * direction
            residual -= alpha * hdir
            if residual_norm(residual) <= target:
                # Recurrences can understate residuals in ill-conditioned designs.
                residual = rhs - hv(delta)
                if residual_norm(residual) <= target:
                    status = 'converged'
                    break
                restarts += 1
                z = precondition(residual)
                direction = z.copy()
                rz = float(residual @ z)
                continue
            z = precondition(residual)
            newrz = float(residual @ z)
            direction = z + (newrz / rz) * direction
            rz = newrz
    true_residual = rhs - hv(delta)
    actual_norm = residual_norm(true_residual)
    # Even a capped direction may be useful, as in the original. Only Armijo
    # and the unchanged OUTER certificate determine acceptance/convergence.
    info = dict(method='structured_diagonal_pcg',
                iterations=iterations, status=status,
                residual_norm=actual_norm, target=target,
                converged=bool(actual_norm <= target),
                residual_restarts=restarts,
                preconditioner_floored_eigenvalues=0,
                descent=float(np.asarray(grad) @ delta))
    return delta, info


def active_newton_with_info(y, X, th, e, lam):
    """Same mutation/return semantics as the original, plus diagnostics."""
    n, p = X.shape
    groups = np.r_[0, np.where(np.linalg.norm(th[1:], axis=1) > 0)[0] + 1]
    info = dict(accepted=False)
    if len(groups) <= 1:
        return th, e, False, dict(info, reason='no_penalized_active_groups')
    v = th[groups].reshape(-1)
    norms = np.linalg.norm(th[groups[1:]], axis=1)
    if min(norms) < 1e-12:
        return th, e, False, dict(info, reason='near_nonsmooth_group')
    dirs = th[groups[1:]] / norms[:, None]
    design = ActiveDesign(X, groups)
    # Retain the original small-system branch rather than change every solve.
    if len(v) <= NEWTON_DENSE_LIMIT:
        A = np.hstack([np.vstack((np.zeros((j, p)), X[j:])) for j in groups])
        grad = -2.0 / n * A.T @ e
        grad[p:] += (lam * dirs).reshape(-1)
        H = 2.0 / n * (A.T @ A)
        for k, r in enumerate(norms, 1):
            u = dirs[k - 1]
            H[k*p:(k+1)*p, k*p:(k+1)*p] += lam / r * (np.eye(p) - np.outer(u, u))
        try:
            delta = np.linalg.solve(H, -grad)
        except np.linalg.LinAlgError:
            return th, e, False, dict(info, reason='dense_singular_hessian')
        info['method'] = 'original_dense'
        Ad = A @ delta
    else:
        grad = -2.0 / n * design.transpose(e)
        grad[p:] += (lam * dirs).reshape(-1)
        delta, direction_info = pcg_direction(design, th[groups], grad, lam)
        info.update(direction_info)
        Ad = design.forward(delta)
    descent = float(grad @ delta)
    if not np.isfinite(descent) or descent >= 0:
        return th, e, False, dict(info, reason='not_descent')
    old = float(e @ e / n + lam * sum(norms))
    alpha = 1.0
    for backtracks in range(35):
        cand = v + alpha * delta
        enew = e - alpha * Ad
        obj = float(enew @ enew / n + lam *
                    np.linalg.norm(cand.reshape(-1, p)[1:], axis=1).sum())
        if np.isfinite(obj) and obj <= old + 1e-4 * alpha * descent:
            th[groups] = cand.reshape(-1, p)
            info.update(accepted=True, alpha=alpha, backtracks=backtracks,
                        old_objective=old, new_objective=obj, descent=descent)
            return th, enew, True, info
        alpha *= 0.5
    return th, e, False, dict(info, reason='armijo_failed')


def active_newton(y, X, th, e, lam):
    return active_newton_with_info(y, X, th, e, lam)[:3]
