"""
collapse.py -- the collapse throughput J_c for any m, without sweeping the wall.

The wall eps(J0) diverges at the largest throughput the budget can carry at any
error. Every posynomial in the problem is homogeneous in the rates: scaling all
rates by lambda multiplies the net productive flux per unit Z and the traffic
per unit Z by the same lambda. So the throughput constraint J0 Z <= fwd - bwd and
the budget traffic <= A Z can be met together iff

    J0 <= A (fwd - bwd) / traffic,

a ratio that does not depend on the overall scale. Hence

    J_c = A * max_x  (fwd(x) - bwd(x)) / traffic(x)

over the log-rates x, with no error constraint. This is a smooth unconstrained
problem in 2|edges| variables (20 at m=4), solved here by L-BFGS from many
random starts with exact gradients of the log-sum-exp forms. Any x gives a
feasible throughput, so the best value found is a certified LOWER bound on J_c;
the multistart spread says how tight it is.

Check: at m=2 it must reproduce the closed form A / min_r L(r) of analytic.py.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

from .sigp import build_model, rho_all, _pieces


def _lse_grad(P, x):
    """log p(x) and its gradient."""
    t = np.log(P.c) + P.E @ x
    mx = t.max()
    w = np.exp(t - mx)
    s = w.sum()
    return mx + np.log(s), (w / s) @ P.E


def pieces(m: int, F: float):
    model = build_model(m, F)
    return _pieces(model, rho_all(model), 1.0)


def log_J(P, x, A: float = 1.0):
    """log of A (fwd - bwd)/traffic and its gradient; -inf where fwd <= bwd."""
    lf, gf = _lse_grad(P["fwd"], x)
    lb, gb = _lse_grad(P["bwd"], x)
    lt, gt = _lse_grad(P["traffic"], x)
    d = lb - lf
    if d >= 0:
        return -np.inf, np.zeros_like(x)
    q = np.exp(d)                       # bwd/fwd < 1
    val = np.log(A) + lf + np.log1p(-q) - lt
    grad = gf - (q / (1 - q)) * (gb - gf) - gt
    return val, grad


def jc_multistart(m: int, F: float, A: float = 1.0, starts: int = 64,
                  seed: int = 0, box: float = 9.0, P=None):
    """Best J_c over `starts` random starts. Returns the value, the log-rates,
    and every start's result so the spread can be reported."""
    P = P or pieces(m, F)
    n = P["Z"].nvar
    rng = np.random.default_rng(seed)
    vals, best, best_x = [], -np.inf, None

    def f(x):
        v, g = log_J(P, x, A)
        if not np.isfinite(v):
            return 1e6, np.zeros_like(x)
        return -v, -g

    for _ in range(starts):
        x0 = rng.uniform(-3.0, 3.0, n)
        # start on the productive side: a forward bias on the productive step
        if not np.isfinite(log_J(P, x0, A)[0]):
            x0 = rng.uniform(-3.0, 3.0, n)
        res = minimize(f, x0, jac=True, method="L-BFGS-B",
                       bounds=[(-box, box)] * n,
                       options=dict(maxiter=5000, ftol=1e-15, gtol=1e-10))
        v = -res.fun if res.fun < 1e5 else -np.inf
        vals.append(float(np.exp(v)) if np.isfinite(v) else 0.0)
        if v > best:
            best, best_x = v, res.x
    vals = np.array(vals)
    return dict(m=m, F=F, A=A, Jc=float(np.exp(best)), x=best_x.tolist(),
                starts=starts, values=vals.tolist(),
                n_within_1e4=int(np.sum(vals >= np.exp(best) * (1 - 1e-4))))


# ------------------------------------------------ the wall, inverted ---
def log_eps(P, x):
    """log of the error num/den and its gradient. Degree zero in the rates."""
    ln, gn = _lse_grad(P["num"], x)
    ld, gd = _lse_grad(P["den"], x)
    return ln - ld, gn - gd


def jmax_at_ratio(m: int, F: float, R: float, A: float = 1.0, starts: int = 32,
                  seed: int = 0, box: float = 40.0, P=None, x0s=None):
    """Largest throughput at error eps = R / F^m: the wall read sideways.

    J(x) and eps(x) are both scale-free, so this is max log J(x) subject to
    log eps(x) <= log(R / F^m), in the log-rates with one of them fixed to 0
    (the scale). SLSQP with exact gradients, from random starts and from any
    warm starts given. Every point returned satisfies the constraint, so the
    value is a certified LOWER bound on J_max(eps), equivalently an upper bound
    on the wall at that throughput."""
    from scipy.optimize import minimize as _min
    P = P or pieces(m, F)
    n = P["Z"].nvar
    target = np.log(R) - m * np.log(F)
    rng = np.random.default_rng(seed)

    def full(z):
        return np.concatenate([[0.0], z])

    def f(z):
        v, g = log_J(P, full(z), A)
        if not np.isfinite(v):
            return 50.0, np.zeros(n - 1)
        return -v, -g[1:]

    def c(z):
        return target - log_eps(P, full(z))[0]

    def cj(z):
        return -log_eps(P, full(z))[1][1:]

    inits = [np.asarray(x, float)[1:] - np.asarray(x, float)[0] for x in (x0s or [])]
    inits += [rng.uniform(-6.0, 6.0, n - 1) for _ in range(starts)]
    best, best_x, vals = -np.inf, None, []
    for z0 in inits:
        try:
            res = _min(lambda z: f(z)[0], z0, jac=lambda z: f(z)[1], method="SLSQP",
                       constraints=[dict(type="ineq", fun=c, jac=cj)],
                       bounds=[(-box, box)] * (n - 1),
                       options=dict(maxiter=2000, ftol=1e-14))
        except Exception:
            continue
        z = res.x
        if c(z) < -1e-9:                      # constraint not met: not a certificate
            continue
        v = -f(z)[0]
        vals.append(float(v))
        if v > best:
            best, best_x = v, full(z)
    return dict(m=m, F=F, R=R, J=float(np.exp(best)) if np.isfinite(best) else None,
                x=None if best_x is None else best_x.tolist(), n_valid=len(vals))
