"""
series.py -- the series design, in closed form, for any m.

The optimum found numerically near the Hopfield limit (collapse.jmax_at_ratio,
m = 3 and 4) is a chain: binding from the free enzyme, m - 1 checkpoints each
with an irreversible forward step and a discard back to the free enzyme, the
productive step, and release. The checkpoints carry equal rejection ratios.
This module writes that design down exactly.

Rates. Binding a (same on both branches, from the shared free state). At
checkpoint k = 1..m-1: forward w_k, discard d_k on the right branch and F d_k on
the wrong one (dissociation into the free state carries F); r_k = d_k / w_k.
Release from the final state at rate l, F l on the wrong branch. Backward rates
are zero, so the traffic of an edge is its one-way flux and every transition is
counted once.

Error. With forward steps irreversible, the flux into each state is the binding
flux times the probability of passing the checkpoints before it, and the
occupancy of the final state is that flux over its exit rate. Hence

    eps = pi_W(m) / pi_R(m) = (1/F) prod_k (1 + r_k) / (1 + F r_k)
    eps F^m = prod_k (1 + r_k) / (r_k + 1/F)                          (exact)

Traffic. Per binding event a branch makes one binding transition, one transition
at every checkpoint it reaches (forward or discard), and one release if it gets
through. The binding flux is the same on both branches (same rate, same source
state), so with P_c = prod_k 1/(1 + c_k r_k) the pass probabilities (c = 1 right,
c = F wrong) and reach_c(k) = prod_{j<k} 1/(1 + c r_j),

    L = A / J = [ (1 + sum_k reach_R(k) + P_R) + (1 + sum_k reach_W(k) + P_W) ] / P_R  (exact)

For r_k >> 1 the first checkpoint stops almost everything, so each branch costs
two transitions per binding event and L -> 4 prod_k (1 + r_k): the 4 of the law.

Allocation. At fixed delta = eps F^m - 1 ~ (1 - 1/F) sum 1/r_k, the product
prod r_k is smallest when the r_k are equal (AM-GM), r = (m-1)(1-1/F)/delta,
which gives J = (A/4) [delta / ((m-1)(1-1/F))]^(m-1) (1 + O(delta)).

This is a constructive lower bound on J_max for every m. That no other design on
the complete template does better (the converse) is checked numerically against
collapse.jmax_at_ratio, not proven.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq, minimize


def ratio(r, F: float) -> float:
    """eps F^m for checkpoint rejection ratios r (length m - 1)."""
    r = np.asarray(r, float)
    return float(np.prod((1 + r) / (r + 1 / F)))


def traffic_per_current(r, F: float) -> float:
    """L = A/J for the series design, exact."""
    r = np.asarray(r, float)

    def branch(c):
        p = 1 / (1 + c * r)
        reach = np.concatenate([[1.0], np.cumprod(p)[:-1]])
        return 1 + reach.sum() + p.prod(), p.prod()

    tR, PR = branch(1.0)
    tW, _ = branch(F)
    return (tR + tW) / PR


def j_equal(m: int, F: float, delta: float, A: float = 1.0) -> float:
    """J of the series design with equal ratios, tuned to eps F^m = 1 + delta."""
    k = m - 1
    g = lambda lr: np.log(ratio(np.full(k, np.exp(lr)), F)) - np.log1p(delta)
    lr = brentq(g, -5.0, 60.0)
    return A / traffic_per_current(np.full(k, np.exp(lr)), F)


def j_series_opt(m: int, F: float, delta: float, A: float = 1.0) -> float:
    """J of the best series design at eps F^m = 1 + delta, free allocation."""
    k = m - 1
    target = np.log1p(delta)
    lr0 = np.full(k, np.log((m - 1) * (1 - 1 / F) / delta))
    cons = dict(type="ineq", fun=lambda lr: target - np.log(ratio(np.exp(lr), F)))
    res = minimize(lambda lr: np.log(traffic_per_current(np.exp(lr), F)), lr0,
                   method="SLSQP", constraints=[cons],
                   options=dict(ftol=1e-15, maxiter=1000))
    return A / traffic_per_current(np.exp(res.x), F)


def j_law(m: int, F: float, delta: float, A: float = 1.0) -> float:
    """Leading order: (A/4) [delta / ((m-1)(1-1/F))]^(m-1)."""
    return A / 4 * (delta / ((m - 1) * (1 - 1 / F))) ** (m - 1)
