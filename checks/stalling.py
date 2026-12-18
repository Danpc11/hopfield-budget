"""
stalling.py -- audit of Theorem 6 (THEORY.md, section 11): stalling is free in activity.

A machine that, besides discarding wrong intermediates F times faster, also
STALLS them (every move of a wrong bound intermediate i other than the discard,
and the product step out of m, slowed by S_i >= 1) has exactly the error, the
productive current and the traffic of the discard-only machine with
state-dependent discrimination F_i = F S_i. Raising any F_i only shortens wrong
excursions, so every converse bound holds with F_eff = F max_i S_i.

  (EQ)  uniform S: stalled machine == discard-only machine with F' = F S (exact)
  (EQh) per-state S_i: stalled machine == discard-only machine with F_i = F S_i
  (MON) eps and W traffic fall as any F_i rises (pathwise coupling)
  (T2h) J_rel / traffic <= G(R)/4 with F_max = max F_i and R = eps F_max^m
  (T3h) eps F_max^m >= (1 - c h^(1/(m-1)))^-(m-1),  c = 1 - 1/F_max

A positive "worst" is a counterexample. Output: data/dec2026/stalling.json.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(__file__))
import converse as cv  # noqa: E402

BOX = 8.0


def rates(y, m):
    K = np.zeros((m + 1, m + 1)); x = BOX * np.tanh(y); t = 0
    for i in range(m + 1):
        for j in range(m + 1):
            if i != j:
                K[i, j] = np.exp(x[t]); t += 1
    return K


def stalled(K, m, F, S):
    """S: array of length m (stall of bound states 1..m). Returns eps, J, traffic."""
    KW = K.copy(); KW[1:, 1:] /= np.asarray(S)[:, None]; KW[1:, 0] *= F
    nR, nW = cv.stat(K), cv.stat(KW)
    eps = nW[m] / S[-1] / nR[m]                     # product step out of m stalled too
    J = nR[m - 1] * K[m - 1, m] - nR[m] * K[m, m - 1]
    traffic = (nR * K.sum(1)).sum() + (nW * KW.sum(1)).sum()
    return eps, J, traffic


def discard_only(K, m, Fi):
    KW = K.copy(); KW[1:, 0] *= Fi
    nR, nW = cv.stat(K), cv.stat(KW)
    eps = nW[m] / nR[m]
    J = nR[m - 1] * K[m - 1, m] - nR[m] * K[m, m - 1]
    Jrel = nR[m] * K[m, 0]
    traffic = (nR * K.sum(1)).sum() + (nW * KW.sum(1)).sum()
    P = K / K.sum(1, keepdims=True); Sx = list(range(1, m))
    hS = (np.linalg.solve(np.eye(m - 1) - P[np.ix_(Sx, Sx)], P[Sx, m]) if Sx else np.zeros(0))
    h = P[0, m] + (P[0, Sx] @ hS if Sx else 0.0)
    return eps, J, traffic, Jrel, h


def equivalence(n, seed):
    rng = np.random.default_rng(seed); worst = worst_h = worst_mon = 0.0
    for _ in range(n):
        m = int(rng.integers(2, 6)); F = np.exp(rng.uniform(0.5, 7))
        K = np.exp(rng.normal(0, 3, (m + 1, m + 1))); np.fill_diagonal(K, 0)
        S = np.full(m, np.exp(rng.uniform(0, 8)))
        a = stalled(K, m, F, S); b = discard_only(K, m, F * S[0])
        worst = max(worst, *(abs(np.log(x / y)) for x, y in zip(a, b[:3])))
        S = np.exp(rng.uniform(0, 8, m))
        a = stalled(K, m, F, S); b = discard_only(K, m, F * S)
        worst_h = max(worst_h, *(abs(np.log(x / y)) for x, y in zip(a, b[:3])))
        Fi = np.exp(rng.uniform(0.5, 7, m)); k = rng.integers(m); Fj = Fi.copy(); Fj[k] *= 1 + rng.uniform(0, 5)
        lo, hi = discard_only(K, m, Fi), discard_only(K, m, Fj)
        worst_mon = max(worst_mon, np.log(hi[0] / lo[0]), np.log(hi[2] / lo[2]))
    return worst, worst_h, worst_mon


def worst_bound(m, which, starts, seed):
    rng = np.random.default_rng(seed); best = -np.inf
    n = m * (m + 1)

    def viol(y):
        K = rates(y[:n], m); Fi = 2 * np.exp(3 * (1 + np.tanh(y[n:])))
        eps, J, traffic, Jrel, h = discard_only(K, m, Fi)
        F = Fi.max(); c = 1 - 1 / F; R = eps * F ** m
        if which == "T3h":
            return -(m - 1) * np.log(1 - c * h ** (1 / (m - 1))) - np.log(R)
        return np.log(Jrel / traffic / (cv.G(R, m, F) / 4)) if R > 1 else -50.0

    for _ in range(starts):
        r = minimize(lambda y: -viol(y), rng.normal(0, 1, n + m), method="Nelder-Mead",
                     options=dict(maxiter=20000, xatol=1e-10, fatol=1e-14))
        best = max(best, -r.fun)
    return float(best)


def main():
    eq, eqh, mon = equivalence(2000, 1)
    out = dict(EQ=eq, EQh=eqh, MON=mon)
    print(f"EQ  max |log ratio| = {eq:.1e}\nEQh max |log ratio| = {eqh:.1e}\nMON max log increase = {mon:.1e}")
    for m in (2, 3, 4):
        for w in ("T2h", "T3h"):
            out[f"{w}_m{m}"] = v = worst_bound(m, w, 12, m)
            print(f"{w} m={m}: worst {v:+.1e}")
    path = os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "stalling.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
