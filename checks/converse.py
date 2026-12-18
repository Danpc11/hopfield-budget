"""
converse.py -- numerical audit of the converse proof (THEORY.md, section 10).

Every statement below is PROVEN in THEORY.md; this script only tries to break
them, adversarially (Nelder-Mead on the worst case from many random starts), on
chains and on the complete template with arbitrary rates.

  (P)   product inequality      h <= prod_i (1 - a_i),  a_i = -dlog h / dlog y_i
  (T1)  quantitative Hopfield   eps F^m >= (1 - c zeta^(1/(m-1)))^-(m-1) * exp(c b)
  (T2)  converse, released J    J_rel / traffic <= G(R) / 4
  (T3)  in terms of h           eps F^m >= (1 - c h^(1/(m-1)))^-(m-1), h = P(reach m)
  (T4)  last checkpoint         theta/s at m-1 <= F (R-1)/(F-R)   (R < F)
  (T5)  converse, net J         J / traffic <= G(R)/4 [1 + (ln R / c) F (R-1)/(F-R)]
  (EQ)  the series design with equal ratios attains (P), (T1) with equality

A positive "worst" means a counterexample. Output: data/dec2026/converse.json.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hopfield import series  # noqa: E402

BOX = 8.0


# ---------------------------------------------------------------- chains (P)
def chain(y, n, neutral):
    x = BOX * np.tanh(y)
    K = np.zeros((n, n)); k = 0
    for i in range(n):
        for j in range(n):
            if i != j:
                K[i, j] = np.exp(x[k]); k += 1
    b = np.exp(x[k:k + n]); d = np.exp(x[k + n:k + 2 * n])
    g = np.exp(x[k + 2 * n:k + 3 * n]) * neutral
    return K, b, d, g


def hit_and_elasticities(K, b, d, g, x0=0):
    q = K.sum(1) + b + d + g
    G = np.linalg.inv(np.eye(len(b)) - K / q[:, None])
    h = G @ (b / q)
    s = d / q
    a = s * G[x0] * h / h[x0]          # -dlog h(x0) / dlog(kill rate at i)
    return h[x0], a


def worst_P(n, neutral, starts, seed):
    rng = np.random.default_rng(seed)

    def v(y):
        h, a = hit_and_elasticities(*chain(y, n, neutral))
        return np.log(h) - np.sum(np.log1p(-np.minimum(a, 1 - 1e-300)))
    nv = n * (n - 1) + 3 * n
    best = -np.inf
    for _ in range(starts):
        r = minimize(lambda y: -v(y), rng.normal(0, 1.5, nv), method="Nelder-Mead",
                     options=dict(maxiter=20000, maxfev=20000, xatol=1e-11,
                                  fatol=1e-15, adaptive=True))
        best = max(best, -r.fun)
    return best


# ------------------------------------------------------ complete template
def stat(K):
    Q = K - np.diag(K.sum(1))
    mu = np.linalg.solve(Q[1:, 1:].T, -Q[0, 1:])
    return np.concatenate([[1.0], mu])


def template(y, m):
    x = BOX * np.tanh(y)
    K = np.zeros((m + 1, m + 1)); t = 0
    for i in range(m + 1):
        for j in range(m + 1):
            if i != j:
                K[i, j] = np.exp(x[t]); t += 1
    return K


def observables(K, m, F):
    KW = K.copy(); KW[1:, 0] *= F
    nR, nW = stat(K), stat(KW)
    k0 = K[0].sum()
    R = nW[m] / nR[m] * F ** m
    zeta = nR[m] * K[m, 0] / k0                       # release per binding
    P = K / K.sum(1, keepdims=True); S = list(range(1, m))
    hS = (np.linalg.solve(np.eye(m - 1) - P[np.ix_(S, S)], P[S, m])
          if S else np.zeros(0))
    h = P[0, m] + (P[0, S] @ hS if S else 0.0)        # reach m per binding
    b = 1 - zeta / h
    Jrel = nR[m] * K[m, 0]
    J = nR[m - 1] * K[m - 1, m] - nR[m] * K[m, m - 1]
    traffic = (nR * K.sum(1)).sum() + (nW * KW.sum(1)).sum()
    q = K[m - 1].sum()
    s_last, th_last = K[m - 1, 0] / q, K[m - 1, m] / q    # per-visit discard, crossing
    return dict(R=R, zeta=zeta, h=h, b=b, Jrel=Jrel, J=J, traffic=traffic, k0=k0,
                s_last=s_last, th_last=th_last)


def G(R, m, F):
    c = 1 - 1 / F
    return ((1 - R ** (-1 / (m - 1))) / c) ** (m - 1)


def worst_template(m, F, which, starts, seed):
    rng = np.random.default_rng(seed)
    c = 1 - 1 / F

    def v(y):
        o = observables(template(y, m), m, F)
        if not np.isfinite(o["R"]) or o["R"] < 1 - 1e-9:
            return -1e3
        if which == "T1":
            rhs = -(m - 1) * np.log(1 - c * o["zeta"] ** (1 / (m - 1))) + c * o["b"]
            return rhs - np.log(o["R"])
        if which == "T3":            # quantitative Hopfield in terms of h
            return -(m - 1) * np.log(1 - c * o["h"] ** (1 / (m - 1))) - np.log(o["R"])
        if which == "T4":            # crossing odds at the last checkpoint
            if o["R"] >= F / 2:          # steer into the region where it applies
                return -50 - np.log(o["R"] / (F / 2))
            return np.log(o["th_last"] / o["s_last"]) \
                - np.log(F * (o["R"] - 1) / (F - o["R"]) + 1e-300)
        if which == "T5":            # converse for the productive-edge current
            if o["R"] >= F / 2:
                return -50 - np.log(o["R"] / (F / 2))
            R = max(o["R"], 1 + 1e-15)
            corr = 1 + np.log(R) / c * F * (R - 1) / (F - R)
            return np.log(max(o["J"], 1e-300) / o["traffic"]) - np.log(G(R, m, F) / 4 * corr)
        if which == "T2":
            return np.log(max(o["Jrel"], 1e-300) / o["traffic"]) \
                - np.log(G(max(o["R"], 1 + 1e-15), m, F) / 4)
    nv = (m + 1) * m
    best = -np.inf
    for _ in range(starts):
        r = minimize(lambda y: -v(y), rng.normal(0, 1.5, nv), method="Nelder-Mead",
                     options=dict(maxiter=20000, maxfev=20000, xatol=1e-11,
                                  fatol=1e-15, adaptive=True))
        best = max(best, -r.fun)
    return best


def series_equality(m, F, r):
    """Series design with equal ratios r: T1 must hold with equality."""
    R = series.ratio(np.full(m - 1, r), F)
    zeta = (1 / (1 + r)) ** (m - 1)
    c = 1 - 1 / F
    return float(np.log(R) + (m - 1) * np.log(1 - c * zeta ** (1 / (m - 1))))


def main():
    starts = int(os.environ.get("STARTS", "8"))
    out = dict(P={}, T1={}, T2={}, T3={}, T4={}, T5={}, EQ={})
    for n in (2, 3, 4, 5):
        for nu in (0.0, 1.0):
            w = worst_P(n, nu, starts, seed=n)
            out["P"][f"n={n},neutral={int(nu)}"] = w
            print(f"(P)  n={n} neutral={int(nu)}  worst log(h/prod) = {w:+.2e}", flush=True)
    for m in (2, 3, 4):
        for F in (20.0, 1000.0):
            for which in ("T1", "T2", "T3", "T4", "T5"):
                w = worst_template(m, F, which, starts, seed=m)
                out[which][f"m={m},F={F:g}"] = w
                print(f"({which}) m={m} F={F:g}  worst = {w:+.2e}", flush=True)
    for m in (2, 3, 4, 5):
        for F in (20.0, 50.0):
            for r in (0.1, 10.0, 1e3):
                out["EQ"][f"m={m},F={F:g},r={r:g}"] = series_equality(m, F, r)
    print("(EQ) series, max |log ratio| =",
          max(abs(v) for v in out["EQ"].values()))
    path = os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "converse.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", os.path.normpath(path))


if __name__ == "__main__":
    main()
