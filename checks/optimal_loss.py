"""
optimal_loss.py -- the loss a proofreader should accept, when discards destroy
material and stalls cost time (THEORY.md section 13).

One checkpoint, right rates kd_R, kf_R (loss l = kd_R/(kd_R+kf_R)), discard
discrimination capped at F_max (binding energetics), stall S free. Target gain
G at the checkpoint: by the law, F S = 1 + (G-1)/l. Discard is never slower
than stall (tau_W = 1/(F kd_R + kf_R/S) falls with F at fixed F S), so F = F_max
and S = (1 + (G-1)/l)/F_max. Cost per right product, in units of one right
dwell time tau_R:
    material  c * l/(1-l)         (c = price of one discarded substrate)
    time      eta * tau_W/tau_R   (eta wrong arrivals per right one)
Minimising over l gives, for small l,
    l* = sqrt( eta (G-1) / (G F_max c) ),   S* = (1 + (G-1)/l*)/F_max.
The script checks the closed form against direct numerical minimisation and
reads off the c each measured checkpoint implies for an assumed eta.
Output: data/dec2026/optimal_loss.json
"""
from __future__ import annotations

import json
import os

import numpy as np
from scipy.optimize import minimize_scalar


def cost(l, eta, G, Fmax, c, kf=1.0):
    kd = kf * l / (1 - l)
    S = (1 + (G - 1) / l) / Fmax
    tauR, tauW = 1 / (kd + kf), 1 / (Fmax * kd + kf / S)
    return c * l / (1 - l) + eta * tauW / tauR


def closed(eta, G, Fmax, c):
    return np.sqrt(eta * (G - 1) / (G * Fmax * c))


def main():
    rng = np.random.default_rng(5)
    worst = 0.0
    for _ in range(400):
        eta, c = 10 ** rng.uniform(-6, 0), 10 ** rng.uniform(0, 3)
        G, Fmax = 10 ** rng.uniform(0.5, 3), 10 ** rng.uniform(1, 3)
        lc = closed(eta, G, Fmax, c)
        if lc > 0.05 or (1 + (G - 1) / lc) < Fmax:       # small-loss regime, stall in use
            continue
        r = minimize_scalar(lambda x: cost(10 ** x, eta, G, Fmax, c), bounds=(-12, np.log10(0.5)), method="bounded")
        worst = max(worst, abs(np.log(10 ** r.x / lc)))
    print(f"closed form l* vs numerical optimum (small-loss regime): max |log ratio| = {worst:.3f}")
    # implied discard price c for measured checkpoints, at assumed eta
    cases = {"T7 exo n-0": dict(l=5.75e-5, G=117, F=126, etas=[1e-6, 1e-5, 1e-4]),
             "Pol eps C:A": dict(l=8.45e-4, G=353, F=12.9, etas=[1e-6, 1e-5, 1e-4]),
             "ribosome initial selection (WT, in vitro)": dict(l=0.0196, G=39.4, F=94, etas=[0.1, 1.0]),
             "ribosome initial selection (in vivo, A > 0.4 d)": dict(l=0.4, G=783, F=94, etas=[0.1, 1.0])}
    out = dict(closed_form_worst_log_ratio=worst, implied_c={})
    for k, v in cases.items():
        cs = {e: e * (v["G"] - 1) / (v["G"] * v["F"] * v["l"] ** 2) for e in v["etas"]}
        out["implied_c"][k] = {str(e): float(c) for e, c in cs.items()}
        print(f"{k:48s} implied c: " + ", ".join(f"eta={e:g} -> {c:.3g}" for e, c in cs.items()))
    with open(os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "optimal_loss.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
