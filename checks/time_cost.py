"""
time_cost.py -- what stalling costs in time, and why the ribosome discards at
initial selection while polymerases stall (THEORY.md section 13).

Theorem 6: stalling costs no activity, only time. At a checkpoint the enzyme
spends tau_R = 1/(kd_R + kf_R) on a right substrate and tau_W = 1/(kd_W + kf_W)
on a wrong one. If wrong substrates arrive at eta per right one, the extra
occupancy is eta * tau_W / tau_R. Stalling (larger S, smaller kf_W) raises tau_W
towards 1/kd_W; discarding (larger kd_W) lowers it. So the time price of a
stall is weighted by how common the wrong substrate is: cheap where errors are
rare (a misinserted nucleotide, eta ~ 1e-5 to 1e-4), dear where wrong substrate
is common (near-cognate ternary complexes at the A site).

Rates as in ribosome_variants.py, polymerases.py and t7.py (sources there).
Uncertainties: Monte Carlo, normal errors as printed; 20% where none is printed.
Output: data/dec2026/time_cost.json
"""
from __future__ import annotations

import json
import os

import numpy as np

# (kd_R, kd_W, kf_R, kf_W) with sd; None -> 20 %
MACHINES = {
    "ribosome initial selection (WT, 20 C)": [(0.50, .007), (47, 2.1), (25, 1.8), (1.2, .12)],
    "ribosome initial selection (res, 20 C)": [(0.41, .008), (46, 1.9), (14, .6), (0.49, .029)],
    "T7 exo n-0 (20 C)": [(0.023, None), (2.9, .3), (400, None), (0.025, None)],
    "T7 exo n-1 (20 C)": [(0.023, None), (14.9, 1.3), (400, None), (1e-3, None)],
    "T7 exo n-3 (20 C)": [(0.023, None), (7.3, .6), (400, None), (13.2 * 0.36, None)],
    "Pol eps C:A (20 C)": [(0.17, None), (2.2, None), (219 * 100 / 109, None), (0.04 * 100 / 640, None)],
    "Pol gam T:T (37 C)": [(0.05, None), (0.4, None), (37, None), (0.1, None)],
}


def main(n=20000):
    rng = np.random.default_rng(3)
    out = {}
    for name, rows in MACHINES.items():
        kd_R, kd_W, kf_R, kf_W = (np.maximum(rng.normal(m, s if s else 0.2 * m, n), 0.02 * m) for m, s in rows)
        F, S = kd_W / kd_R, kf_R / kf_W
        l = kd_R / (kd_R + kf_R)
        G = (kf_R / (kd_R + kf_R)) / (kf_W / (kd_W + kf_W))
        ratio = (kd_R + kf_R) / (kd_W + kf_W)            # tau_W / tau_R
        share = np.log(S) / np.log(F * S)
        q = lambda x: [float(v) for v in np.percentile(x, (2.5, 50, 97.5))]
        out[name] = dict(F=q(F), S=q(S), loss=q(l), gain=q(G), stall_share=q(share), tauW_over_tauR=q(ratio),
                         eta_for_10pct_overhead=float(0.1 / np.median(ratio)))
        r = out[name]
        print(f"{name:40s} stall share {r['stall_share'][1]:.2f} [{r['stall_share'][0]:.2f},{r['stall_share'][2]:.2f}]"
              f"  tau_W/tau_R {r['tauW_over_tauR'][1]:9.3g}  eta for 10% overhead {r['eta_for_10pct_overhead']:.2g}"
              f"  gain {r['gain'][1]:.3g} [{r['gain'][0]:.3g},{r['gain'][2]:.3g}]")
    with open(os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "time_cost.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
