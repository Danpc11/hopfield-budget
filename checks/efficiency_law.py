"""
efficiency_law.py -- the law of the efficiency plane, and its measurement.

Law (one checkpoint, exact): a checkpoint that discards the right substrate with
probability l (loss) and has effective discrimination F_eff = F S (discard ratio
F times stall ratio S, Theorem 6) improves the error by exactly

    G = 1 + (F_eff - 1) l,

and its right-product throughput per binding attempt is (1 - l). Eliminating l:

    throughput = k_bind (F_eff - G) / (F_eff - 1).

With k_bind <= A/4 (each binding costs at least four transitions, (C1)) this is
Theorem 2 at m = 2 with equality, and by Theorems 3 and 6 no network with the
same F_eff beats it. For k checkpoints Theorem 3 gives
G <= [1 + (F_eff - 1)(1 - h^(1/k))]^k, h the right pass probability.

Measurement: Johansson, Zhang & Ehrenberg, PNAS 2012, doi:10.1073/pnas.1116480109,
found that cognate efficiency (kcat/Km)^c of E. coli ribosomes falls on straight
lines against accuracy A when Mg2+ is varied, (kcat/Km)^c = k_a (d - A)/(d - 1),
with d = kc^c kd^nc / (kc^nc kd^c) (Zhang et al., PNAS 2015,
doi:10.1073/pnas.1506823112, Eqs. 3-4). That is the law above with
k_bind = k_a, G = A and F_eff = d = (kd^nc/kd^c) x (kc^c/kc^nc) = F x S.
This script checks the identity on random rates and on the measured ribosome
and polymerase rates, and records the d values of Johansson 2012 Table 2.
Output: data/dec2026/efficiency_law.json.
"""
from __future__ import annotations

import json
import os

import numpy as np


def checkpoint(kd_r, kd_w, kf_r, kf_w):
    """Right/wrong discard and forward rates -> (loss, gain, F, S)."""
    loss = kd_r / (kd_r + kf_r)
    pass_r, pass_w = kf_r / (kd_r + kf_r), kf_w / (kd_w + kf_w)
    return loss, pass_r / pass_w, kd_w / kd_r, kf_r / kf_w


def main():
    rng = np.random.default_rng(0)
    worst = 0.0
    for _ in range(10000):
        kd_r, kd_w, kf_r, kf_w = np.exp(rng.uniform(-8, 8, 4))
        loss, G, F, S = checkpoint(kd_r, kd_w, kf_r, kf_w)
        worst = max(worst, abs(np.log(G / (1 + (F * S - 1) * loss))))
    print(f"identity G = 1 + (F S - 1) l on 10^4 random checkpoints: max |log ratio| = {worst:.1e}")

    cases = {
        # Zaher & Green 2010 (20 C): codon-recognition off-rate vs GTPase activation
        "ribosome initial selection (Zaher & Green 2010)": (0.50, 47.0, 25.0, 1.2),
        # T7 n-0 (Dangerfield 2022): exo transfer vs extension
        "T7 exonuclease n-0 (Dangerfield 2022)": (0.023, 2.9, 400.0, 0.025),
        # Pol eps p261N C:A (Zahurancik 2014), 100 uM dNTP
        "Pol eps C:A (Zahurancik 2014)": (0.17, 2.2, 219 * 100 / 109, 0.04 * 100 / 640),
    }
    out = dict(identity_worst=worst, cases={})
    for k, v in cases.items():
        loss, G, F, S = checkpoint(*v)
        out["cases"][k] = dict(loss=loss, gain=G, F=F, S=S, F_eff=F * S,
                               law=1 + (F * S - 1) * loss, efficiency_fraction=1 - loss)
        print(f"{k}: loss {loss:.2e}, gain {G:.4g} = 1+(F S-1) l = {1+(F*S-1)*loss:.4g}; "
              f"F_eff = {F:.3g} x {S:.3g} = {F*S:.3g}")
    # Johansson 2012 Table 2: d for Lys-tRNA(Lys) misreading codons near AAA
    d = {"CAA": 15400, "UAA": 4990, "GAA": 5170, "ACA": 24900, "AUA": 10700,
         "AGA": 8800, "AAC": 3640, "AAU": 1530, "AAG (wobble)": 9.0}
    out["johansson2012_d"] = d
    # their in vivo inference: A > 0.4 d  <=>  loss l = (A-1)/(d-1) > ~0.4
    out["in_vivo_loss_min"] = 0.4
    print("Johansson 2012: in vivo A > 0.4 d means the initial-selection checkpoint rejects")
    print("  more than ~40% of cognate ternary complexes: >= 1.67 binding attempts per accepted cognate.")
    path = os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "efficiency_law.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
