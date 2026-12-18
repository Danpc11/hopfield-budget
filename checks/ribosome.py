"""
ribosome.py -- E. coli ribosome tRNA selection against Theorems 3 and 6.

A checkpoint where the wrong substrate is discarded at k_d^W and the right one
moves on at k_f^R, losing a fraction `loss` of right substrate, can improve the
error by discard alone at most 1 + (F - 1) loss (Theorem 3, one checkpoint),
which for small loss is 1 + k_d^W / k_f^R whatever k_d^R is. Anything above
that is forward discrimination (stalling / induced fit), Theorem 6.

Data:
  Zaher & Green, Mol Cell 39:110 (2010), doi:10.1016/j.molcel.2010.06.009,
    polymix 5 mM Mg2+, 20 C, Phe-tRNA(Phe) vs Leu-tRNA2(Leu) on UUC, wild type.
  Wohlgemuth, Pohl & Rodnina, EMBO J 29:3701 (2010), doi:10.1038/emboj.2010.229,
    polymix 37 C, Phe-tRNA(Phe) on UUC vs CUC.
Output: data/dec2026/ribosome.json.
"""
from __future__ import annotations

import json
import os


def cap(kdW, kfR):
    """Largest gain of one discard-only checkpoint (small-loss limit)."""
    return 1 + kdW / kfR


def main():
    out = {}
    # Zaher & Green 2010, wild type
    k_2c, k_2n, kgc, kgn = 0.50, 47.0, 25.0, 1.2        # codon recognition off-rate, GTPase
    kpc, kpn, Fp_n, Fp_c = 8.5, 0.71, 0.05, 0.9        # peptide bond, fraction forming peptide
    I_obs = (1 + k_2n / kgn) / (1 + k_2c / kgc)
    k7n = kpn * (1 / Fp_n - 1)                          # near-cognate rejection
    P_obs = Fp_c / Fp_n                                  # Fp_c > 0.9: a lower bound
    out["ZG_initial"] = dict(observed=I_obs, discard_cap=cap(k_2n, kgc),
                             F_discard=k_2n / k_2c, S_forward=kgc / kgn)
    out["ZG_proofreading"] = dict(observed_min=P_obs, discard_cap=cap(k7n, kpc),
                                  k7_nc=k7n, S_forward=kpc / kpn)
    # Wohlgemuth 2010, 37 C
    k5c, k5n, k7n37, pass_n = 170.0, 0.26, 7.1, 0.055
    out["W_proofreading"] = dict(observed=1 / pass_n, discard_cap=cap(k7n37, k5c),
                                 S_forward=k5c / k5n)
    for k, v in out.items():
        print(k, {a: round(b, 3) for a, b in v.items()})
    path = os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "ribosome.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
