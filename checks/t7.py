"""
t7.py -- T7 DNA polymerase exonuclease proofreading against Theorems 3 and 6.

Data: Dangerfield, Kirmizialtin & Johnson, J Biol Chem 298:101627 (2022),
doi:10.1016/j.jbc.2022.101627, 20 C, 12.5 mM Mg2+:
  Table 3  matched primer, pol -> exo transfer k3 = 0.023 /s
  Table 4  k3 of a mismatch buried at n-0 .. n-10
  Table 5  extension k_pol of the buried mismatch (400 /s locked for normal DNA)
  text     extension of a terminal mismatch: kcat 0.025 /s (their ref 17);
           ~200x from terminal excision and >= 50x from buried mismatches.

Per checkpoint i (a position at which the mismatch is still "seen"):
  F_i = k3(mismatch) / k3(matched)          discrimination by discard
  S_i = k_ext(matched) / k_ext(mismatch)     discrimination by stalling
  r   = k3(matched) / k_ext(matched)         correct product lost per checkpoint

Theorem 3 bounds the error gain of discard alone given the correct loss;
Theorem 6 says stalling enters as F_i S_i at no cost in activity.
Output: data/dec2026/t7.json.
"""
from __future__ import annotations

import json
import os

import numpy as np

K3_MATCHED = 0.023
K_EXT = 400.0
# position: (k3 of the mismatch, extension rate of the mismatch); None = only a bound
DATA = {"n-0": (2.9, 0.025), "n-1": (14.9, 1e-3), "n-2": (31.0, 1e-3), "n-3": (7.3, 13.2 * 0.36)}
OBSERVED_GAIN = 200 * 50          # paper's estimate, a lower bound


def max_gain(F, loss, k):
    """Theorem 3 inverted: largest error gain of k discard-only checkpoints
    that lose a total fraction `loss` of correct product, discrimination F."""
    c = 1 - 1 / F; h = 1 - loss
    return float((F * (1 - c * h ** (1 / k))) ** k)


def main():
    r = K3_MATCHED / K_EXT
    rows = {}
    print(f"correct product lost per checkpoint r = {r:.2e}\n")
    print(f"{'pos':5} {'F_i':>7} {'S_i':>9} {'stall share':>11} {'excised (mismatch)':>19}")
    for p, (k3, kext) in DATA.items():
        F, S = k3 / K3_MATCHED, K_EXT / kext
        exc = k3 / (k3 + kext)
        rows[p] = dict(F=F, S=S, stall_share=np.log(S) / np.log(F * S), excised=exc)
        bound = ">=" if kext == 1e-3 else "  "
        print(f"{p:5} {F:7.0f} {bound}{S:8.3g} {rows[p]['stall_share']:11.2f} {exc:19.4f}")
    k = 3; loss = 1 - (1 / (1 + r)) ** k
    Fd = max(v["F"] for v in rows.values())
    g_discard = max_gain(Fd, loss, k)
    Fe = min(rows[p]["F"] * rows[p]["S"] for p in ("n-0", "n-1", "n-2"))
    g_eff = max_gain(Fe, loss, k)
    print(f"\n3 checkpoints, correct lost {loss:.1e}:")
    print(f"  discard alone (F_max = {Fd:.0f}):      gain <= {g_discard:.3f}")
    print(f"  with stalling (F_eff >= {Fe:.2g}): gain <= {g_eff:.3g}")
    print(f"  observed (paper):                  gain ~ {OBSERVED_GAIN:.0e}")
    print("  minimum correct loss for the observed gain, discard alone (F_max):",
          f"{1 - ((1 - OBSERVED_GAIN ** (1 / k) / Fd) / (1 - 1 / Fd)) ** k:.3f}")
    # time cost of stalling: mismatches per nucleotide ~1e-5 (pol site), each held ~1/k3 at n-0
    t_stall = 1e-5 * (1 / DATA["n-0"][0]) * 300
    print(f"  time stalled on mismatches, fraction of a 300 nt/s run: ~{t_stall:.0e}")
    out = dict(r=r, rows=rows, loss=loss, gain_discard=g_discard, F_eff=Fe, gain_eff=g_eff,
               observed=OBSERVED_GAIN, time_stalled=t_stall)
    path = os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "t7.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
