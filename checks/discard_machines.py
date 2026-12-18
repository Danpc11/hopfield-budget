"""
discard_machines.py -- a true discard machine (synthetase editing) and a
proofreader whose discard runs the wrong way (SARS-CoV-2 ExoN), against
Theorems 3 and 6.

1. E. coli IleRS post-transfer editing, Val vs Ile, 37 C.
   Cvetesic, Bilus & Gruic-Sovulj, JBC 2015, doi:10.1074/jbc.M115.648568:
     single-turnover deacylation, Val-tRNA 64 /s, Ile-tRNA 0.058 /s.
   Dulic, Cvetesic, Perona & Gruic-Sovulj, JBC 2010, doi:10.1074/jbc.M110.133553
   and Dulic, Perona & Gruic-Sovulj, Biochemistry 2014, doi:10.1021/bi5007699:
     transfer Ile 0.7-3.6 /s, Val 0.4 /s (no forward discrimination, S ~ 1);
     steady-state aminoacylation 0.72-1.3 /s.
   The forward step that competes with editing is release of aa-tRNA, k_f,
   not measured; it is at least the steady-state turnover. We scan
   k_f = 1.3-10 /s. With S = 1, the machine is a pure discard checkpoint.
   E. coli LeuRS, Nva vs Leu: Cvetesic, Perona & Gruic-Sovulj, JBC 2012,
   doi:10.1074/jbc.M112.372151: deacylation 310 vs 0.098 /s; transfer 64 vs 58 /s.

2. SARS-CoV-2 nsp10/nsp14 ExoN in isolation: Dangerfield, Kirmizialtin &
   Johnson, ACS Bio Med Chem Au 2022, doi:10.1021/acsbiomedchemau.2c00046:
     matched dsRNA 2.0 /s, A:A mismatch 0.046 /s, i.e. F = 1/43.
   ExoN knockout lowers fidelity 13-21x in cells (Eckerle et al., PLoS Pathog
   2010, doi:10.1371/journal.ppat.1000896). RdRp extension of a matched primer
   240-600 /s (Dangerfield et al., JBC 2026, doi:10.1016/j.jbc.2026.111457).
   With F < 1 discard cannot help at all (gain <= 1); the whole ExoN effect
   must be stalling, which sets an upper limit on mismatch extension.
Output: data/dec2026/discard_machines.json.
"""
from __future__ import annotations

import json
import math
import os


def checkpoint(x_m, x_w, e_m, e_w):
    r = x_m / e_m
    gain = (1 + x_w / e_w) / (1 + r)
    cap = 1 + (x_w / x_m - 1) * r / (1 + r)          # Theorem 3, one checkpoint, loss r/(1+r)
    return dict(r=r, F=x_w / x_m, S=e_m / e_w, gain=gain, discard_cap=cap,
                eff=math.log10(gain) / r)


def main():
    out = {}
    print("IleRS post-transfer editing (Val vs Ile), release rate k_f scanned:")
    for kf in (1.3, 3.0, 10.0):
        o = checkpoint(0.058, 64.0, kf, kf)            # S = 1: transfer/release not discriminating
        out[f"IleRS_kf{kf}"] = o
        print(f"  k_f={kf:5.1f}/s  cognate lost {o['r']/(1+o['r']):.3f}  gain {o['gain']:6.1f}  "
              f"discard cap {o['discard_cap']:6.1f}  eff {o['eff']:6.0f}")
    print("LeuRS (Nva vs Leu), k_f scanned:")
    for kf in (5.0, 20.0, 59.0):
        o = checkpoint(0.098, 310.0, kf, kf)
        out[f"LeuRS_kf{kf}"] = o
        print(f"  k_f={kf:5.1f}/s  cognate lost {o['r']/(1+o['r']):.4f}  gain {o['gain']:6.1f}  "
              f"discard cap {o['discard_cap']:6.1f}  eff {o['eff']:6.0f}")
    x_m, x_w, e_m = 2.0, 0.046, 300.0
    print("SARS-CoV-2 ExoN (isolated rates): F = %.3f" % (x_w / x_m))
    for G in (13.0, 21.0):
        e_w = x_w / (G * (1 + x_m / e_m) - 1)
        out[f"CoV_G{G:.0f}"] = dict(F=x_w / x_m, needed_mismatch_extension=e_w, S_needed=e_m / e_w,
                                    cognate_lost=x_m / (x_m + e_m))
        print(f"  observed ExoN gain {G:.0f}: mismatch extension must be <= {e_w:.1e}/s, "
              f"S >= {e_m/e_w:.1e}; matched ends excised {x_m/(x_m+e_m):.1%} of the time")
    path = os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "discard_machines.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
