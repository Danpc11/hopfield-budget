"""
rnap.py -- RNA polymerase proofreading on the efficiency plane (THEORY.md section 14).

Yeast RNA polymerase III, Alic et al., PNAS 2007, doi:10.1073/pnas.0704116104
(Table 1; 25 C): extension past a mismatch k3 = 9.4e-4 s-1 at 600 uM GTP,
about 1e5-fold slower than after a correct pair (their statement); intrinsic
cleavage of a matched end k4 = 0.10 s-1 and of a mismatched end k5 = 0.83 s-1
(estimated for 25 C; 8x the matched rate at 16 C). Their proofreading gain
k5/k3 ~ 0.9e3. Matched extension at 600 uM GTP is taken as 1e5 * k3 (from the
stated ratio), an assumption; it sets the loss and the discard cap.

E. coli RNAP, Esyunina et al., NAR 2016, doi:10.1093/nar/gkv1521 (Table 1; 37 C,
no NTP): intrinsic cleavage rA.dT (matched) 0.012 min-1 vs rA.dG 0.39 min-1
(F = 33) and rC.dT 0.014 min-1 (F ~ 1); GreA raises rA.dG cleavage to 890 min-1.
No mismatch-extension rate available, so only F is placed.
Output: data/dec2026/rnap.json
"""
from __future__ import annotations

import json
import math
import os


def metrics(x_m, x_w, e_m, e_w):
    r = x_m / e_m
    F, S = x_w / x_m, e_m / e_w
    gain = (1 + x_w / e_w) / (1 + r)
    return dict(loss=r / (1 + r), F=F, S=S, F_eff=F * S, gain=gain, cap=1 + x_w / e_m,
                stall_share=math.log(S) / math.log(F * S), efficiency=math.log10(gain) / r,
                tauW_over_tauR=(x_m + e_m) / (x_w + e_w))


def main():
    k3, k4, k5 = 9.4e-4, 0.10, 0.83
    pol3 = metrics(k4, k5, 1e5 * k3, k3)
    print("Pol III (yeast, 25 C): " + ", ".join(f"{k} {v:.3g}" for k, v in pol3.items()))
    ecoli = dict(F_rAdG=0.39 / 0.012, F_rCdT=0.014 / 0.012, GreA_boost=890 / 0.39)
    print("E. coli intrinsic cleavage: F(rA.dG) %.0f, F(rC.dT) %.1f; GreA boost %.0fx" % tuple(ecoli.values()))
    with open(os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "rnap.json"), "w") as f:
        json.dump(dict(pol3=pol3, ecoli=ecoli), f, indent=1)


if __name__ == "__main__":
    main()
