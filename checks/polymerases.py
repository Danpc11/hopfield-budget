"""
polymerases.py -- which proofreading polymerase buys the most fidelity per correct
nucleotide it throws away (Theorems 3 and 6, THEORY.md section 11).

At the terminal checkpoint, with matched/mismatched exonuclease rates x_m, x_w and
matched/mismatched extension rates e_m, e_w:
  r    = x_m / e_m                 correct product lost per checkpoint
  F    = x_w / x_m                 discrimination by discard
  S    = e_m / e_w                 discrimination by stalling
  gain = (1 + x_w/e_w) / (1 + r)   error reduction by proofreading
  cap  = 1 + x_w / e_m             most that discard alone could give (Theorem 3)
  eff  = log10(gain) / r           orders of fidelity per correct nucleotide lost

For a single checkpoint every enzyme sits on the Theorem 3 frontier for its own
F_eff = F S, so `eff` ranks enzymes by how large an F_eff they build and how
little they discard.

Sources (rates as printed; temperature in brackets):
  T7      Dangerfield, Kirmizialtin & Johnson, JBC 2022, doi:10.1016/j.jbc.2022.101627 [20 C]
  Pol eps Zahurancik, Klein & Suo, NAR 2014, doi:10.1093/nar/gku1184, p261N, 100 uM dNTP [20 C]
  Pol eps holoenzyme exo: Zahurancik & Suo, DNA Repair 2015, doi:10.1016/j.dnarep.2015.01.008 [20 C]
  Pol gam Johnson & Johnson, JBC 2001, doi:10.1074/jbc.M106046200 (abstract) and the
          T:T row of Zahurancik et al. 2014 Table 4 [37 C]
Output: data/dec2026/polymerases.json.
"""
from __future__ import annotations

import json
import math
import os


def mm(kp, Kd, c=100.0):
    return kp * c / (Kd + c)


ENZYMES = {
    "T7 (n-0)":            dict(x_m=0.023, x_w=2.9,  e_m=400.0,          e_w=0.025),
    "Pol eps p261N, C:A":  dict(x_m=0.17,  x_w=2.2,  e_m=mm(219, 9),     e_w=mm(4.0e-2, 540)),
    "Pol eps p261N, C:T":  dict(x_m=0.17,  x_w=2.9,  e_m=mm(219, 9),     e_w=mm(4.3e-2, 1600)),
    "Pol eps p261N, C:C":  dict(x_m=0.17,  x_w=3.0,  e_m=mm(219, 9),     e_w=2.6e-6 * 100),
    # holoenzyme: exo rates measured; extension rates borrowed from p261N (assumption)
    "Pol eps holo, C:A*":  dict(x_m=0.018, x_w=0.19, e_m=mm(219, 9),     e_w=mm(4.0e-2, 540)),
    "Pol gam, T:T":        dict(x_m=0.05,  x_w=0.4,  e_m=37.0,           e_w=0.1),
}
EXTRA = {"Pol gam, with nucleotides (abstract)": dict(gain=200.0, r=0.05 / 37)}
# RB69 (Xia et al., J Mol Biol 2011, doi:10.1016/j.jmb.2010.12.033, 25 C, wt, Tables 1, 3, 4):
# matched excision not available, so only the gain and the discard cap 1 + x_w/e_m.
PARTIAL = {"RB69, T:G (HS1B)": dict(x_w=32.0, e_m=mm(200, 70), e_w=5.9e-4 * 100),
           "RB69, A:C (HS2B)": dict(x_w=37.0, e_m=mm(160, 66), e_w=7e-4 * 100)}


def metrics(x_m, x_w, e_m, e_w):
    r = x_m / e_m
    gain = (1 + x_w / e_w) / (1 + r)
    F, S = x_w / x_m, e_m / e_w
    return dict(r=r, F=F, S=S, stall_share=math.log(S) / math.log(F * S),
                gain=gain, cap=1 + x_w / e_m, eff=math.log10(gain) / r, speed=e_m)


def main():
    out = {k: metrics(**v) for k, v in ENZYMES.items()}
    for k, v in EXTRA.items():
        out[k] = dict(r=v["r"], gain=v["gain"], eff=math.log10(v["gain"]) / v["r"])
    for k, v in PARTIAL.items():
        out[k] = dict(gain=1 + v["x_w"] / v["e_w"], cap=1 + v["x_w"] / v["e_m"],
                      S=v["e_m"] / v["e_w"], speed=v["e_m"], partial=True)
    print(f"{'enzyme':38} {'speed':>6} {'lost r':>8} {'F':>6} {'S':>8} {'stall':>5} "
          f"{'gain':>7} {'cap':>6} {'eff':>8}")
    for k, v in sorted(out.items(), key=lambda kv: -kv[1].get("eff", 0)):
        if v.get("partial"):
            print(f"{k:38} {v['speed']:6.0f} {'?':>8} {'?':>6} {v['S']:8.2g} {'?':>5} {v['gain']:7.3g} {v['cap']:6.3f} {'?':>8}")
        elif "F" in v:
            print(f"{k:38} {v['speed']:6.0f} {v['r']:8.1e} {v['F']:6.0f} {v['S']:8.2g} "
                  f"{v['stall_share']:5.2f} {v['gain']:7.3g} {v['cap']:6.3f} {v['eff']:8.2g}")
        else:
            print(f"{k:38} {'':6} {v['r']:8.1e} {'':6} {'':8} {'':5} {v['gain']:7.3g} {'':6} {v['eff']:8.2g}")
    path = os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "polymerases.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
