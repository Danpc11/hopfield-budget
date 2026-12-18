"""
ribosome_variants.py -- three ribosomes on the efficiency plane, with uncertainties.

Zaher & Green, Mol Cell 2010 (doi:10.1016/j.molcel.2010.06.009), Table 1: E. coli
ribosomes, polymix buffer, 20 C, UUC codon; cognate Phe-tRNA(Phe) vs near-cognate
Leu-tRNA2(Leu). Wild type, error-prone rpsD(ram) and hyperaccurate rpsL(res),
measured side by side. Initial selection: discard = k-2 (ternary complex leaves
intact), forward = kGTP. Proofreading: Fp (fraction of GTP-hydrolysed complexes
that form a peptide bond).

Per checkpoint (THEORY.md section 12): loss l = kd_R/(kd_R+kf_R), gain
G = 1 + (F S - 1) l, F = kd_W/kd_R, S = kf_R/kf_W. Uncertainties: Monte Carlo
with normal errors from the table (truncated at 1% of the mean).

Also records Zhang et al. PNAS 2015 (doi:10.1073/pnas.1506823112) Table S2 as
quoted in its main text: d of Phe-tRNA initial selection from the Mg2+
trade-off lines at 37 C versus d computed from 20 C rate constants of the
Rodnina group (HiFi / LoFi): the same quantity (d = F S) measured two ways.
Output: data/dec2026/ribosome_variants.json
"""
from __future__ import annotations

import json
import os

import numpy as np

TABLE = {  # (mean, sd); k-2 and kGTP for cognate (R) and near-cognate (W); Fp
    "wild type":        dict(kdR=(0.50, 0.007), kdW=(47, 2.1), kfR=(25, 1.8), kfW=(1.2, 0.12),
                             FpR=0.9, FpW=(0.05, 0.002), kpepR=(8.5, 0.85)),
    "rpsD(ram), error-prone": dict(kdR=(0.43, 0.002), kdW=(4.0, 0.1), kfR=(31, 1.5), kfW=(3.9, 0.25),
                             FpR=0.9, FpW=(0.05, 0.004), kpepR=(7.7, 0.87)),
    "rpsL(res), hyperaccurate": dict(kdR=(0.41, 0.008), kdW=(46, 1.9), kfR=(14, 0.6), kfW=(0.49, 0.029),
                             FpR=0.9, FpW=(0.007, 0.005), kpepR=(4.8, 0.52)),
}
ZHANG_S2 = {  # codon: (d HiFi 20 C rates, d LoFi 20 C rates, d trade-off 37 C)
    "CUC": (160000, 78000, 1760), "GUC": (900000, 170000, 5020),
    "UCC": (2500000, 550000, 5900), "UUA": (340000, 38000, 1200),
    "UUG": (87000, 150000, 8200)}


def plane(kdR, kdW, kfR, kfW):
    l = kdR / (kdR + kfR)
    F, S = kdW / kdR, kfR / kfW
    G = (kfR / (kdR + kfR)) / (kfW / (kdW + kfW))
    return l, G, F, S


def main(n=20000):
    rng = np.random.default_rng(1)
    out = {}
    for name, t in TABLE.items():
        draw = {k: np.maximum(rng.normal(*t[k], n), 0.01 * t[k][0]) for k in ("kdR", "kdW", "kfR", "kfW")}
        l, G, F, S = plane(draw["kdR"], draw["kdW"], draw["kfR"], draw["kfW"])
        q = lambda x: [float(np.percentile(x, p)) for p in (2.5, 50, 97.5)]
        l0, G0, F0, S0 = plane(*(t[k][0] for k in ("kdR", "kdW", "kfR", "kfW")))
        r = dict(loss=l0, gain=G0, F=F0, S=S0, F_eff=F0 * S0,
                 stall_share=np.log(S0) / np.log(F0 * S0),
                 ci95=dict(loss=q(l), gain=q(G), F_eff=q(F * S)),
                 proofreading_gain_min=t["FpR"] / t["FpW"][0], kpep_cognate=t["kpepR"][0],
                 throughput_per_binding=1 - l0)
        out[name] = r
        print(f"{name:26s} loss {l0:.4f} gain {G0:6.1f} [{r['ci95']['gain'][0]:.1f}, {r['ci95']['gain'][2]:.1f}]"
              f"  F {F0:6.1f}  S {S0:5.1f}  F_eff {F0*S0:6.0f}  stall share {r['stall_share']:.2f}"
              f"  proofreading >= {r['proofreading_gain_min']:.0f}  kpep {t['kpepR'][0]} s-1")
    wt, ram, res = (out[k] for k in TABLE)
    print("\nram vs WT: F_eff falls %.0fx (F %.0f -> %.1f): the error-prone ribosome loses discard, not loss."
          % (wt["F_eff"] / ram["F_eff"], wt["F"], ram["F"]))
    print("res vs WT: F_eff x%.2f, loss x%.2f, initial-selection gain x%.2f, proofreading x%.0f;"
          % (res["F_eff"] / wt["F_eff"], res["loss"] / wt["loss"], res["gain"] / wt["gain"],
             res["proofreading_gain_min"] / wt["proofreading_gain_min"]))
    print("   paid in time: cognate kGTP 25 -> 14, kpep 8.5 -> 4.8 s-1 (throughput per binding %.3f -> %.3f)."
          % (wt["throughput_per_binding"], res["throughput_per_binding"]))
    print("\nZhang 2015 Table S2 (d = F S two ways):")
    for c, (hi, lo, tr) in ZHANG_S2.items():
        print(f"  {c}: rates 20 C {hi:>9,} / {lo:>7,}   trade-off 37 C {tr:>6,}   ratio {hi/tr:5.0f}x")
    out["zhang2015_S2"] = ZHANG_S2
    with open(os.path.join(os.path.dirname(__file__), "..", "data", "dec2026", "ribosome_variants.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
