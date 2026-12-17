"""Onset of stage shedding by continuation: start shed at large R, walk R down with
warm starts, stop when the gap to the series design closes. Repo root."""
import numpy as np, os, sys, json, warnings
warnings.filterwarnings("ignore"); sys.path.insert(0, os.getcwd())
from multiprocessing import Pool
def walk(a):
    m, F, R_hi, R_lo, n = a
    from hopfield.collapse import jmax_at_ratio, pieces
    from hopfield.series import j_series_opt
    P = pieces(m, F)
    Rs = np.geomspace(R_hi, R_lo, n)
    out, x = [], None
    for R in Rs:
        r = jmax_at_ratio(m, F, float(R), starts=16 if x is None else 4, seed=int(R * 1000), P=P,
                          x0s=[x] if x is not None else None)
        if r["J"] is None:
            continue
        js = j_series_opt(m, F, R - 1)
        x = r["x"]
        out.append(dict(m=m, F=F, R=float(R), J_num=r["J"], J_series=js, gap=r["J"] / js - 1))
    return out
if __name__ == "__main__":
    tasks = [(3, 20., 12., 5., 60), (3, 50., 12., 5., 60), (4, 20., 25., 8., 50), (4, 50., 25., 8., 50)]
    with Pool(4) as p:
        res = sum(p.map(walk, tasks), [])
    json.dump(res, open("data/dec2026/shedding_onset.json", "w"), indent=1)
    for key in sorted({(r["m"], r["F"]) for r in res}):
        rows = sorted([r for r in res if (r["m"], r["F"]) == key], key=lambda r: r["R"])
        on = [r for r in rows if r["gap"] > 1e-7]
        R_on = min(r["R"] for r in on) if on else None
        below = [r["R"] for r in rows if r["gap"] <= 1e-7 and (R_on is None or r["R"] < R_on)]
        print(f"m={key[0]} F={key[1]:g}: shed for R >= {R_on:.3f}; series exact up to {max(below) if below else float('nan'):.3f}", flush=True)
        for r in rows[::6]:
            print(f"    R={r['R']:.3f} gap={r['gap']:+.2e}")
