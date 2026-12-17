"""Locate the stage-shedding transition: smallest R where J_num exceeds the series design. Repo root."""
import numpy as np, os, sys, json, warnings
warnings.filterwarnings("ignore"); sys.path.insert(0, os.getcwd())
from multiprocessing import Pool
def one(a):
    m, F, R = a
    from hopfield.collapse import jmax_at_ratio, pieces
    from hopfield.series import j_series_opt
    jn = jmax_at_ratio(m, F, R, starts=24 if m == 3 else 16)["J"]
    js = j_series_opt(m, F, R - 1)
    return dict(m=m, F=F, R=R, J_num=jn, J_series=js, gap=jn / js - 1)
if __name__ == "__main__":
    tasks = [(3, F, float(R)) for F in (20., 50.) for R in np.linspace(7.25, 7.95, 15)]
    tasks += [(4, 20., float(R)) for R in np.linspace(13.5, 19.7, 8)]
    with Pool(20) as p:
        res = p.map(one, tasks, chunksize=1)
    json.dump(res, open("data/dec2026/shedding_point_fine.json", "w"), indent=1)
    for r in res:
        print(f"m={r['m']} F={r['F']:g} R={r['R']:8.3f} J_num={r['J_num']:.6g} J_series={r['J_series']:.6g} gap={r['gap']:+.2e}", flush=True)
