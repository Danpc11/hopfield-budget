"""Where the series design stops being optimal (stage shedding). Run from the repo root."""
import numpy as np, os, sys, json, warnings
warnings.filterwarnings("ignore"); sys.path.insert(0, os.getcwd())
from multiprocessing import Pool
def one(a):
    m, F, R = a
    from hopfield.collapse import jmax_at_ratio
    from hopfield.series import j_series_opt
    jn = jmax_at_ratio(m, F, R, starts=24 if m == 3 else 12)["J"]
    try:
        js = j_series_opt(m, F, R - 1)
    except Exception:
        js = None
    return dict(m=m, F=F, R=R, J_num=jn, J_series=js)
if __name__ == "__main__":
    tasks = [(m, 20., float(R)) for m in (2, 3) for R in np.geomspace(1.2, 400 if m == 3 else 19.9, 14)]
    with Pool(12) as p:
        res = p.map(one, tasks, chunksize=1)
    json.dump(res, open("data/dec2026/shedding.json", "w"), indent=1)
    for r in res:
        js = r["J_series"]
        rat = r["J_num"] / js if js else float("nan")
        print(f"m={r['m']} R={r['R']:8.3f}  J_num={r['J_num']:.5g}  J_series={js}  ratio={rat:.4f}")
