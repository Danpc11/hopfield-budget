"""Exponent of the approach to the Hopfield limit, for m = 2, 3, 4.

Reads the wall sideways: J_max at error ratio R = eps F^m (collapse.jmax_at_ratio),
then fits log J_max against log(R - 1). The conjecture is J_max ~ (R-1)^(m-1),
i.e. eps F^m - 1 ~ J0^(1/(m-1)). Run from the repository root."""
import json, os, sys, time, warnings
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
warnings.filterwarnings("ignore")
sys.path.insert(0, os.getcwd())
import numpy as np
from multiprocessing import Pool

_P = {}
def one(t):
    from hopfield.collapse import jmax_at_ratio, pieces
    m, F, d, starts = t
    if (m, F) not in _P:
        _P[(m, F)] = pieces(m, F)
    t0 = time.time()
    r = jmax_at_ratio(m, F, 1.0 + d, starts=starts, seed=int(1e6 * d) % 9973, P=_P[(m, F)])
    print(f"m={m} F={F:g} R-1={d:.3g} J={r['J']} valid={r['n_valid']} {time.time()-t0:.0f}s", flush=True)
    return dict(m=m, F=F, d=d, J=r["J"], n_valid=r["n_valid"])

if __name__ == "__main__":
    jobs = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    ds = np.geomspace(1e-3, 1e-1, 9)
    tasks = [(m, F, float(d), {2: 16, 3: 32, 4: 48}[m]) for m in (4, 3, 2) for F in (20.0, 50.0) for d in ds]
    with Pool(jobs) as p:
        res = p.map(one, tasks, chunksize=1)
    out = "data/dec2026/exponent_law.json"
    json.dump(res, open(out, "w"), indent=1)
    for m in (2, 3, 4):
        for F in (20.0, 50.0):
            pts = [(r["d"], r["J"]) for r in res if r["m"] == m and r["F"] == F and r["J"]]
            d, J = np.array(pts).T
            s = np.polyfit(np.log(d), np.log(J), 1)[0]
            loc = np.diff(np.log(J)) / np.diff(np.log(d))
            print(f"FIT m={m} F={F:g}: J ~ (R-1)^{s:.3f}  (conjecture {m-1}),  eps F^m - 1 ~ J0^{1/s:.3f}  local slopes {np.round(loc,2).tolist()}", flush=True)
    print("ALL DONE", flush=True)
