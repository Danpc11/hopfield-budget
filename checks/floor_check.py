import sys, json, warnings, os
warnings.filterwarnings("ignore")
sys.path.insert(0, os.getcwd())
from multiprocessing import Pool
from hopfield.sigp import wall_sigp
def one(a):
    m, F, J0, lo, hi, seed = a
    r = wall_sigp(m, F, J0, lo=lo, hi=hi, seed=seed, iters=60)
    return (m, F, J0, lo, hi, seed, r["eps"])
tasks = []
for (m, F, lo, hi) in [(3, 20., -9., 9.), (3, 20., -14., 14.), (3, 50., -9., 9.), (3, 50., -14., 14.), (2, 20., -9., 9.), (2, 20., -14., 14.)]:
    for s in range(48):
        tasks.append((m, F, 1e-5, lo, hi, 5000 + s))
with Pool(12) as p:
    res = p.map(one, tasks, chunksize=1)
best = {}
for m, F, J0, lo, hi, s, e in res:
    k = (m, F, lo, hi)
    if e is not None and (k not in best or e < best[k]): best[k] = e
for k, e in sorted(best.items()):
    m, F, lo, hi = k
    print(f"m={m} F={F:g} box=[{lo:g},{hi:g}] J0=1e-5  eps*F^m = {e*F**m:.5f}   1+1.5/F = {1+1.5/F:.5f}")
json.dump([dict(m=k[0], F=k[1], lo=k[2], hi=k[3], ratio=e*k[1]**k[0]) for k, e in best.items()], open("data/dec2026/floor_check.json", "w"), indent=1)
