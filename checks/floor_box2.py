import sys, json, warnings, os
warnings.filterwarnings("ignore")
sys.path.insert(0, os.getcwd())
from multiprocessing import Pool
from hopfield.sigp import wall_sigp
def one(a):
    m, F, J0, b, seed = a
    r = wall_sigp(m, F, J0, lo=-b, hi=b, seed=seed, iters=80)
    return (m, F, J0, b, r["eps"])
tasks = [(3, 20., J0, b, 7000 + s) for J0 in (1e-9, 1e-8, 1e-6, 1e-4) for b in (26.,) for s in range(32)]
with Pool(14) as p:
    res = p.map(one, tasks, chunksize=1)
best = {}
for m, F, J0, b, e in res:
    k = (J0, b)
    if e is not None and (k not in best or e < best[k]): best[k] = e
for (J0, b), e in sorted(best.items()):
    print(f"m=3 F=20 J0={J0:g} box=±{b:g}: eps*F^3 = {e*8000:.5f}")
json.dump([dict(m=3, F=20., J0=k[0], box=k[1], ratio=e*8000) for k, e in best.items()], open("data/dec2026/floor_box2.json", "w"), indent=1)
