"""Exponent of J/A near the error floor for chains and for networks with parallel routes.

    python checks/topology_exponents.py        writes data/manuscript/topology_exponents.json

Model of the Letter: a right and a wrong branch share the free state 0; the wrong branch is the
right branch with every return to 0 multiplied by F. Error = ratio of terminal occupancies,
J = net flux into the terminal state of the right branch, A = sum of all one-way fluxes.
For each network J/A is maximised over all rates at fixed error eps = (1 + delta) F^-D by SLSQP
from random starts (seeded), and the exponent is the slope of ln(J/A) on ln(delta).
"""
import json, os
import numpy as np
from scipy.optimize import minimize
np.seterr(all="ignore")

def observables(n, edges, x, F, T):
    out = []
    for wrong in (False, True):
        Q = np.zeros((n + 1, n + 1))
        for (i, j, disc), lx in zip(edges, x):
            Q[i, j] += np.exp(lx) * (F if (wrong and disc) else 1.0)
        G = Q - np.diag(Q.sum(1))
        pi = np.concatenate([[1.0], np.linalg.solve(G[1:, 1:].T, -G[0, 1:])])   # pi_0 = 1 in both branches
        flux = pi[:, None] * Q
        out.append((pi, flux.sum(), flux[:, T].sum() - flux[T, 1:].sum()))
    (piR, tR, JR), (piW, tW, _) = out
    return piW[T] / piR[T], JR / (tR + tW)

def jmax(n, edges, F, T, D, delta, starts=30, seed=0):
    rng = np.random.default_rng(seed)
    target = np.log1p(delta) - D * np.log(F)
    f = lambda x: -np.log(max(observables(n, edges, x, F, T)[1], 1e-300))
    c = lambda x: target - np.log(observables(n, edges, x, F, T)[0])
    best = -np.inf
    for _ in range(starts):
        try:
            r = minimize(f, rng.uniform(-4, 8, len(edges)), method="SLSQP", constraints=[dict(type="ineq", fun=c)],
                         bounds=[(-30, 30)] * len(edges), options=dict(maxiter=3000, ftol=1e-13))
        except Exception:
            continue
        if np.isfinite(r.fun) and c(r.x) >= -1e-8:
            best = max(best, -r.fun)
    return float(np.exp(best)) if np.isfinite(best) else None

def chain(k):
    e = [(0, 1, False)]
    for s in range(1, k + 1):
        e += [(s, s + 1, False), (s, 0, True)]
    return dict(n=k + 1, edges=e + [(k + 1, 0, True)], T=k + 1)

TOPOS = {
 "chain, 1 checkpoint": dict(**chain(1), D=2, n_disc=1, depth=1),
 "chain, 2 checkpoints": dict(**chain(2), D=3, n_disc=2, depth=2),
 "chain, 3 checkpoints": dict(**chain(3), D=4, n_disc=3, depth=3),
 "fork, 2 parallel checkpoints": dict(n=3, T=3, D=2, n_disc=2, depth=1,
     edges=[(0,1,False),(0,2,False),(1,3,False),(2,3,False),(1,0,True),(2,0,True),(3,0,True)]),
 "diamond, 3 checkpoints, 2 in series": dict(n=4, T=4, D=3, n_disc=3, depth=2,
     edges=[(0,1,False),(1,2,False),(1,3,False),(2,4,False),(3,4,False),(1,0,True),(2,0,True),(3,0,True),(4,0,True)]),
}

if __name__ == "__main__":
    F, deltas, res = 20.0, np.geomspace(1e-3, 1e-2, 4), {}
    for name, t in TOPOS.items():
        J = [jmax(t["n"], t["edges"], F, t["T"], t["D"], d, seed=int(d * 1e6)) for d in deltas]
        slope = float(np.polyfit(np.log(deltas), np.log(J), 1)[0])
        res[name] = dict(floor_exponent=t["D"], n_discriminating_discards=t["n_disc"], series_depth=t["depth"],
                         fitted_exponent=slope, J_over_A=J, deltas=deltas.tolist())
        print("%-38s floor F^-%d  discards %d  depth %d  exponent %.4f" % (name, t["D"], t["n_disc"], t["depth"], slope))
    json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "manuscript", "topology_exponents.json"), "w"), indent=1)
