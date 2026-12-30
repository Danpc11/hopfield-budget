"""Activity against affinity in the core butterfly network with one driven transition per wing.

    python activity_vs_affinity.py          writes activity_vs_affinity.json and extended_data_fig2.png

Network of U. Cetiner, arXiv:2608.25748: wing states p_1..p_K and the free state 0, binding b_i and
fall-off d_i on every spoke (alpha d_i = F d_i in the wrong wing), chain rates u_i, v_i, detailed balance
before driving, and the pair p_1 -> p_2 multiplied by m = exp(dmu) in both wings.
(a) smallest distance delta = eps F^K - 1 reachable at affinity dmu, by direct minimisation;
(b) largest J/A at fixed delta and dmu for K = 3, against the activity law (1/4)[delta/(nu(1-1/F))]^nu.
Also checks, on 20000 random machines, the energetic bound eps > F^-K + exp(-dmu)(1/F - F^-K), the
identity sigma = dmu * j_driven and the inequality sigma <= dmu * A / 3. Seeded.
"""
import json, os, sys, time
import numpy as np
from scipy.optimize import minimize
np.seterr(all="ignore")
F = 20.0
HERE = os.path.dirname(os.path.abspath(__file__))

def butterfly(x, K, m, j=1):
    d = np.exp(x[:K]); b = np.exp(x[K:2 * K]); v = np.exp(x[2 * K:])
    w = b / d
    u = v * w[1:] / w[:-1]; u = u.copy(); u[j - 1] *= m
    out = []
    for th in (1.0, F):
        Q = np.zeros((K + 1, K + 1)); Q[0, 1:] = b; Q[1:, 0] = th * d
        for i in range(1, K):
            Q[i, i + 1] = u[i - 1]; Q[i + 1, i] = v[i - 1]
        G = Q - np.diag(Q.sum(1))
        pi = np.concatenate([[1.0], np.linalg.solve(G[1:, 1:].T, -G[0, 1:])])
        f = pi[:, None] * Q
        fp, fm = f[np.triu_indices(K + 1, 1)], f.T[np.triu_indices(K + 1, 1)]
        ok = (fp > 0) & (fm > 0)
        out.append(dict(pi=pi, A=f.sum(), J=f[K - 1, K] - f[K, K - 1], jd=f[j, j + 1] - f[j + 1, j],
                        sig=float(((fp[ok] - fm[ok]) * np.log(fp[ok] / fm[ok])).sum())))
    R, W = out
    return dict(eps=W["pi"][K] / R["pi"][K], JA=R["J"] / (R["A"] + W["A"]), sigma=R["sig"] + W["sig"],
                jd=R["jd"] + W["jd"], A=R["A"] + W["A"], J=R["J"])

def safe(x, K, m):
    try:
        o = butterfly(x, K, m)
        return o if np.isfinite(o["eps"]) and o["eps"] > 0 and np.isfinite(o["JA"]) else None
    except Exception:
        return None

def fam(dc, K):
    """The sharpness family of the reference (its Eq. A14) for j = 1, used as a starting point."""
    d = np.ones(K); v = np.full(K - 1, dc); w = np.ones(K); w[1:] = dc ** K
    return np.log(np.concatenate([d, w * d, v]))

def min_eps(dmu, K):
    m = np.exp(dmu)
    def g(x):
        o = safe(x, K, m); return np.log(o["eps"]) if o else 50.0
    best = (np.inf, None)
    for dc in np.geomspace(1e-5, 0.5, 16):
        r = minimize(g, fam(dc, K), method="L-BFGS-B", bounds=[(-32, 32)] * (3 * K - 1))
        r = minimize(g, r.x, method="Nelder-Mead", options=dict(maxiter=6000, xatol=1e-10, fatol=1e-13))
        if r.fun < best[0]: best = (r.fun, r.x)
    return best

def best_ja(dl, dmu, K, starts, seed):
    rng = np.random.default_rng(seed); m = np.exp(dmu); target = np.log1p(dl) - K * np.log(F); bst = None
    def f(x):
        o = safe(x, K, m); return -np.log(max(o["JA"], 1e-300)) if o else 700.0
    def c(x):
        o = safe(x, K, m); return target - np.log(o["eps"]) if o else -50.0
    for x0 in starts:
        for rep in range(3):
            z0 = np.asarray(x0) + (0 if rep == 0 else rng.normal(0, 0.3, len(x0)))
            if c(z0) < 0:
                z0 = minimize(lambda x: max(-c(x), -1e-3), z0, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-9, fatol=1e-12)).x
                if c(z0) < 0: continue
            try:
                r = minimize(f, z0, method="SLSQP", constraints=[dict(type="ineq", fun=c)], bounds=[(-32, 32)] * (3 * K - 1),
                             options=dict(maxiter=4000, ftol=1e-13))
            except Exception:
                continue
            if np.isfinite(r.fun) and r.fun < 600 and c(r.x) >= -1e-8 and (bst is None or r.fun < bst.fun): bst = r
    return bst

def compute():
    rng = np.random.default_rng(7); K = 3; chk = dict(bound=np.inf, ident=0.0, ineq=np.inf)
    for _ in range(20000):
        x = rng.uniform(-6, 6, 3 * K - 1); dmu = rng.uniform(0.5, 30); o = butterfly(x, K, np.exp(dmu))
        chk["bound"] = min(chk["bound"], o["eps"] / (F ** -K + np.exp(-dmu) * (1 / F - F ** -K)))
        chk["ident"] = max(chk["ident"], abs(o["sigma"] / (dmu * o["jd"]) - 1))
        chk["ineq"] = min(chk["ineq"], (dmu * o["A"] / 3) / o["sigma"])
    print("checks: min eps/bound %.4f, max |sigma/(dmu j) - 1| %.1e, min dmu A/(3 sigma) %.4f" % (chk["bound"], chk["ident"], chk["ineq"]))
    reach = {}
    for KK in (2, 3):
        rows = []
        for dmu in (10., 15., 20., 25., 30., 35., 40.):
            le, xe = min_eps(dmu, KK)
            rows.append(dict(dmu=dmu, delta_min=float(np.exp(le) * F ** KK - 1), wall=float(np.exp(-dmu) * (F ** (KK - 1) - 1)), x=xe.tolist()))
        sl = np.polyfit([r["dmu"] for r in rows[2:]], np.log([r["delta_min"] for r in rows[2:]]), 1)
        reach[KK] = dict(rows=rows, slope=float(sl[0]), intercept=float(sl[1]))
        print("K=%d: d ln(delta_min)/d dmu = %.4f, prefactor %.2f" % (KK, sl[0], np.exp(sl[1])))
    nu = K - 1; law = lambda dl: 0.25 * (dl / (nu * (1 - 1 / F))) ** nu
    sweep = []; deltas = np.geomspace(1e-1, 1e-3, 9)
    for row in reach[3]["rows"]:
        dmu = row["dmu"]; prev = None
        if dmu < 20: continue
        for dl in deltas:
            if dl <= row["delta_min"] * 1.0001:
                sweep.append(dict(dmu=dmu, delta=float(dl), reachable=False)); continue
            b = best_ja(dl, dmu, K, ([prev] if prev is not None else []) + [row["x"]] + [fam(dc, K) for dc in np.geomspace(1e-3, 0.3, 5)], int(dmu * 100 + dl * 1e6))
            r = dict(dmu=dmu, delta=float(dl), reachable=True)
            if b is not None:
                o = butterfly(b.x, K, np.exp(dmu)); prev = b.x
                r.update(JA=o["JA"], ratio=o["JA"] / law(dl), A_per_J=o["A"] / o["J"], sigma_per_J=o["sigma"] / o["J"])
            sweep.append(r)
        print("dmu %.0f:" % dmu, " ".join(("%.3f" % r["ratio"]) if r.get("ratio") is not None else "none" for r in sweep if r["dmu"] == dmu))
    res = dict(K=K, F=F, j=1, checks=chk, sweep=sweep,
               reach={str(k): dict(slope=v["slope"], intercept=v["intercept"], rows=[{a: b for a, b in r.items() if a != "x"} for r in v["rows"]]) for k, v in reach.items()})
    return res

def draw(res, out):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    BLU, VER, GY, GYL, INK, TINY = "#0072B2", "#D55E00", "#6E6E6E", "#C8C8C8", "#2A2A2A", 7.2
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8.0, "axes.labelsize": 8.0, "axes.titlesize": 8.0, "axes.titleweight": "normal", "axes.titlelocation": "left",
        "legend.fontsize": 7.5, "xtick.labelsize": TINY, "ytick.labelsize": TINY, "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.8, "legend.frameon": False, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.width": 0.8, "ytick.major.width": 0.8, "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42})
    def panel_letter(ax, letter, dx, dy):
        ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=9.0, fontweight="bold", va="bottom", ha="left")
    fig = plt.figure(figsize=(7.0, 2.7))
    gs = fig.add_gridspec(1, 2, wspace=0.36, left=0.085, right=0.955, top=0.86, bottom=0.19)
    a, b = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    xx = np.linspace(10, 40, 50)
    for K, col, mk in ((2, BLU, "o"), (3, VER, "s")):
        rr = res["reach"][str(K)]; nu = K - 1
        a.plot(xx, np.exp(rr["intercept"] + rr["slope"] * xx), color=col, lw=1.0, zorder=2)
        a.plot(xx, np.exp(-xx) * (F ** nu - 1), color=col, lw=1.0, ls=(0, (4, 2)), zorder=1)
        a.scatter([r["dmu"] for r in rr["rows"]], [r["delta_min"] for r in rr["rows"]], s=20, marker=mk, color=col, zorder=3)
        a.annotate(r"$\nu=%d$" "\n" r"slope $%.3f$" % (nu, rr["slope"]), (40, np.exp(rr["intercept"] + rr["slope"] * 40)), textcoords="offset points",
                   xytext=(7, 0), ha="left", va="center", fontsize=TINY, color=col)
    a.text(0.04, 0.05, "dashed: energetic bound", transform=a.transAxes, fontsize=TINY, color=GY, ha="left", va="bottom")
    a.set_yscale("log"); a.set_xlim(8.5, 50.5); a.set_ylim(3e-18, 8); a.set_xticks([10, 20, 30, 40])
    a.set_xlabel(r"affinity $\Delta\mu$ ($k_{\mathrm{B}}T$)"); a.set_ylabel(r"smallest distance $\delta_{\min}$")
    a.set_title("Distance bought by affinity", loc="left", pad=3)
    cols = {20.0: "#9ecae1", 25.0: "#56B4E9", 30.0: "#0072B2", 35.0: "#1F958B", 40.0: "#2A2A2A"}
    b.axhline(1.0, color=GYL, lw=0.9, ls="--", zorder=1)
    for dmu, col in cols.items():
        pts = sorted([(r["delta"], r["ratio"]) for r in res["sweep"] if r["dmu"] == dmu and r.get("ratio") is not None])
        b.plot([p_[0] for p_ in pts], [p_[1] for p_ in pts], marker="o", ms=3.2, lw=1.1, color=col, zorder=3)
        b.annotate("%d" % dmu, (pts[0][0], pts[0][1]), textcoords="offset points", xytext=(-4, 0), ha="right", va="center", fontsize=TINY, color=col if dmu > 20 else "#4d94c4")
    b.text(0.03, 0.99, r"labels: $\Delta\mu$ in $k_{\mathrm{B}}T$", transform=b.transAxes, fontsize=TINY, color=GY, ha="left", va="top")
    b.set_xscale("log"); b.set_xlim(4.5e-4, 1.4e-1); b.set_ylim(-0.03, 1.16)
    b.set_xlabel(r"distance $\delta$ above the floor"); b.set_ylabel(r"optimum $J/A$ over the law")
    b.set_title(r"Activity at fixed affinity, $\nu=2$", loc="left", pad=3)
    panel_letter(a, "a", -0.17, 1.07); panel_letter(b, "b", -0.16, 1.07)
    fig.savefig(out); plt.close(fig); print("wrote", out)

if __name__ == "__main__":
    data = os.path.join(HERE, "..", "data", "manuscript") if os.path.isdir(os.path.join(HERE, "..", "data", "manuscript")) else HERE
    jpath = os.path.join(data, "activity_vs_affinity.json")
    if "--draw-only" in sys.argv and os.path.exists(jpath):
        res = json.load(open(jpath))
    else:
        res = compute(); json.dump(res, open(jpath, "w"), indent=1, default=float)
    figdir = os.path.join(HERE, "..", "manuscript") if data != HERE else HERE
    draw(res, os.path.join(figdir, "extended_data_fig2.png"))
