"""Statistics of Fig. 3b and the discard-only comparison of Fig. 3c.

    python checks/fig3_stats.py

Reads table_s1_rows.json (the four rates of each checkpoint). Writes fig3b_stats.json and
checkpoints16_counterfactual.csv into data/manuscript. Seeded.
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy import stats

def num(s):
    s = str(s).replace("\u00d710^{", "e").replace("}", "").replace("\u2265", "").replace("\u2264", "").replace("\u2212", "-").replace("*", "").strip()
    return float(s)

def derive(t):
    t = t.copy()
    t["F"] = t.xw / t.xm; t["S"] = t.em / t.ew; t["Feff"] = t.F * t.S
    t["loss"] = t.xm / (t.xm + t.em); t["G"] = 1 + (t.Feff - 1) * t.loss
    t["share"] = np.log(t.S) / np.log(t.Feff); t["logloss"] = np.log10(t.loss)
    return t

def reg(t):
    r = stats.linregress(t.share, t.logloss); s = stats.spearmanr(t.share, t.logloss)
    return dict(n=len(t), slope=r.slope, r=r.rvalue, p=r.pvalue, rho=s.statistic, p_rho=s.pvalue)

def null(t, rng, strat, B=20000):
    """Permute the wrong-branch pair (xw, ew) among checkpoints; (xm, em) and every loss stay."""
    obs = stats.pearsonr(t.share, t.logloss)[0]; idx = np.arange(len(t)); out = []
    groups = [np.where(t.cls.values == c)[0] for c in t.cls.unique()] if strat else [idx]
    for _ in range(B):
        perm = idx.copy()
        for g in groups: perm[g] = rng.permutation(g)
        u = t.copy(); u["xw"] = t.xw.values[perm]; u["ew"] = t.ew.values[perm]; u = derive(u)
        out.append(stats.pearsonr(u.share, u.logloss)[0])
    out = np.array(out)
    return dict(obs_r=obs, null_mean_r=out.mean(), null_q05=np.quantile(out, .05), p_one_sided=float((out <= obs).mean()))

if __name__ == "__main__":
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "manuscript")
    rows = json.load(open(os.path.join(here, "table_s1_rows.json")))
    raw = pd.DataFrame([dict(name=r[0], xm=num(r[1]), xw=num(r[2]), em=num(r[3]), ew=num(r[4]), flags=r[9]) for r in rows])
    raw["cls"] = ["Ribosome" if n.startswith("Ribosome") else ("RNA polymerase" if n.startswith("RNA") else "DNA polymerase") for n in raw.name]
    d = derive(raw); pol = d[d.cls == "DNA polymerase"]; rng = np.random.default_rng(20261230)
    res = dict(all=reg(d), pol=reg(pol), null_all=null(d, rng, False), null_strat=null(d, rng, True), null_pol=null(pol, rng, False))
    for k, v in res.items(): print(k, v)
    json.dump(res, open(os.path.join(here, "fig3b_stats.json"), "w"), indent=1, default=float)
    d["loss_discard_only"] = np.where(d.G < d.F, (d.G - 1) / (d.F - 1), np.nan)
    d["reachable"] = d.G < d.F
    d["attempts_ratio"] = (1 - d.loss) / (1 - d.loss_discard_only)
    print(d[["name", "F", "G", "loss", "loss_discard_only", "attempts_ratio"]].to_string())
    d.to_csv(os.path.join(here, "checkpoints16_counterfactual.csv"), index=False)
