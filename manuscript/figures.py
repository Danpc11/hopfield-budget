"""Draw the four figures of the Letter from the data in data/manuscript/.

    python manuscript/figures.py

Writes prl_fig1.png, prl_fig2.png, prl_fig3.png and extended_data_fig1.png
beside this file, at 400 dpi and 7.0 in wide, the width of a Physical Review
double column. Needs only numpy, pandas and matplotlib.

The figures are not tracked in git: this script is what regenerates them.
"""
from __future__ import annotations

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Circle, FancyArrowPatch

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("HOPFIELD_REPO", os.path.join(HERE, ".."))
DATA = os.path.join(REPO, "data", "manuscript")
sys.path.insert(0, os.path.join(REPO, "checks"))
from stalling import eps_closed, flux_and_activity  # noqa: E402

# Okabe-Ito, safe under the common colour vision deficiencies.
BLU, GRN, SKY, TEA, VER, ORA = "#0072B2", "#009E73", "#56B4E9", "#1F958B", "#D55E00", "#E69F00"
INK, GY, GYL = "#2A2A2A", "#6E6E6E", "#C8C8C8"
CLS = {"DNA polymerase": BLU, "RNA polymerase": GRN, "Ribosome": VER}
BASE, SMALL, TINY = 8.0, 7.5, 7.2


def style():
    """Open frame, outward ticks, frameless legends, left-aligned regular
    titles, three type sizes, 400 dpi with a tight bounding box, Type 42 fonts
    so the PDF is editable."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
        "font.size": BASE,
        "axes.labelsize": BASE, "axes.titlesize": BASE,
        "axes.titleweight": "normal", "axes.titlelocation": "left",
        "legend.fontsize": SMALL, "xtick.labelsize": TINY, "ytick.labelsize": TINY,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.8, "legend.frameon": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def panel_letter(ax, letter, dx=-0.18, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=BASE + 1,
            fontweight="bold", va="bottom", ha="left")


def load(name):
    with open(os.path.join(DATA, name)) as fh:
        return json.load(fh)


def save(fig, name):
    out = os.path.join(HERE, name)
    fig.savefig(out)
    plt.close(fig)
    print("wrote", os.path.relpath(out))


# --------------------------------------------------------------- Figure 1
def figure1():
    e = pd.DataFrame(load("optimum_vs_law.json"))
    cr = load("depth_exponents.json")

    fig = plt.figure(figsize=(7.0, 2.45))
    gs = fig.add_gridspec(1, 4, wspace=0.56, left=0.048, right=0.995, top=0.88, bottom=0.21)
    axa, axb, axc, axd = [fig.add_subplot(gs[0, i]) for i in range(4)]

    axa.set_xlim(-0.55, 4.6); axa.set_ylim(-1.5, 1.5); axa.axis("off")

    def node(x, y, lab, col):
        axa.add_patch(Circle((x, y), 0.25, fc="white", ec=col, lw=1.1, zorder=3))
        axa.text(x, y, lab, ha="center", va="center", fontsize=6.8, color=col, zorder=4)

    def arrow(p, q, col, rad=0.0, lw=1.0, ls="-"):
        axa.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=7, lw=lw,
                                      color=col, ls=ls,
                                      connectionstyle="arc3,rad=%s" % rad,
                                      shrinkA=9, shrinkB=9, zorder=2))

    node(0, 0, "0", INK)
    xs = [1.25, 2.5, 3.75]
    for i, x in enumerate(xs):
        node(x, 0.70, ["1", "2", "$m$"][i], BLU)
        node(x, -0.70, ["1", "2", "$m$"][i], VER)
    arrow((0, 0), (xs[0], 0.70), BLU); arrow((0, 0), (xs[0], -0.70), VER)
    for a, b in zip(xs, xs[1:]):
        arrow((a, 0.70), (b, 0.70), BLU)
        arrow((a, -0.70), (b, -0.70), VER, ls=(0, (3, 2)))
    for x in xs[:2]:
        arrow((x, 0.70), (0, 0), BLU, rad=0.33, lw=0.8)
        arrow((x, -0.70), (0, 0), VER, rad=-0.33, lw=0.8)
    axa.text(2.5, 1.22, "right", color=BLU, fontsize=TINY, ha="center")
    axa.text(2.5, -1.42, r"wrong: discard $\times F$, advance $\div S$",
             color=VER, fontsize=7.0, ha="center", va="bottom")
    axa.set_title("A chain of $m$ steps", loc="left", pad=3)

    for m, mk in zip([2, 3, 4], ["o", "s", "^"]):
        for F, fill in [(20.0, True), (50.0, False)]:
            g = e[(e.m == m) & (e.F == F)]
            if len(g):
                axb.scatter(g.law, g.J, s=17, marker=mk, zorder=3,
                            facecolor=(BLU if fill else "none"), edgecolor=BLU, lw=0.9,
                            label=("$m=%d$" % m if fill and F == 20.0 else None))
    pos = e.law[e.law > 0]
    lo, hi = pos.min() * 0.5, e.law.max() * 2
    axb.plot([lo, hi], [lo, hi], color=GYL, lw=0.9, ls="--", zorder=1)
    axb.set_xscale("log"); axb.set_yscale("log")
    axb.set_xlim(lo, hi); axb.set_ylim(lo, hi)
    axb.set_xlabel("law"); axb.set_ylabel("numerical optimum")
    axb.legend(frameon=False, loc="upper left", handletextpad=0.3, borderpad=0.1,
               labelspacing=0.18)
    axb.set_title("$J/A$ at the optimum", loc="left", pad=3)

    for m, mk, col in zip([2, 3, 4], ["o", "s", "^"], [SKY, BLU, TEA]):
        g = e[(e.m == m) & (e.F == 20.0)].sort_values("d")
        axc.plot(g.d, g.bound_ratio, marker=mk, ms=3.4, lw=1.0, color=col,
                 label="$m=%d$" % m)
    axc.axhline(1.0, color=GYL, lw=0.9, ls="--")
    axc.set_xscale("log"); axc.set_ylim(0.80, 1.03)
    axc.set_xlabel(r"distance $\delta$ above the floor")
    axc.set_ylabel("optimum / bound")
    axc.legend(frameon=False, loc="lower left", handletextpad=0.3, borderpad=0.1,
               labelspacing=0.18)
    axc.set_title("The bound is attained", loc="left", pad=3)

    full = [(v["nu"], v["exponent"]) for k, v in cr.items() if "not" not in k]
    dead = [(v["nu"], v["exponent"]) for k, v in cr.items() if "not" in k]
    axd.plot([0.4, 5.6], [0.4, 5.6], color=GYL, lw=0.9, ls="--", zorder=1)
    axd.scatter(*zip(*full), s=28, color=BLU, zorder=3, label="all discriminate")
    axd.scatter(*zip(*dead), s=30, marker="D", facecolor="none", edgecolor=VER, lw=1.1,
                zorder=4, label="some do not")
    par = json.load(open(os.path.join(HERE, "topology_exponents.json")))
    pp = [(v["series_depth"], v["fitted_exponent"]) for k, v in par.items()
          if k.startswith(("fork", "diamond"))]
    axd.scatter(*zip(*pp), s=46, marker="s", facecolor="none", edgecolor=GRN, lw=1.1,
                zorder=5, label="parallel routes")
    axd.set_xticks([1, 2, 3, 4, 5]); axd.set_xlim(0.4, 5.6); axd.set_ylim(0.4, 5.6)
    axd.set_xlabel(r"checkpoints in series $\nu$"); axd.set_ylabel("fitted exponent")
    axd.legend(frameon=False, loc="upper left", handletextpad=0.2, borderpad=0.1,
               labelspacing=0.18)
    axd.set_title("The exponent counts depth", loc="left", pad=3)

    for ax, L in zip([axa, axb, axc, axd], "abcd"):
        panel_letter(ax, L, dx=-0.17 if ax is not axa else -0.05, dy=1.09)
    save(fig, "prl_fig1.png")


# --------------------------------------------------------------- Figure 2
def figure2():
    Ss = np.geomspace(1, 1e4, 40)
    fig = plt.figure(figsize=(7.0, 2.3))
    gs = fig.add_gridspec(1, 3, wspace=0.44, left=0.072, right=0.995, top=0.87, bottom=0.235)
    a2, b2, c2 = [fig.add_subplot(gs[0, i]) for i in range(3)]

    for m, col in zip([2, 3, 4, 5], [SKY, BLU, TEA, GRN]):
        ev = np.array([float(eps_closed(m, 20, round(S, 6))) for S in Ss])
        a2.plot(Ss, ev / ev[0], lw=1.2, color=col, label="$m=%d$" % m)
    a2.set_xscale("log"); a2.set_yscale("log")
    a2.set_xlabel("stall factor $S$"); a2.set_ylabel("error, relative to $S=1$")
    a2.legend(frameon=False, loc="lower left", handletextpad=0.3, borderpad=0.1,
              labelspacing=0.15)
    a2.set_title("Slope $-(m-1)$", loc="left", pad=3)

    J0, A0 = flux_and_activity(4, 20.0, 1.0)
    JA = np.array([flux_and_activity(4, 20.0, S) for S in Ss])
    JJ, AA = JA[:, 0], JA[:, 1]
    b2.axhline(1.0, color=GYL, lw=0.9, ls="--", zorder=1)
    b2.plot(Ss, JJ / J0, lw=1.4, color=BLU)
    b2.plot(Ss, AA / A0, lw=1.4, color=VER)
    b2.plot(Ss, (JJ / AA) / (J0 / A0), lw=1.4, color=GRN, ls=(0, (4, 2)))
    for y, lab, col in [(JJ[-1] / J0, "$J$", BLU), (AA[-1] / A0, "$A$", VER),
                        ((JJ[-1] / AA[-1]) / (J0 / A0), "$J/A$", GRN)]:
        b2.annotate(lab, (Ss[-1], y), textcoords="offset points", xytext=(4, 0),
                    ha="left", va="center", fontsize=TINY, color=col)
    b2.set_xscale("log"); b2.set_xlim(1, 3.5e4); b2.set_ylim(0.925, 1.065)
    b2.set_xlabel("stall factor $S$"); b2.set_ylabel("relative to $S=1$")
    b2.set_title("$m=4$, $F=20$", loc="left", pad=3)

    ll = np.linspace(0, 1, 300)
    for Fe, col in zip([3, 10, 30], [SKY, BLU, TEA]):
        c2.plot(ll, 1 + (Fe - 1) * ll, lw=1.3, color=col)
        c2.scatter([1], [Fe], s=16, color=col, zorder=3)
        c2.annotate(r"$F_{\mathrm{eff}}=%d$" % Fe, (1, Fe), textcoords="offset points",
                    xytext=(-3, 2), ha="right", va="bottom", fontsize=7.0, color=col)
    c2.set_yscale("log"); c2.set_xlim(0, 1.06); c2.set_ylim(0.9, 45)
    c2.set_xlabel(r"loss $\ell$"); c2.set_ylabel("gain $G$")
    c2.set_title(r"$G=1+(F_{\mathrm{eff}}-1)\ell$", loc="left", pad=3)
    for ax, L in zip([a2, b2, c2], "abc"):
        panel_letter(ax, L, dx=-0.20, dy=1.10)
    save(fig, "prl_fig2.png")


def _enzyme(name):
    """The enzyme a checkpoint belongs to, for the leave-one-out refit."""
    for key, enz in (("T7", "T7"), ("Pol eps", "Pol eps"), ("Pol gam", "Pol gam"),
                     ("Klenow", "Klenow"), ("RNA Pol", "RNA Pol III"),
                     ("Ribosome", "Ribosome")):
        if name.startswith(key):
            return enz
    raise ValueError("unknown enzyme in %r" % name)


# --------------------------------------------------------------- Figure 3
def figure3():
    d16 = pd.DataFrame(load("checkpoints16.json"))
    x = d16.stall_share.values
    y = np.log10(d16.loss.values)
    sl, ic = np.polyfit(x, y, 1)
    r = np.corrcoef(x, y)[0, 1]
    print("regression: slope %.2f decades, r = %.3f, n = %d" % (sl, r, len(x)))
    # One enzyme is one group: the four Pol epsilon rows are one enzyme, not two,
    # and the three Klenow positions are one. Splitting the name on its comma
    # would make "Pol eps holo" and "Pol eps p261N" separate and move the range.
    d16["enzyme"] = [_enzyme(n) for n in d16.name]
    loo = [np.polyfit(d16.stall_share[d16.enzyme != g],
                      np.log10(d16.loss[d16.enzyme != g]), 1)[0]
           for g in sorted(set(d16.enzyme))]
    print("leave-one-enzyme-out slope: %.2f to %.2f" % (min(loo), max(loo)))

    fig = plt.figure(figsize=(7.0, 2.25))
    gs = fig.add_gridspec(1, 4, wspace=0.66, left=0.066, right=0.992, top=0.87, bottom=0.24)
    a3, b3, d3, c3 = [fig.add_subplot(gs[0, i]) for i in range(4)]

    L = np.geomspace(1e-5, 1, 240)
    Fe = np.geomspace(10, 3e7, 240)
    LL, FF = np.meshgrid(L, Fe)
    cs = a3.contour(LL, FF, np.log10(1 + (FF - 1) * LL), levels=[1.0, 1.5, 2.0],
                    colors=GYL, linewidths=0.7)
    a3.clabel(cs, fmt=lambda v: "$10^{%g}$" % v, fontsize=TINY, inline_spacing=3,
              manual=[(0.6, 9 / 0.6 + 1), (0.3, (10 ** 1.5 - 1) / 0.3 + 1), (0.15, 99 / 0.15 + 1)])
    for cls, g in d16.groupby("cls"):
        a3.scatter(g.loss, g.Feff, s=22, color=CLS[cls], zorder=3,
                   label=cls.replace(" polymerase", " pol"))
    a3.set_xscale("log"); a3.set_yscale("log")
    a3.set_xlim(6e-6, 2); a3.set_ylim(8, 6e7)
    a3.set_xlabel(r"loss $\ell$"); a3.set_ylabel(r"$F_{\mathrm{eff}}$")
    a3.legend(frameon=False, loc="lower left", handletextpad=0.1, borderpad=0.1,
              labelspacing=0.15, fontsize=6.9)
    a3.set_title("Design plane, gain $G$", loc="left", pad=3)

    xs = np.linspace(x.min() - 0.02, x.max() + 0.02, 50)
    b3.plot(xs, sl * xs + ic, color=GY, lw=1.1, zorder=2)
    for cls, g in d16.groupby("cls"):
        b3.scatter(g.stall_share, np.log10(g.loss), s=22, color=CLS[cls], zorder=3)
    st = json.load(open(os.path.join(HERE, "fig3b_stats.json")))
    b3.text(1.0, 1.0, "$%.2f$ decades\n$r=%.2f$, $n=%d$\n$P=%s$" % (sl, r, len(x), ("%.0e" % st["all"]["p"]).replace("e-0", r"\times10^{-") + "}"),
            transform=b3.transAxes, ha="right", va="top", fontsize=TINY, color=INK)
    b3.set_ylim(-5.15, -0.35)
    b3.set_xlabel(r"stall share of $\log F_{\mathrm{eff}}$")
    b3.set_ylabel(r"$\log_{10}$ loss")
    b3.set_title("Stalling buys back loss", loc="left", pad=3)

    # Methods (panel c of the Letter, drawn third): for each checkpoint, the loss a discard-only
    # checkpoint with the same F needs for the same gain, (G - 1)/(F - 1); none exists when G >= F.
    cf = d16.copy()
    cf["ld"] = np.where(cf.gain < cf.F, (cf.gain - 1) / (cf.F - 1), np.nan)
    print("discard-only: unreachable %d of %d; needed loss %.3g to %.3g" %
          (cf.ld.isna().sum(), len(cf), cf.ld.min(), cf.ld.max()))
    d3.axhspan(1.0, 6.0, color=GYL, alpha=0.32, lw=0, zorder=0)
    d3.plot([4e-6, 1], [4e-6, 1], color=GYL, lw=0.9, ls="--", zorder=1)
    for cls, g in cf.groupby("cls"):
        ok = g[g.ld.notna()]; no = g[g.ld.isna()]
        d3.scatter(ok.loss, ok.ld, s=22, color=CLS[cls], zorder=3)
        d3.scatter(no.loss, [2.4] * len(no), s=22, facecolor="none", edgecolor=CLS[cls],
                   lw=1.0, zorder=3)
    d3.text(0.5, 2e-5, "equal\nloss", fontsize=6.6, color=GY, va="bottom", ha="right")
    d3.set_xscale("log"); d3.set_yscale("log")
    d3.set_xlim(4e-6, 1); d3.set_ylim(4e-6, 6.0)
    d3.set_xticks([1e-5, 1e-3, 1e-1]); d3.set_yticks([1e-5, 1e-3, 1e-1, 2.4])
    d3.set_yticklabels(["$10^{-5}$", "$10^{-3}$", "$10^{-1}$", "none"]); d3.minorticks_off()
    d3.set_xlabel(r"measured loss $\ell$"); d3.set_ylabel("loss by discard alone")
    d3.set_title("Same gain without stalling", loc="left", pad=3)

    rows = [("T7", (117., 117.), (18., 60.), True),
            ("Klenow", (1.44, 1.44), (4., 7.), False),
            (r"Pol $\gamma$", (4.12, 6.74), (14., 30.), False)]
    for i, (nm, (p0, p1), (m0, m1), bnd) in enumerate(rows):
        h = 0.16
        c3.plot([p0, p1], [i + h] * 2, color=BLU, lw=3.4, solid_capstyle="round", zorder=3)
        c3.scatter([np.sqrt(p0 * p1)], [i + h], s=13, color=BLU, zorder=4)
        c3.plot([m0, m1], [i - h] * 2, color=VER, lw=3.4,
                solid_capstyle=("butt" if bnd else "round"), zorder=3)
        if bnd:
            c3.annotate("", xy=(m1 * 2.0, i - h), xytext=(m1, i - h),
                        arrowprops=dict(arrowstyle="-|>", color=VER, lw=1.1, mutation_scale=7))
    c3.set_yticks(range(len(rows))); c3.set_yticklabels([q[0] for q in rows])
    c3.set_xscale("log"); c3.set_xlim(0.9, 600); c3.set_ylim(-0.6, len(rows) - 0.3)
    c3.set_xlabel("proofreading gain $G$")
    c3.text(0.99, 0.99, "predicted", transform=c3.transAxes, color=BLU, fontsize=TINY, va="top", ha="right")
    c3.text(0.99, 0.88, "measured", transform=c3.transAxes, color=VER, fontsize=TINY, va="top", ha="right")
    c3.set_title("Predicted and measured", loc="left", pad=3)

    for ax, L_ in zip([a3, b3, d3, c3], "abcd"):
        panel_letter(ax, L_, dx=-0.30, dy=1.10)
    save(fig, "prl_fig3.png")


# ----------------------------------------------------- Extended Data Fig. 1
def figure_ed1():
    th = pd.DataFrame(load("thermococcus.json"))
    ul = load("ul30.json")
    rows = load("table_s1_rows.json")

    def num(s):
        s = (str(s).replace("\u00d710^{", "e").replace("}", "")
             .replace("\u2265", "").replace("\u2212", "-").replace("*", "").strip())
        return float(s)

    def cls(n):
        if n.startswith("Ribosome"): return "Ribosome"
        if n.startswith("RNA"): return "RNA Pol III"
        if n.startswith("HSV"): return "HSV-1 UL30"
        return "DNA polymerase"

    meas = th[(th["gain"].notna()) & (th["variant"] != "wild type")]
    caps = [(r[0], cls(r[0]), 1 + (num(r[5]) - 1) * num(r[7])) for r in rows]
    caps.append(("HSV-1 UL30", "HSV-1 UL30", 1 + (ul["F"] - 1) * ul["loss"]))
    F = ul["F"]
    print("gain at half loss: %.2f ; ceiling %.2f" % (1 + (F - 1) * 0.5, F))

    fig = plt.figure(figsize=(7.05, 4.5))
    gs = GridSpec(2, 6, figure=fig, hspace=0.68, wspace=1.9,
                  left=0.095, right=0.99, top=0.92, bottom=0.12)
    axa = fig.add_subplot(gs[0, 0:3]); axb = fig.add_subplot(gs[0, 3:6])
    axc = fig.add_subplot(gs[1, 0:2]); axd = fig.add_subplot(gs[1, 2:4])
    axe = fig.add_subplot(gs[1, 4:6])

    v = th.sort_values("ratio")
    hi = [(g == g) and (nm != "wild type") for g, nm in zip(v["gain"], v["variant"])]
    axa.barh(range(len(v)), v["ratio"], color=[VER if h else GYL for h in hi],
             height=0.6, edgecolor="none")
    axa.set_yticks(range(len(v))); axa.set_yticklabels(v["variant"])
    for t, h in zip(axa.get_yticklabels(), hi):
        t.set_color(VER if h else GY)
    axa.set_xscale("log"); axa.axvline(1.0, color=GY, lw=0.6, ls=":")
    axa.set_xlabel("exonuclease-to-polymerase ratio")
    axa.set_title("Engineered exonuclease balance", loc="left")

    axb.axhline(meas["gain"].mean(), color=GYL, lw=0.9, ls="--", zorder=1)
    axb.scatter(meas["ratio"], meas["gain"], s=42, color=VER, zorder=3)
    for _, rr in meas.iterrows():
        axb.annotate(rr["variant"], (rr["ratio"], rr["gain"]), textcoords="offset points",
                     xytext=(0, 10), ha="center", fontsize=TINY, color=INK)
    axb.annotate("", xy=(meas["ratio"].max(), 5.3), xytext=(meas["ratio"].min(), 5.3),
                 arrowprops=dict(arrowstyle="<->", color=GY, lw=0.7))
    axb.text(np.sqrt(meas["ratio"].min() * meas["ratio"].max()), 5.6, "3.0\u00d7 in ratio",
             ha="center", va="bottom", fontsize=TINY, color=GY)
    axb.set_xscale("log"); axb.set_xlim(7, 50); axb.set_ylim(4.8, 10.2)
    axb.set_xlabel("exonuclease-to-polymerase ratio"); axb.set_ylabel("fidelity gain $G$")
    axb.set_title("Gain does not follow the ratio", loc="left")

    order = ["DNA polymerase", "RNA Pol III", "HSV-1 UL30", "Ribosome"]
    rng = np.random.default_rng(3)
    for i, k in enumerate(order):
        y = [c - 1 for n, kk, c in caps if kk == k]
        col = VER if k == "HSV-1 UL30" else (BLU if k == "Ribosome" else GYL)
        axc.scatter(y, i + rng.uniform(-0.17, 0.17, len(y)), s=16, color=col,
                    zorder=3, clip_on=False)
    axc.set_yticks(range(4))
    axc.set_yticklabels(["DNA pol", "RNAP III", "UL30", "Ribosome"])
    axc.get_yticklabels()[2].set_color(VER); axc.get_yticklabels()[3].set_color(BLU)
    axc.set_xscale("log"); axc.set_xlim(3e-5, 10); axc.set_ylim(-0.5, 3.5)
    axc.set_xlabel("cap above one, $G-1$ at $S=1$")
    axc.set_title("UL30 caps the polymerases", loc="left")

    tr = ul["transfer"]
    mk = {"HSV-1 UL30": VER, "Klenow": BLU, "T4": GRN}
    for k, (f1, f2, d1, d2) in tr.items():
        axd.plot([d1, d2], [100 * (f1 + f2) / 2] * 2, color=mk[k], lw=2.4, solid_capstyle="butt")
        axd.plot([(d1 + d2) / 2] * 2, [100 * f1, 100 * f2], color=mk[k], lw=2.4,
                 solid_capstyle="butt")
        axd.annotate(k.replace("HSV-1 ", ""), ((d1 + d2) / 2, 100 * (f1 + f2) / 2),
                     textcoords="offset points", xytext=(0, 12 if k != "T4" else -18),
                     ha="center", fontsize=TINY, color=mk[k])
    axd.set_xlim(12, 68); axd.set_ylim(18, 104)
    axd.set_xlabel("active-site separation (\u00c5)")
    axd.set_ylabel("intramolecular transfer (%)")
    axd.set_title("UL30 transfers least, from farthest", loc="left")

    ll = np.linspace(0, 1, 400)
    axe.axvspan(0.5, 1.0, color=GYL, alpha=0.32, lw=0, zorder=0)
    axe.plot(ll, 1 + (F - 1) * ll, color=VER, lw=1.5, zorder=2)
    axe.axhline(F, color=GYL, lw=0.9, ls="--", zorder=1)
    axe.text(0.97, F + 0.05, r"ceiling $F_{\mathrm{eff}}=%.2f$" % F, fontsize=TINY,
             color=GY, va="bottom", ha="right")
    axe.scatter([ul["loss"]], [1 + (F - 1) * ul["loss"]], s=34, color=VER, zorder=4)
    axe.annotate("%.1f%% loss\nintramolecular" % (100 * ul["loss"]),
                 xy=(ul["loss"], 1 + (F - 1) * ul["loss"]), xytext=(0.09, 2.30),
                 fontsize=TINY, color=INK, ha="left", va="top",
                 arrowprops=dict(arrowstyle="-", color=GY, lw=0.6, shrinkA=2, shrinkB=2))
    axe.text(0.75, 1.12, "recapture\nregime", ha="center", fontsize=TINY, color=GY)
    axe.set_xlim(0, 1); axe.set_ylim(1, 3.3)
    axe.set_xlabel(r"loss $\ell$"); axe.set_ylabel("gain $G$")
    axe.set_title("Half the product buys 1.9", loc="left")

    for ax, L in [(axa, "a"), (axb, "b"), (axc, "c"), (axd, "d"), (axe, "e")]:
        panel_letter(ax, L, dx=-0.22 if ax is not axb else -0.17, dy=1.11)
    save(fig, "extended_data_fig1.png")


if __name__ == "__main__":
    style()
    figure1()
    figure2()
    figure3()
    figure_ed1()
