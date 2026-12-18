# The Hopfield barrier under a finite kinetic budget

> **Writing the paper?** Start with [docs/MANUSCRIPT_BRIEF.md](docs/MANUSCRIPT_BRIEF.md): the complete brief (results, data, figures, positioning, open items), and [docs/estado_del_arte.md](docs/estado_del_arte.md) for the literature.

Certified convex optimisation for the dissipation-function design problem in
proofreading networks, together with a closed-form saturation law and its check.

The derivations, with a status table separating what is proven from what is
measured, conjectured or retracted, are in [THEORY.md](THEORY.md).

## Problem

For an $m$-stage proofreading network with discrimination factor $F$, we compute
the lowest error reachable when the activity budget is finite and a throughput
$J_0$ is required:

$$\min\ \sigma \quad\text{s.t.}\quad \text{error}\le\varepsilon,\quad J_{\rm prod}\ge J_0,\quad \textstyle\sum_e (f^+_e+f^-_e)\le A$$

with $\sigma=\sum_e (f^+_e-f^-_e)\ln(f^+_e/f^-_e)$, jointly convex in the one-way
fluxes. The shared-rate constraint between substrates is bilinear, so the global
problem is solved by spatial branch and bound over McCormick envelopes, with
upper bounds from rate-space sampling.

## Install

```bash
git clone https://github.com/Danpc11/hopfield-budget.git
cd hopfield-budget
./setup.sh
```

`setup.sh` builds the venv, runs the tests, and prints the verdict for epistasis
and literature, which needs no sweep. If that fails, the environment is wrong.

## Run

Single machine, no scheduler.

```bash
source env.sh
# the signomial route: one optimisation per (m, F, J0), about 20x faster
python run_sigp.py --m 2 --F 50 --n-J0 5 --starts 8 --sweeps 3   # control
python run_sigp.py --m 3 --F 20 --n-J0 10 --starts 48 --sweeps 8 --jobs 20

# the branch and bound sweep, kept as an independent check
python run_local.py --preset pilot --jobs 20       # pipeline check
python run_local.py --preset coarse --jobs 20      # stage 1: locate the wall
python run_local.py --preset refine --jobs 20      # stage 2: fine grid around it
python verdict.py --results results
python aggregate.py --results results --csv summary.csv
```

`--jobs` defaults to all cores minus one. Ctrl-C is safe: finished points are on
disk and the same command resumes. Writing is atomic. One point costs about 2 s
at 30 nodes and about 2 min at 480 nodes.

Each solve is single threaded and the pool provides the parallelism, so
`run_local.py` sets `OMP_NUM_THREADS=1` before importing numpy.

`make_tasks.py` writes the same grid as a text file for use with `xargs -P` or
another tool, at the cost of one Python start per point.

## Two-stage grid

The eps grid must resolve the wall better than 1/5 of the excess being measured.
At small $J_0$ that excess is about 2%, requiring a log step of 0.004; a uniform
grid over two decades gives 0.14. With a coarse grid the walls are quantised and
the monotonicity and convergence checks pass for the wrong reason. Criterion
**S0** rejects such a grid. The coupling between stages is only in task
generation; every point stays independent and restartable.

## Closed-form law

The saturation curve is solved analytically for $m=2$, with no free parameter.
Apply the matrix-tree theorem to the triangle with the optimal architecture (no
direct binding to the checked state, no back-stepping). With $r=b_1/a_2$ the
rejection ratio at the first checkpoint,

$$\varepsilon(r)=\frac{1+1/r}{F\,(F+1/r)},\qquad v_1(r)=\frac{1+r}{1+Fr}$$

giving $1/F^2$ as $r\to\infty$ and $1/F$ as $r\to 0$. The current is the same on
the three edges of the cycle, so the traffic per edge follows. The wrong branch
is not negligible: its binding flux is identical and its dissociation flux is
$v_1\pi_1Fb_1$, which equals the right-branch one for large $r$ because
$v_1\to 1/F$. Hence

$$L(r)=\frac{A}{J}=(3+2r)+(1+r)+rFv_1(r)+v_1(r)+\varepsilon(r)F$$

Since the budget is saturated, $L=A/J_0$ is fixed by the operating point: invert
$L(r)=A/J_0$ and read $\varepsilon(r)$.

### Collapse: $L(r)$ is not monotone

Setting $r=0$ gives $L=2(m+1)=6$, twice the cycle length, because both branches
then carry the full current on every edge. **That is not the minimum.** Using
$\varepsilon F=v_1$ and writing $u=Fr$,

$$L(u)=4+3r+(1+r)\frac{u+2}{1+u}\;\simeq\;5+\frac{1}{u}+\frac{4u}{F}$$

which has an interior minimum at $u^{*}=\sqrt{F}/2$:

$$r^{*}=\frac{1}{2\sqrt{F}},\qquad L_{\min}=5+\frac{4}{\sqrt{F}}+O(F^{-1}),\qquad J_c=\frac{A}{L_{\min}}$$

A small rejection ratio suppresses the wrong branch ($v_1<1$) and saves more
turnover than the futile cycle costs. So the machine does **not** switch
proofreading off at collapse; it holds $r^{*}$, and $n_{\rm eff}$ stops at $1.31$
rather than $1$ for $F=50$.

$J_c$ therefore depends on $F$, weakly. At $F=50$, $A=1$ the numerical minimum
gives $J_c=0.1818$, against $0.182$ from an independent free fit of the numerics.
The asymptotic form is accurate to $1.2\%$ at $F=50$ and $0.1\%$ at $F=10^4$;
`analytic.py` uses the numerical minimum, via `r_star()`.

An earlier version of this file claimed $J_c=A/2(m+1)$, exact and independent of
$F$, together with $J_c(m{=}3)/J_c(m{=}2)=3/4$. That was wrong: it used $L(0)$
instead of $\min_r L(r)$. The traffic count has to be redone stage by stage for
$m>2$, and we have not done it, so there is currently no prediction for the
ratio.

Check against the $m=2$, $F=50$ sweep (5 points, $J_0$ from 0.005 to 0.13):
residuals $+0.01\%$, $-0.09\%$, $-0.79\%$, $-1.22\%$, $-0.84\%$. All within
$1.3\%$ with nothing fitted. The residuals are systematically negative by about
$1\%$, matching the search bias measured in the convergence study: a branch and
bound that misses an incumbent reports the wall too high. The law is the true
wall and the numerics sit just above it.

The sweep therefore tests a parameter-free prediction. A1 checks the size of the
residuals, A2 checks their sign.

### Signomial route

The flux formulation is convex, but the shared-rate constraint is bilinear, and
at small $v$ the positive cone becomes empty in the directions the branch and
bound explores. At $m=3$ that made every point come out "undetermined", which is
a search failure and not physics.

`hopfield/sigp.py` removes $v$ from the problem. By the matrix-tree theorem every
stationary weight is a **posynomial** in the rates, so

$$\varepsilon=\frac{\rho_{W(m)}}{\rho_{R(m)}},\qquad J=\frac{\rho_ik_{ij}-\rho_jk_{ji}}{Z},\qquad A=\frac{\sum_e(\rho_ik_{ij}+\rho_jk_{ji})}{Z}$$

are all ratios of posynomials: a signomial program. The standard solution is
condensation (Duffin, Peterson and Zener 1967; see Chiang's review): replace the
posynomial on the right of each inequality by its monomial lower bound from the
arithmetic-geometric mean inequality at the current point, which makes every step
a geometric program, convex in the log-rates, and iterate. Each subproblem is an
inner approximation, so anything it returns is feasible for the original problem.

Two further points matter in practice. The continuation in $J_0$ must sweep
**both ways**: going up only, the early points keep whatever local optimum the
random starts found while later ones inherit better solutions, and the wall comes
out *decreasing* with $J_0$, which is impossible. And the traffic posynomial has
one term per (edge, spanning tree) pair, about 6000 at $m=3$; merging repeated
exponents brings it to 528 and a single solve from tens of seconds to 1.4 s.

Validation at $m=2$, $F=50$, against the closed-form law: all five points agree
to four decimals (+0.00%) in 8 seconds. The branch and bound needed about 190 s
for three points and sat 1% high. The two methods are independent, so their
agreement is the strongest check we have on the law.

```python
from hopfield.sigp import wall_curve
wall_curve(m=3, F=20.0, J0_list=[3e-3, 1e-2, 2e-2, 4e-2], starts=3, sweeps=2)
```

### Settled (December 2026)

The three items left open at $m=3$ are closed; details and tables in
[THEORY.md](THEORY.md), section 9.

- **The $m=3$ wall reaches $1/F^3$.** The plateau at 1.075 was the log-rate box
  $[-9,9]$; with the box widened the ratio is 1.0038 at $J_0=10^{-6}$, and
  $\varepsilon F^3-1\approx3.9\,J_0^{1/2}$ at $F=20$.
- **$J_c$ without a sweep.** By homogeneity,
  $J_c=A\max_x(\text{fwd}-\text{bwd})/\text{traffic}$, with no error
  constraint (`hopfield/collapse.py`). It reproduces the closed form at $m=2$ to
  $10^{-5}$ and runs at $m=4$ in seconds, where the wall itself does not.
- **$J_c$ rises with $m$: S5 fails.** 0.1748, 0.3175, 0.3324 for $m=2,3,4$ at
  $F=20$, tending to $A/3$. The complete template lets the network skip a stage
  at collapse (at $m=3$ it runs $0\to2\to3$ with error $1/F$), so more stages
  are optional shortcuts, not a longer cycle.

- **The approach law.** At error $\varepsilon=(1+\delta)F^{-m}$ the budget carries
  at most $J_{\max}=\tfrac A4\,[\delta/((m-1)(1-1/F))]^{m-1}$: exact at $m=2$,
  within 0.2% at $m=3,4$ for $\delta=10^{-3}$, no fitted parameter. Each stage
  slows the approach to the Hopfield limit (THEORY.md, section 10).
- **The optimum is a chain, exactly.** Near the limit the optimal design is
  $m-1$ checkpoints in series with equal rejection ratios, written in closed
  form in `hopfield/series.py`; the full search matches it to $10^{-8}$.
- **The converse is a theorem.** For any rates on the complete template,
  $\varepsilon F^m\ge(1-c\,\zeta^{1/(m-1)})^{-(m-1)}e^{cb}$ with $c=1-1/F$,
  $\zeta$ the release probability per binding and $b$ the discard probability
  after reaching $m$. With four transitions per binding this bounds the
  released current by $\tfrac A4[(1-R^{-1/(m-1)})/(1-1/F)]^{m-1}$, which is the
  law. The productive-edge current obeys the same bound up to
  $1+O(\delta^2)$, because near the limit the last checkpoint discards about
  $c/\delta$ times per crossing. Proven for every $m$ (THEORY.md, "The converse, proven";
  audit in `checks/converse.py`).
- **Stalling is free in activity.** A machine that also slows the forward moves
  of wrong intermediates by $S_i$ obeys every bound with $F\to F\max_iS_i$
  (exactly $FS$ for uniform $S$): stalling costs time, not transitions
  (THEORY.md, section 11; `checks/stalling.py`).
- **T7 DNA polymerase proofreads by stalling.** With the rates of Dangerfield
  et al. (JBC 2022), discard alone could improve fidelity at most 1.25-fold at
  T7's loss of correct product ($1.7\times10^{-4}$); the exonuclease gives
  about $10^4$. Stalling supplies two thirds of the selectivity on a log scale
  (`checks/t7.py`).
- **The ribosome too.** Discard alone could give 1.04–2.9 per step of tRNA
  selection at the measured loss of cognate tRNA; the measured gains are 18–39
  (Zaher & Green 2010; Wohlgemuth et al. 2010). Both copying machines buy
  fidelity with slower forward steps for the wrong substrate (`checks/ribosome.py`).
- **Which polymerase is most efficient.** Ranked by fidelity bought per correct
  nucleotide discarded: T7 ($3.6\times10^4$ orders per unit loss) > Pol ε
  ($3$–$17\times10^3$) > Pol γ ($0.5$–$1.7\times10^3$). All get 67–83% of their
  proofreading selectivity from stalling (`checks/polymerases.py`).
- **Synthetases are the discard machine, and pay for it.** Their transfer step does
  not discriminate, so editing is pure discard: IleRS and LeuRS sit exactly on the
  Theorem 3 frontier, 100-1000 times less efficient than the polymerases.
- **Prediction for SARS-CoV-2.** Its exonuclease alone prefers matched ends
  ($F=1/43$), so the 13-21-fold fidelity it gives must come from stalling: the RdRp
  should extend a mismatched primer at most $4\times10^{-3}$ s⁻¹ (`checks/discard_machines.py`).
- **Stage shedding.** Above an error ratio $R^*\approx8.5$ ($m=3$, large $F$)
  the optimum leaves the chain. With the chain imposed, $J_c$ falls with $m$
  (0.175, 0.140, 0.119, 0.104 at $F=20$), as S5 expected; free, it rises.

```python
from hopfield.collapse import jmax_at_ratio
jmax_at_ratio(m=4, F=20.0, R=1.01)["J"]          # 1.06e-8; the law gives 1.08e-8
from hopfield.collapse import jc_multistart
jc_multistart(m=4, F=20.0, starts=24)["Jc"]     # 0.3324, about 10 s
```

## Verdict pipeline

`verdict.py` evaluates criteria fixed in advance (`CRITERIA`, not modified after
seeing the data) and prints the falsifiable prediction with its power estimate.

| | decides |
|---|---|
| S0–S5 | is saturation derivable from a finite budget? |
| A1–A2 | does the closed-form law match, with no free parameter? |
| E1–E3 | is epistasis derivable from the shared clock? |
| L1–L2 | does it agree with published data? |

Without a sweep: E1 passes ($|E-1| = 1.1\times10^{-16}$, fixed window), E2 passes
(0 negative cases in 20,000 draws), E3 passes, L1 passes ($E=3.75$, Morrison
1993), L2 passes. S5 is evaluated directly with `collapse.py` and fails; the
rest of saturation reports NO DATA until the sweep runs.

With the sweep (coarse 9,792 points, refine 6,384): A1 passes (0.76% largest
residual, no free parameter), A2, S2 and S3 pass; S0, S1, S4 and S5 fail. S0
fails on any finite grid because the excess over $F^{-m}$ vanishes as
$J_0^{1/(m-1)}$; S4 fails because the wall ends at a finite $J_c$, not a pole.
See THEORY.md, "The branch and bound sweep", and `data/dec2026/verdict_sweep.txt`.

## Conventions enforced in code

1. **Three-valued status.** An infeasible root relaxation proves impossibility; a
   branch and bound with no incumbent does not. `UNDETERMINED` never counts as
   infeasible, since that inflates the wall and creates spurious transitions.
2. **The wall is an interval.** It is bracketed between the largest eps proved
   infeasible and the smallest feasible eps. The proved side is rare, so the
   usable result is an upper bound decreasing with budget.
3. **The node sweep is the convergence check.** The estimate must decrease with
   budget and settle. Where the excess is comparable to the search bias, only the
   limit can be stated, not the shape. `aggregate.py` flags drift above 1%
   between the two largest budgets and fits only with the largest.
4. **No serial bisection.** The eps grid is dense and every point independent;
   the wall is read from the edge afterwards.

Feasibility must also be monotone in $\varepsilon$ and anti-monotone in $J_0$;
`aggregate.py` lists violations rather than averaging them.

## Layout

```
hopfield/core.py       Net (steady state, EPR, currents, exact covariance), convex sigma
hopfield/bb.py         McCormick + spatial branch and bound, three-valued status
hopfield/models.py     m-stage proofreading network + rate-space seeder
hopfield/analytic.py   closed-form saturation law and its check
hopfield/epistasis.py  shared clock, closed-form law, sign constraint
hopfield/literature.py published values with sources (none fitted)
hopfield/runner.py     evaluate one point, write its JSON (atomic, restartable)
run_sigp.py            the wall by signomial programming, parallel (preferred)
run_local.py           full branch-and-bound sweep, with progress and resume
run_point.py           single point, for debugging
make_tasks.py          grid as a text file, for external tools
aggregate.py           walls, monotonicity and convergence checks, fits
verdict.py             criteria fixed in advance, verdict and prediction
test/                  25 tests of the invariants (~55 s)
THEORY.md              derivations and status of every claim
env.sh, setup.sh       environment and one-command install
```

## Reproducibility

Every JSON records all parameters, the seed, the machine, and the Python and
NumPy versions. `env.sh` fixes `PYTHONHASHSEED` and limits BLAS to one thread.
`.gitignore` excludes `results/`, `tasks*.txt` and CSV files; archive sweeps
outside git.

## Before publishing

`LICENSE` and `CITATION.cff` contain author placeholders. `env.sh` has a
commented `module load` line. Add the funding acknowledgement.
