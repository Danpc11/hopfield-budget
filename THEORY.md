# Theory

The derivations behind the code, and an honest account of what each one rests
on. Every number quoted here is produced by the repository; the script that
produces it is named. A status table at the end says which results are proven,
which are measured, which are conjectures, and which have been retracted.

Notation follows the code: $m$ discriminating stages, discrimination factor $F$,
activity budget $A$, demanded throughput $J_0$.

---

## 1. Setting

A continuous-time Markov jump process on $n$ states with edge set $E$. For an
edge joining states $i$ and $j$, the one-way fluxes in the steady state are

$$f^{+}_{e}=\pi_i k_{ij},\qquad f^{-}_{e}=\pi_j k_{ji}$$

with $\pi$ the stationary distribution and $k_{ij}$ the rate from $i$ to $j$. The
net current and the traffic on that edge are $j_e=f^{+}_{e}-f^{-}_{e}$ and
$a_e=f^{+}_{e}+f^{-}_{e}$: the part that transports, and the part that churns.
The entropy production rate, in units of $k_B$, is the Schnakenberg sum

$$\sigma=\sum_{e}\bigl(f^{+}_{e}-f^{-}_{e}\bigr)\ln\frac{f^{+}_{e}}{f^{-}_{e}}$$

`hopfield/core.py` implements all of this exactly, including the long-time
current covariance through the reduced Drazin inverse rather than finite
differences.

---

## 2. Entropy production is convex in one-way fluxes

**Status: proven.**

Each term of $\sigma$ has the form $(x-y)\ln(x/y)$, the symmetrised relative
entropy of the pair. Relative entropy is jointly convex, so $\sigma$ is jointly
convex in $(\mathbf f^{+},\mathbf f^{-})$. This holds for any edge set; nothing
about the network enters.

The same function has a second form that shows what it is. With
$\tilde a_e=2\sqrt{f^{+}_{e}f^{-}_{e}}$ the geometric traffic and
$\xi_e=\ln(f^{+}_{e}/f^{-}_{e})$ the force on the edge,

$$\sigma=\sum_{e}\tilde a_e\,\varphi\!\left(\frac{j_e}{\tilde a_e}\right),
\qquad \varphi(s)=2s\,\mathrm{arcsinh}(s)$$

$\varphi$ is convex and even, so each term is the perspective of a convex
function and therefore jointly convex in $(j_e,\tilde a_e)$. The flux-force
relation implied by the same variables,

$$j_e=\tilde a_e\sinh(\xi_e/2)$$

is the hyperbolic-cosine gradient structure that Mielke, Peletier and Renger
derived for Markov jump processes from the large-deviation rate functional. So
the object being minimised is not an ad hoc cost: it is the dissipation
potential of the process.

Checked to $10^{-15}$ on random flux vectors, and joint convexity by 4000
midpoint tests, in `test/test_core.py`.

### Topology selection is free

**Status: proven, and checked against enumeration.**

Switching an edge off means $f^{+}_{e}=f^{-}_{e}=0$, which lies inside the
feasible set. So optimising over a complete candidate graph optimises over all
of its subgraphs at once. On $K_5$ with the throughput imposed between two fixed
nodes, the convex optimum agrees with the best of the 466 connected subgraphs to
$7\times10^{-9}$, and leaves seven of the ten edges active.

---

## 3. Two substrates: the bilinearity is intrinsic

**Status: proven for the two natural charts.**

Discrimination needs one machine and two substrates. Let the network carry a
right branch and a wrong branch sharing the free-enzyme state, with identical
rates except that every dissociation of the wrong substrate is faster by $F$. In
flux variables,

$$f^{+}_{e,W}=v_{i}\,f^{+}_{e,R},\qquad
f^{-}_{e,W}=v_{j}\,F^{\delta_e}\,f^{-}_{e,R}$$

with $v_k=\pi_{W(k)}/\pi_{R(k)}$ the population ratio at bound state $k$, and
$\delta_e=1$ on edges that dissociate into the free enzyme. The error is exactly
$\varepsilon=v_m$, so the functional requirement is **linear** in $\mathbf v$.
The sharing constraint is **bilinear** in $(\mathbf v,\mathbf f)$.

Moving to logarithmic flux variables makes the sharing constraint affine, and
destroys the convexity of $\sigma$: the smallest Hessian eigenvalue is $-121$ on
the modest box $[-2,2]^{2}$ per edge, and grows in magnitude with the box.

Between the two natural coordinate systems there is none in which the
dissipation functional and the sharing constraint are simultaneously convex. The
bilinearity is a property of "one machine, two substrates", not of the writing.

---

## 4. Certified global optima

**Status: method, standard.**

The objective is convex and only the coupling is bilinear, which suits spatial
branch and bound with McCormick envelopes. For $w=v_k f$ on a box, the four
McCormick inequalities give the convex hull of the product; they are exact at
the corners and relaxed inside, so they tighten as the box shrinks. Replacing
each product by its envelope leaves a convex program whose value lower-bounds
the true optimum on that box. Upper bounds come from fixing $\mathbf v$, which
makes the products affine.

Two points of practice, both of which produced wrong results before being handled
explicitly:

**The node status is three-valued.** An infeasible root relaxation proves
impossibility. A branch and bound that finds no incumbent proves nothing.
Treating the second as the first inflates the error floor and manufactures
transitions that do not exist.

**Missing an incumbent always biases the floor upward**, so the estimate must
decrease with the node budget and settle. Measured directly: at two
representative throughputs the floor fell by 3.2% and 2.3% from 15 to 30 nodes,
and by a further 0.8% from 30 to 60. That sets the residual bias at about one
per cent, and it matters later.

---

## 5. Closed form for $m=2$

**Status: derived, and matched by two independent numerical routes.**

### Stationary weights

By the matrix-tree theorem the unnormalised weight of state $i$ is

$$\rho_i=\sum_{T\in\mathcal{T}}\ \prod_{(u\to w)\in T_{\to i}}k_{uw}$$

summed over spanning trees of the undirected graph, each oriented towards $i$.
Every $\rho_i$ is a posynomial in the rates, and $\pi_i=\rho_i/\sum_l\rho_l$.
Verified against the exact steady state to $10^{-12}$ for $m=2$ and $m=3$.

### The error

Take $m=2$, so each branch is a triangle on the free enzyme and two bound
states. The architecture that minimises the error has no direct binding to the
checked state and no back-stepping, which one can read off the tree sums term by
term. With $r=b_1/a_2$ the ratio of the rejection rate at the first checkpoint to
the forward rate out of it,

$$\varepsilon(r)=\frac{1+1/r}{F\,(F+1/r)},\qquad
v_{1}(r)=\frac{1+r}{1+Fr}$$

$\varepsilon\to F^{-2}$ as $r\to\infty$, and $\varepsilon\to F^{-1}$ as $r\to0$.

### The traffic

The net current is the same on the three edges of the cycle, so the traffic per
edge follows from $\pi_2 b_3=J$ and $\pi_1 a_2=J$:

| | $(0,2)$ | $(1,2)$ | $(0,1)$ |
|---|---|---|---|
| right branch | $J$ | $J$ | $J(1+2r)$ |
| wrong branch | $\varepsilon F J$ | $v_1 J$ | $J(1+r)+JrFv_1$ |

The wrong branch is not negligible. Its binding flux is identical to the right
branch, since the two share both the rate and the source state, and its
dissociation flux is $v_1\pi_1 F b_1$, which equals the right-branch value
whenever $v_1\to1/F$. The enzyme spends as much turnover rejecting wrong
substrates as processing right ones, which is what proofreading is. Collecting
the six contributions,

$$L(r)\equiv\frac{A}{J}=(3+2r)+(1+r)+rFv_{1}(r)+v_{1}(r)+\varepsilon(r)F$$

Because the budget is saturated at the optimum, $L=A/J_0$ is fixed by the
operating point. Invert $L(r)=A/J_0$ for $r$, substitute into $\varepsilon(r)$,
and the error floor follows with **no adjustable parameter**.

### Collapse: $L(r)$ is not monotone

Setting $r=0$ gives $L=2(m+1)=6$, twice the cycle length, because both branches
then carry the full current on every edge. That is **not** the minimum.

Using $\varepsilon(r)F=v_1(r)$, which follows from the two expressions above, and
writing $u=Fr$,

$$L(u)=4+3r+(1+r)\frac{u+2}{1+u}\;\simeq\;5+\frac{1}{u}+\frac{4u}{F}$$

the second form for $u\gg1$ and to leading order in $1/F$. It has an interior
minimum at $u^{*}=\sqrt{F}/2$:

$$r^{*}=\frac{1}{2\sqrt{F}},\qquad
L_{\min}=5+\frac{4}{\sqrt{F}}+O(F^{-1}),\qquad
J_c=\frac{A}{L_{\min}}$$

A small rejection ratio suppresses the wrong branch, since $v_1<1$, and the
turnover saved there exceeds the cost of the futile cycle. **Proofreading is not
switched off at collapse; it is held at $r^{*}$.** For $F=50$ the effective
number of stages therefore stops at $n_{\rm eff}=1.308$, not at 1.

| $F$ | $r^{*}$ | $1/(2\sqrt F)$ | $L_{\min}$ | $5+4/\sqrt F$ | $J_c$ |
|---|---|---|---|---|---|
| 20 | 0.0590 | 0.1118 | 5.7218 | 5.8944 | 0.1748 |
| 50 | 0.0500 | 0.0707 | 5.5000 | 5.5657 | 0.1818 |
| 200 | 0.0303 | 0.0354 | 5.2671 | 5.2828 | 0.1899 |
| $10^{4}$ | 0.00490 | 0.00500 | 5.0397 | 5.0400 | 0.1984 |

The asymptotic form is accurate to 1.2% at $F=50$ and 0.1% at $F=10^{4}$; the
code uses the numerical minimum through `r_star()`. At $F=50$, $A=1$ it gives
$J_c=0.1818$, against $0.182$ from an independent free fit of the numerical
curve made before the derivation existed.

### What was retracted

An earlier version of this document and of the README claimed

$$J_c=\frac{A}{2(m+1)}\quad\text{"exact and independent of }F\text{"},\qquad
\frac{J_c(m{=}3)}{J_c(m{=}2)}=\frac{6}{8}=0.75$$

That is wrong. It used $L(0)$ instead of $\min_r L(r)$, which puts the collapse
point about 5% too low at $F=20$ and 9% too low at $F=50$. The ratio 0.75 was a
consequence of the same error and does not survive it. There is currently **no**
prediction for how $J_c$ scales with $m$: the traffic count of the table above
has to be redone stage by stage, and that has not been done.

`run_sigp.py` aborts if it finds an `analytic.py` without `r_star`, and the CI
asserts $L_{\min}(F)<6$, so this particular mistake cannot come back silently.

### Agreement with the numerics

Against the certified branch and bound at $m=2$, $F=50$, with nothing fitted:

| $J_0$ | law | numerics | residual |
|---|---|---|---|
| $5\times10^{-3}$ | 1.0201 | 1.020 | $+0.01\%$ |
| $2\times10^{-2}$ | 1.0870 | 1.088 | $-0.09\%$ |
| $4\times10^{-2}$ | 1.1955 | 1.205 | $-0.79\%$ |
| $8\times10^{-2}$ | 1.5192 | 1.538 | $-1.22\%$ |
| $1.3\times10^{-1}$ | 2.4393 | 2.460 | $-0.84\%$ |

All within 1.3%. The residuals are systematically **negative** by about one per
cent, which is exactly the search bias measured in section 4: a branch and bound
that misses an incumbent reports the wall too high. The law is the true wall and
the numerics sit just above it. That sign is checked as a test, not just
observed.

---

## 6. The signomial route

**Status: method, standard; reproduces the law to four decimals.**

The flux formulation carries a bilinearity, and at small $\mathbf v$ the positive
cone becomes empty in the directions the branch and bound explores. At $m=3$ that
made every point come out undetermined, which is a search failure and not
physics.

The matrix-tree theorem removes $\mathbf v$ from the problem. In terms of the
rates, the error, the throughput and the traffic are all ratios of posynomials,

$$\varepsilon=\frac{\rho_{W(m)}}{\rho_{R(m)}},\quad
J=\frac{\rho_ik_{ij}-\rho_jk_{ji}}{Z},\quad
A=\frac{\sum_e(\rho_ik_{ij}+\rho_jk_{ji})}{Z},\qquad Z=\sum_l\rho_l$$

so the problem is a signomial program, and the classical way to solve one is
condensation. At a point $x_0$ in log-rate coordinates, a posynomial
$p(x)=\sum_k c_k e^{\mathbf a_k\cdot x}$ admits the monomial lower bound

$$\ln\hat p(x)=\ln p(x_{0})+\Bigl(\textstyle\sum_k u_k\mathbf a_k\Bigr)\cdot(x-x_{0}),
\qquad u_k=\frac{c_ke^{\mathbf a_k\cdot x_{0}}}{p(x_{0})}$$

from the arithmetic-geometric mean inequality, tight at $x_0$. Replacing the
posynomial on the right of each inequality by $\hat p$ makes every step a
geometric program, convex in the log-rates, and any solution it returns is
feasible for the original problem.

Four implementation points, each of which was a failure before it was a fix:

**Continuation must sweep both ways.** Going up in $J_0$ only, the early points
keep whatever local optimum the random starts found while later ones inherit
better solutions, and the computed floor *decreases* with throughput, which is
impossible.

**An auxiliary ladder is needed near collapse.** Random starts almost never land
in the feasible set there, so asking only for throughputs near $J_c$ leaves the
first phase with nothing and the chains with no seed. The ladder is spaced in
$\log(J_c-J_0)$, not in $\log J_0$: near the pole the error floor depends on the
distance to collapse, and a grid geometric in $J_0$ puts its largest step exactly
where the problem is most sensitive.

**Merge repeated exponents.** The traffic posynomial has one term per (edge,
spanning tree) pair, about 6000 at $m=3$; merging brings it to 528 and one solve
from tens of seconds to 1.4 s.

**Work in log space.** Evaluating $\sum_k c_k e^{\mathbf a_k\cdot x}$ directly
overflows at $m=4$, where the tree monomials reach degree four over log-rates of
order nine. `log_value` uses log-sum-exp and condensation computes its weights as
$\exp(\ln c_k+\mathbf a_k\cdot x_0-\ln p)$.

Validation at $m=2$: 23 points at $F=50$ and 30 at $F=20$, all monotone, agreeing
with the closed-form law to 0.00–0.08%, reaching 92% of the collapse throughput
where $\varepsilon$ has already risen fourfold over the Hopfield barrier. Two
methods sharing only the physical model, agreeing to four decimals, is the
strongest check available on section 5.

---

## 7. Epistasis as a second-moment effect

**Status: identity exact; the biological identification is a hypothesis.**

Two repair systems in series are usually assumed to multiply. With $\alpha$ and
$\beta$ the probabilities that an error escapes the first and the second, the
deviation from multiplicativity is

$$\mathcal{E}\equiv\frac{\mu_{0}\,\mu_{AB}}{\mu_{A}\,\mu_{B}}
=\frac{\langle\alpha\beta\rangle}{\langle\alpha\rangle\langle\beta\rangle}
=1+\frac{\mathrm{Cov}(\alpha,\beta)}{\langle\alpha\rangle\langle\beta\rangle}$$

where $\mu_0,\mu_A,\mu_B,\mu_{AB}$ are the error rates with neither, either and
both systems removed. This is an identity, not a model.

If the two systems race against a common clock, the heterogeneity of that clock
generates the covariance by itself. With $\gamma$ the rate at which the shared
window closes and $r_1,r_2$ the two repair rates,
$\alpha=\gamma/(\gamma+r_1)$ and $\beta=\gamma/(\gamma+r_2)$, and to second order

$$\mathcal{E}-1\simeq\mathrm{CV}^{2}(\gamma)\,(1-\alpha)(1-\beta)$$

Three consequences, all tested:

- A **fixed** window gives $\mathcal{E}=1$ to machine precision
  ($|\mathcal E-1|=1.1\times10^{-16}$): multiplicativity is exact.
- A shared clock can only give $\mathcal{E}>1$. Over 20 000 random draws the
  smallest value found was $1.000001$, none negative. The mechanism is therefore
  more constrained, and more falsifiable, than an account based on overlapping
  specificities, which admits either sign.
- The closed form matches the measurement to within 15.3% over random parameters.

In statistics this is a **shared frailty** effect, standard in survival analysis.
What is specific here is the identification of the shared clock with the finite
kinetic window of the replication fork, for which there is direct single-cell
evidence. That identification is a hypothesis, not a derivation.

### Comparison with published data

Morrison et al. (1993), yeast, same reporter: proofreading-deficient 130,
mismatch-repair-deficient 41, double $2\times10^{4}$, giving
$\mathcal{E}=3.75$. Super-multiplicative, consistent with the sign constraint.

Tumour mutational burden gives $\mathcal{E}\approx0.14$–$0.28$,
sub-multiplicative. That does **not** falsify the model: the predicted effect
along the replication-timing axis is 1.2–4.9%, while the observed between-genotype
deviation is 86%, seventeen times larger and of the opposite sign. TMB is an
accumulated burden censored from above by error-induced extinction, so it
measures censoring rather than repair kinetics. `verdict.py` checks this
explicitly as criterion L2.

### The falsifiable prediction

$$\mathcal{E}-1=\rho\,\mathrm{CV}(\alpha)\,\mathrm{CV}(\beta)=0.012\ \text{to}\ 0.049$$

with both coefficients of variation taken from published replication-timing
gradients and $\rho\le1$; no free parameter. Falsifiable twice over: by sign,
since a shared clock cannot give $\mathcal E<1$; and by size. It must be measured
**inside** one genome, resolved by replication timing, in ultramutated
POLE+MMRd tumours, and it needs whole genomes rather than exomes, because exons
sit in early-replicating open chromatin and squeeze the very axis being measured.

---

## 8. Relation to the force bounds

Owen, Gingrich and Horowitz bound the discriminatory index of a proofreading
scheme by the cycle affinity, $|\nu-1|\le(m-1)\tanh(F_{E\leftrightarrow ES}/4)$,
so that enough driving recovers all $m$ stages. That bound is on the
**force**. Section 5 says the recovery is unreachable at finite throughput,
however large the driving, because the constraint is on the **activity**.

On a single-cycle graph the two statements are the two factors of the same
product, since Schnakenberg's formula reduces to $\sigma=J\,\Delta\mu$: the
published bound constrains $\Delta\mu$, and ours constrains what the pair
$(J,\Delta\mu)$ can be at fixed activity. They are companions, not competitors.

---

## 9. Status

| Result | Status | Evidence |
|---|---|---|
| $\sigma$ jointly convex in one-way fluxes | proven | identity; 4000 midpoint tests |
| Perspective and cosh forms | proven | verified to $10^{-15}$ |
| Topology selection free | proven | $K_5$ against 466 subgraphs, $7\times10^{-9}$ |
| Bilinearity intrinsic to two charts | proven | Hessian eigenvalue $-121$ |
| $\varepsilon(r)$, $v_1(r)$, $L(r)$ for $m=2$ | derived | matrix-tree, term by term |
| $r^{*}=1/(2\sqrt F)$, $L_{\min}=5+4/\sqrt F$ | derived | asymptotic; numerical minimum in code |
| $J_c=A/L_{\min}$ | derived | $0.1818$ at $F=50$ vs $0.182$ free fit |
| Law matches numerics, no free parameter | measured | 53 points, two $F$, 0.00–1.3% |
| Residual bias is the search bias | measured | sign negative, magnitude 1% |
| Epistasis identity and sign constraint | proven | 20 000 draws, none negative |
| Shared clock is the replication window | hypothesis | single-cell evidence, not derived |
| $m=3$ wall approaches $1/F^{3}$ | measured | 1.0038 at $J_0=10^{-6}$; the 1.075 plateau was the $\pm9$ box |
| $J_c=A\max_x(\text{fwd}-\text{bwd})/\text{traffic}$ | derived | homogeneity; reproduces $A/L_{\min}$ at $m=2$ to $10^{-5}$ |
| $J_c$ rises with $m$ (S5 fails) | measured | 0.1748, 0.3175, 0.3324 for $m=2,3,4$ at $F=20$ |
| Approach law $\varepsilon F^m-1\simeq(m-1)(1-\tfrac1F)(4J_0/A)^{1/(m-1)}$ | derived (achievability), all $m$ | exact series design, `hopfield/series.py` |
| Series design is the global optimum below $R^*$ | measured | full template equals series to $10^{-8}$, $m=2,3,4$ |
| Product inequality $h\le\prod(1-a_i)$ (Lemma 1) | proven | induction on killing states; adversarial audit, worst $3\times10^{-15}$ |
| $\varepsilon F^m\ge(1-c\zeta^{1/(m-1)})^{-(m-1)}e^{cb}$ (Theorem 1) | proven, all $m$ | equality for the series design |
| Converse for released current, $J_{\rm rel}\le\tfrac A4G(R)$ | proven, all $m$, all $R$ | Theorem 2 |
| $\varepsilon F^m\ge(1-c\,h^{1/(m-1)})^{-(m-1)}$, $h=P(\text{reach }m)$ (Theorem 3) | proven, all $m$, all $R$ | exact hazard identity |
| Last checkpoint: $\theta/s\le F(R-1)/(F-R)$ (Theorem 4) | proven | |
| Converse for productive-edge $J$ (Theorem 5) | proven, all $m$ | $J\le\tfrac A4G(R)[1+O(\delta^2)]$ |
| Stalling: error enters as $F\to F\max_iS_i$ (Theorem 6) | proven | exact for uniform $S$; `checks/stalling.py` |
| Stalling: $J$ and $A$ both fall, $J/A$ rises (Theorem 6) | proven at $m=2$ (exactly flat), measured for $m\ge3$ | `checks/stalling.py` |
| T7 exonuclease: discard alone caps the gain at 1.25 | derived from data | observed ~$10^4$ needs stalling; `checks/t7.py` |
| Ribosome: discard alone caps each step at 1.04–2.9 | derived from data | observed 18–39; `checks/ribosome.py` |
| Polymerases: T7 > Pol ε > Pol γ in fidelity per correct nucleotide lost | derived from data | all 67–83% stalling; `checks/polymerases.py` |
| Synthetase editing sits on the Theorem 3 frontier | derived from data | 40–480 orders per loss; `checks/discard_machines.py` |
| SARS-CoV-2: mismatch extension ≤ $4\times10^{-3}$ s⁻¹ | prediction | ExoN alone has $F=1/43$ |
| Efficiency-plane law $G=1+(F_{\rm eff}-1)\ell$, $J=k_b(F_{\rm eff}-G)/(F_{\rm eff}-1)$ | proven (exact per checkpoint; bound for any network) | = Ehrenberg's measured linear trade-off, with $d=F\,S$; `checks/efficiency_law.py` |
| T4 antimutators move up one line of fixed $F_{\rm eff}$ | consistent (qualitative) | Gillin & Nossal 1976; Clayton 1979 numbers needed |
| Ribosome mutants: ram loses $F$ (26× lower $F_{\rm eff}$); res raises $F_{\rm eff}$ and loss, pays in time | measured (Zaher & Green 2010), §13 | `checks/ribosome_variants.py` |
| Time price of a stall $\eta\tau_W/\tau_R$: ribosome 0.3–0.5, polymerases 27–137 | measured, §13 | `checks/time_cost.py` |
| Optimal loss $\ell^*=\sqrt{\eta(G-1)/(G F_{\max} c)}$ | model (closed form checked numerically to 5%) | `checks/optimal_loss.py` |
| RNA Pol III: stall share 0.85, discard cap 1.01, gain 880 (= authors' 0.9e3) | measured (Alic 2007), §14 | `checks/rnap.py` |
| E. coli RNAP rC·dT: cleavage $F\approx1$ ⇒ proofreading must be stall | prediction, §14 | Esyunina 2016 |
| Stage shedding above $R^*=\varepsilon F^m$ | measured | $R^*\approx7.1,7.9,8.4$ ($m=3$; $F=20,50,\ge200$); $15.0,17.2$ ($m=4$) |
| Mandatory chain: $J_c$ falls with $m$ | derived + measured | 0.1748, 0.1402, 0.1190, 0.1041, 0.0928 ($m=2..6$, $F=20$) |
| Sweep verdict (coarse 9,792 + refine 6,384 points) | measured | A1, A2, S2, S3 pass; S0, S1, S4, S5 fail; `data/dec2026/verdict_sweep.txt` |
| $J_c=A/2(m+1)$, ratio $0.75$ | **retracted** | used $L(0)$, not $\min_r L(r)$ |

### The three open items, settled (December 2026)

**Does the $m=3$ wall reach $1/F^{3}$? Yes.** The plateau at 1.075 seen below
$J_0=10^{-4}$ (flat to four decimals from $10^{-6}$ to $10^{-4}$) is an artefact
of the log-rate box $[-9,9]$ in `wall_sigp`: at small throughput the optimum
wants rate ratios beyond $e^{18}$. With the box widened the ratio falls, and it
saturates at $\pm20$ ($\pm26$ gives the same value to five digits):

| $J_0$ | box $\pm9$ | box $\pm14$ | box $\pm26$ |
|---|---|---|---|
| $10^{-4}$ | 1.0750 | | 1.0392 |
| $10^{-5}$ | 1.0750 | 1.0126 | 1.0121 |
| $10^{-6}$ | 1.0750 | | 1.0038 |
| $10^{-7}$ | | 1.0050 | 1.0012 |

The same check at $m=2$ goes from 1.0011 to 1.00004. Below $10^{-7}$ the excess
stops falling at about $10^{-3}$ and is not monotone (1.0013 at $10^{-9}$, 1.0009
at $10^{-8}$), which is the noise floor of 32 random starts, not a floor of the
wall. At $J_0\ge2\times10^{-3}$ the box moves the wall by less than 0.6%
(1.2089 to 1.2019 at $2.08\times10^{-3}$, 14.06 to 14.03 at $0.115$), so the
earlier curve stands. Data in `data/dec2026/`, scripts in `checks/` (run from
the repository root).

**Exponent of the approach.** Over $10^{-6}$–$10^{-4}$, where the excess is above
the search noise, $\varepsilon F^{3}-1$ is 0.0038, 0.0121, 0.0392: slopes 0.50
and 0.51 per decade pair, so $\varepsilon F^3-1\approx 3.9\,J_0^{1/2}$ at $F=20$.

**Where is $J_c$, and how does it scale with $m$?** Every posynomial is
homogeneous in the rates, so $J_0Z\le\text{fwd}-\text{bwd}$ and
$\text{traffic}\le AZ$ hold together iff $J_0\le A(\text{fwd}-\text{bwd})/\text{traffic}$,
a scale-free ratio. Hence

$$J_c=A\max_x\frac{\text{fwd}(x)-\text{bwd}(x)}{\text{traffic}(x)},$$

an unconstrained smooth problem with no error constraint (`hopfield/collapse.py`,
L-BFGS from random starts, exact gradients). At $m=2$ it reproduces
$A/\min_rL(r)$ to $10^{-5}$ at $F=20$ and $F=50$. Any point it finds is feasible,
so for $m\ge3$ the value is a certified lower bound on $J_c$.

| $m$ | $J_c$, $F=20$ | $J_c$, $F=50$ | $\varepsilon F$ at $J_c$ |
|---|---|---|---|
| 2 | 0.1748 | 0.1818 | 0.49, 0.30 |
| 3 | 0.3175 $=1/(3+3/F)$ | 0.3268 | 1 (no proofreading) |
| 4 | 0.3324 | 0.3332 | 0.05, 0.02 |

$J_c$ goes **up** with $m$ and tends to $A/3$. Criterion S5 ("$J_c$ goes down
from $m=2$ to $m=3$") therefore **fails**, and the failure is certain, because
the $m=2$ value is exact and the $m=3$ value is a lower bound. The reason is the
topology: the template is the complete graph on $m+1$ states, so at $m=3$ the
productive step $(2,3)$ can be reached by $0\to2\to3$, skipping state 1. At
collapse the network does exactly that, with error $1/F$: it gives up
proofreading to carry current. Extra stages are optional shortcuts, not a longer
mandatory cycle. The signomial route confirms it independently: started from the
collapse point it finds feasible designs at $J_0=0.16$–$0.315$, all above
$J_c(m{=}2)$. The near-collapse sweep at $m=3$ (`data/dec2026/m3_nearJc.json`)
rises smoothly from 14.0 at $J_0=0.115$ to 32.0 at $0.16$ with no pole, which is
why the earlier pole fit returned the edge of its range, and why
$A/2(m+1)=0.125$ was never a bound on it.

A statement that S5 was meant to test, "a longer mandatory cycle collapses
earlier", needs a chain topology without the shortcut edges. That is a different
model, not a repair of this one, and is left out.

One convergence point is settled: at $J_0=2.083\times10^{-3}$ the $m=3$ wall is
1.2089 with 48 starts and 1.2089 with 300, so that value is converged and the
earlier figure of 4.8, obtained with three starts, was a search failure.

---

### The branch and bound sweep (December 2026)

The coarse stage (9,792 points) and a sized refine stage (6,384 points, span
1.25 around each coarse wall, log step 0.01, seeds 0 and 1; 2 h 26 min on 24
workers) gave 4,198 feasible, 264 proven infeasible and 1,922 undetermined
points in refine. `verdict.py`, with its criteria unchanged:

| | result | detail |
|---|---|---|
| A1 | PASS | $m=2$, $F=50$: largest residual 0.76% over 12 points, no free parameter |
| A2 | PASS | mean residual $-0.13\%$, biased low as the search bias predicts |
| S2 | PASS | drift 0.000 at both $m$ |
| S3 | PASS | Michaelis-Menten ruled out (implied $V$ spreads 36%, 135%) |
| S0 | FAIL | grid step 0.164 (log) against smallest excess 0.0077 ($m=2$), 0.249 ($m=3$) |
| S1 | FAIL | $m=3$, $F=50$ not monotone |
| S4 | FAIL | pole fit $R^2=0.917$ ($m=2$), $0.129$ ($m=3$) |
| S5 | FAIL | direct, `collapse.py` |

S0 cannot pass on any finite grid, and this is now understood: by the approach
law the excess $\varepsilon F^m-1$ goes to zero as $J_0^{1/(m-1)}$, so the
smallest excess measured shrinks with the lowest $J_0$ sampled. The guard does
what it was written to do (it says the grid quantises the low-$J_0$ walls), and
the continuous inverse wall `collapse.jmax_at_ratio` replaces the grid where
resolution matters. S4 fails because the wall is not a pole: at $m=2$ it ends at
the finite $J_c=A/L_{\min}$ with $L(r)$ non-monotone, and at $m\ge3$ the
optimum reaches $J_c$ at finite $\varepsilon$ (stage shedding, $\varepsilon\to1/F$).
S1 at $m=3$ is consistent with shedding being a discrete change of path seen
through branch and bound points that are not all converged; it is not claimed
either way. The pole and monotone-stage pictures that S1 and S4 encode are
therefore replaced by the approach law and stage shedding of section 10.

## 10. The approach law

**Status: achievability derived for every $m$ (an explicit design attains the
law, exactly). The converse, that nothing beats that design, is proven for
every $m$ (see "The converse, proven").**

$$\boxed{\;\varepsilon_{\min}(J_0)=F^{-m}\Bigl[1+(m-1)\bigl(1-\tfrac1F\bigr)\Bigl(\frac{4J_0}{A}\Bigr)^{1/(m-1)}+\dots\Bigr]\;}$$

equivalently, at error $\varepsilon=(1+\delta)F^{-m}$ the largest throughput the
budget carries is

$$J_{\max}(\delta)=\frac{A}{4}\left[\frac{\delta}{(m-1)(1-1/F)}\right]^{m-1}.$$

Each extra stage makes the approach to the Hopfield limit slower: linear in $J_0$
for $m=2$, square root for $m=3$, cube root for $m=4$. The last factor of $F$
is the most expensive one in throughput.

### Exact at $m=2$

From section 5, $\varepsilon F^2=(1+1/r)/(1+1/(Fr))$, so
$\delta=(1-1/F)/r+O(r^{-2})$, and $L(r)=4r+O(1)$: every rejected right
substrate costs one binding and one discard in the right branch, and the wrong
branch turns over the same amount. Hence $L\delta\to4(1-1/F)$, which the closed
form reproduces (3.8000 at $F=20$, 3.9200 at $F=50$), and $J=A/L$ gives the law.

### Heuristic for general $m$

With $m-1$ discard checkpoints in series, checkpoint $k$ with rejection ratio
$r_k$ leaks a relative excess $(1-1/F)/r_k$, so
$\delta\simeq(1-1/F)\sum_k 1/r_k$. A right substrate must survive every
checkpoint, so the attempts per product, and with them the traffic, scale as
$L\simeq4\prod_k r_k$. Minimising $\prod r_k$ at fixed $\sum 1/r_k$ gives equal
allocation, $r_k=(m-1)(1-1/F)/\delta$, and the boxed law. What is not shown is
that the optimum over all rates of the complete template has this series
structure, nor that the constant stays exactly 4; both are what the
measurements below test.

### Measurement

The wall is read sideways: J and $\varepsilon$ are both scale-free, so
$J_{\max}(\varepsilon)=\max_x J(x)$ subject to $\varepsilon(x)\le\varepsilon$ is a
smooth problem in the log-rates (`collapse.jmax_at_ratio`, SLSQP with exact
gradients). Every point it returns meets the constraint, so it is a certified
lower bound on $J_{\max}$. It reproduces the $m=2$ closed form to $10^{-9}$ and
the $m=3$ signomial values, and runs at $m=4$ (34 172 terms) in about a minute,
where the signomial route does not. `checks/exponent_law.py`, data in
`data/dec2026/exponent_law.json`:

| $m$ | $F$ | $J/J_{\rm law}$ at $\delta=10^{-3}$ | $10^{-2}$ | $10^{-1}$ | local slope at small $\delta$ |
|---|---|---|---|---|---|
| 2 | 20, 50 | 0.999 | 0.987 | 0.887 | 1.00 |
| 3 | 20, 50 | 0.998 | 0.984 | 0.855 | 2.00 |
| 4 | 20, 50 | 0.998 | 0.979 | 0.818 | 3.00 |

The ratio tends to 1 linearly in $\delta$, the next order. One $m=4$ point
($F=20$, $\delta=10^{-3}$) needed 192 starts instead of 48; with 48 the search
returned $6\times10^{-17}$, a search failure, not a feature.

### The series design, exactly

The numerical optimum near the limit has a visible structure. At $m=3$,
$\delta=10^{-3}$, the rates form the chain $0\to1\to2\to3\to0$ with discards
$1\to0$ and $2\to0$, and both checkpoints carry the same rejection ratio,
$e^{7.55}\approx1900$, against $(m-1)(1-1/F)/\delta=1900$. At $m=4$ the chain is
$0\to2\to1\to3\to4$ (a relabelling) with three ratios $e^{7.96}\approx2860$
against 2850. `hopfield/series.py` writes this design down in closed form. With
the forward steps irreversible every transition is counted once, and

$$\varepsilon F^m=\prod_{k=1}^{m-1}\frac{1+r_k}{r_k+1/F},\qquad
\frac AJ=\frac{\bigl(1+\sum_k\rho^R_k+P_R\bigr)+\bigl(1+\sum_k\rho^W_k+P_W\bigr)}{P_R}$$

with $P_c=\prod_k(1+c\,r_k)^{-1}$ the pass probability and
$\rho^c_k=\prod_{j<k}(1+c\,r_j)^{-1}$ the probability of reaching checkpoint $k$
($c=1$ right, $c=F$ wrong). Per binding event each branch makes one binding,
one transition per checkpoint reached and one release if it passes; for large
$r_k$ that is two transitions per branch, so $A/J\to4\prod_k(1+r_k)$, which is
the 4 of the law. Equal $r_k$ minimise $\prod r_k$ at fixed $\sum1/r_k$, and the
law follows. Since the design is explicit, the law is **achievable for every
$m$**: $J_{\max}\ge J_{\rm law}(1+O(\delta))$.

**Converse, numerically.** The optimum over all rates of the complete template
(`collapse.jmax_at_ratio`) equals the best series design to $10^{-8}$ at every
point of the scan ($m=2,3,4$; $F=20,50$; $\delta=10^{-3}$ to $10^{-1}$; where it
differs, by at most $10^{-4}$, it is below, i.e. the search fell short). At $m=2$
the series design is the triangle of section 5 and reproduces its closed form.
The proof follows.

### The converse, proven

**Status: proven for every $m$, for the released current (exact at every error)
and for the productive-edge current the code optimises (up to a factor
$1+O(\delta^2)$). Every statement is audited adversarially by `checks/converse.py`
(`data/dec2026/converse.json`) and by two tests, one of them on near-limit
designs ($m=3,4$ at $F=20$ and $F=1000$, where the random search of the
audit rarely reaches $R<F$): no counterexample; the worst cases are at rounding
level ($3\times10^{-13}$).**

**Excursions.** The two branches meet only at the free state $0$, so the
stationary weights of each branch are those of the branch chain alone, rescaled
by $\pi_0$. Read every quantity per binding event, that is, per excursion from
$0$. The binding rate $k_0=\sum_j k_{0j}$ is the same in both branches. Per
excursion every branch makes at least two transitions (bind, leave). Hence

$$\text{traffic}\ \ge\ 4k_0 .\tag{C1}$$

The wrong branch is the right branch with every rate into $0$ multiplied by $F$,
that is, with every *discard* rate scaled by $y=F$. Write $y$ for a common factor
on all rates into $0$, and $t=\ln y$.

**Lemma 1 (product inequality).** Take any finite Markov chain with transient
states $S$. Its absorbing states are a discard ("kill"), targets, and states
that are neither (neutral). The chain may have any routing, cycles and
revisits. Let $h$ be the probability, from a given start, of absorption in a
target. Let $a_i=-\partial\ln h/\partial\ln d_i$ be its elasticity with respect
to the kill rate $d_i$ of state $i$. Then

$$h\ \le\ \prod_{i\in S}(1-a_i).$$

*Proof.* By induction on the number of states with $d_i>0$. If there are none,
$h\le1$ and every $a_i=0$. Otherwise, take a start $x$ with $d_x>0$. Let $p$ be
its probability of not being killed on one visit. Make $x$ absorbing, and let
$E$ and $\Lambda$ be the probabilities of then reaching a target or returning to
$x$, starting from the routing out of $x$. Then

$$h=\frac{pE}{1-p\Lambda},\qquad a_x=\frac{1-p}{1-p\Lambda},\qquad h=(1-a_x)\,\frac{E}{1-\Lambda}.$$

$E/(1-\Lambda)$ is the hitting probability of the same chain with $d_x=0$. That
chain has one fewer killing state, so by hypothesis
$E/(1-\Lambda)\le\prod_{i\ne x}(1-e_i)$, where its elasticities are
$e_i=-\partial_iE/E-\partial_i\Lambda/(1-\Lambda)$. In the original
chain $a_i=-\partial_iE/E-p\,\partial_i\Lambda/(1-p\Lambda)$. Since
$\partial_i\Lambda\le0$ and $p/(1-p\Lambda)\le1/(1-\Lambda)$, we get
$a_i\le e_i$, and the claim follows. A start distribution $w$ reduces to single
starts. With $\lambda_j=w_jh_j/h$, concavity of $\ln(1-\cdot)$ gives
$\prod_i(1-a_i)\ge\prod_jh_j^{\lambda_j}$, and $\sum_j\lambda_j\ln(h_j/h)=
\mathrm{KL}(\lambda\Vert w)\ge0$. $\square$

The series design attains Lemma 1 with equality. So does any single checkpoint
revisited geometrically. A non-Markov revisit pattern can violate it (two
deterministic visits give $z^2>2z-1$), so the Markov property is essential.

**Lemma 2 (differential inequality).** Scale every kill rate by $y$, and let $n$
be the number of transient states. With $\kappa=-d\ln h/dt=\sum_ia_i$, Lemma 1
and AM-GM give

$$\kappa\ \le\ n\bigl(1-h^{1/n}\bigr).$$

**Theorem 1 (quantitative Hopfield bound; every $m$, every design).** Let $\zeta$
be the probability that a binding event in the right branch ends by release
from $m$. Let $b$ be the probability that it is discarded after reaching $m$,
conditional on reaching it. Then

$$\boxed{\;\varepsilon F^m\ \ge\ \bigl(1-c\,\zeta^{1/(m-1)}\bigr)^{-(m-1)}\,e^{\,c\,b},\qquad c=1-\tfrac1F.\;}$$

*Proof.* The occupancy of $m$ is the release flux over the release rate, so
$\varepsilon=\zeta(F)/(F\zeta(1))$, where $\zeta(y)$ is computed with all rates
into $0$ scaled by $y$. Then
$\ln(\varepsilon F^m)=\int_0^{\ln F}\bigl[(m-1)+d\ln\zeta/dt\bigr]dt$. Treat
release as a target, so that $m$ is a transient state that does not kill. Then
$d\ln\zeta/dt=-\sum_{i<m}a_i+b(t)$, where $b(t)$, the elasticity with respect
to the release rate, equals the probability of being discarded after reaching
$m$. By Lemma 2 with $n=m-1$, the integrand is at least
$(m-1)\zeta_t^{1/(m-1)}+b(t)$.

For the first term, $u=\zeta_t^{1/(m-1)}$ obeys $(\ln u)'\ge-(1-u)$. So the
odds $u/(1-u)$ fall no faster than $e^{-t}$, which is the logistic comparison.
Integrated, this gives $(m-1)\ln[1/(1-cu_0)]$.

For the second term, raising $y$ raises the odds of release per visit to $m$
at most linearly, and can only lower the chance of returning. Hence
$b(t)\ge e^{-t}b(0)$, and $\int_0^{\ln F}b\,dt\ge c\,b$. $\square$

Equality holds for the series design with equal ratios. There $b=0$, every
step of the chain of inequalities is tight, and equal ratios stay equal under
the scaling. This is checked to $3\times10^{-15}$.

**Theorem 2 (converse for the released current; every $m$, every $\varepsilon$).**
Let $J_{\rm rel}=k_0\zeta$ be the rate at which right product is released. By
(C1) and Theorem 1,

$$\frac{J_{\rm rel}}{A}\ \le\ \frac14\,G(R),\qquad
G(R)=\Bigl[\frac{1-R^{-1/(m-1)}}{1-1/F}\Bigr]^{m-1},\quad R=\varepsilon F^m .$$

Near the limit,
$G(1+\delta)=[\delta/((m-1)(1-1/F))]^{m-1}(1+O(\delta))$. This is the law, now as
an upper bound. Together with the series design it gives
$J_{\max}(\delta)=J_{\rm law}(\delta)\,(1+O(\delta))$. The bound is exact at every
$R$, not only asymptotically.

**The productive-edge current.** The code's $J$ is the net flux on $m-1\to m$.
Flux balance at $m$ gives

$$J=J_{\rm rel}-k_{0m}\pi_0+\sum_{k\le m-2}\mathrm{net}(m\to k).$$

At $m=2$ the sum is empty, so $J\le J_{\rm rel}$, and the converse holds for
$J$ exactly: $J\le (A/4)(1-1/R)/(1-1/F)$. **Section 5 is now a theorem, not a
reading of the tree sums.** At $m\ge3$ the sum carries laps
$m\to k\to\dots\to m-1\to m$ and deaths after $m$. The rest of this section
bounds both.

**An exact identity.** Let $Q$ be the right-branch excursion conditioned on
ending by release. Let $H$ be the expected *hazard* it accumulates, that is,
the sum over its visits of the probability of jumping to $0$ from the state
visited (discard at $i<m$, release at $m$). The kill elasticities of $\zeta$
are $s_i\,\mathbb E^Q N_i$, and its release elasticity is
$1-\sigma\,\mathbb E^QN_m$. Hence

$$\ln(\varepsilon F^m)=\int_0^{\ln F}\bigl(m-H(t)\bigr)\,dt .$$

Split $Q$ at its visits to $m$:

- *Entry*, from binding to the first visit of $m$. Its law is the walk
  conditioned to reach $m$. Its hazard is $\sum_ia_i^h$, where $a_i^h$ are the
  elasticities of $h=P(\text{reach }m)$.
- *Return excursions*, which leave $m$ and come back. Under $Q$ these are
  geometric in number, with mean $x\lambda/(1-x\lambda)$. Here $x$ is the
  probability of leaving $m$ without release and $\lambda$ the probability of
  returning. Lemma 1 bounds the hazard of one return excursion by $-\ln\lambda$.
- *The visits to $m$*, with total hazard $\sigma\,\mathbb E^QN_m=1-b$.

Since $b=x(1-\lambda)/(1-x\lambda)$ and $\lambda(-\ln\lambda)\le1-\lambda$, the
return excursions add at most $b$. So $H\le\sum_ia_i^h+1$, and

$$m-H(t)\ \ge\ (m-1)-\sum_{i<m}a_i^h(t).\tag{C2}$$

**Theorem 3 (in terms of $h$; every $m$, every design, every error).** Let $h$
be the probability that a binding event reaches $m$. Then

$$\varepsilon F^m\ \ge\ \bigl(1-c\,h^{1/(m-1)}\bigr)^{-(m-1)} .$$

*Proof.* Apply Lemma 2 to the hitting problem in (C2). This gives
$m-H\ge(m-1)h_t^{1/(m-1)}$, and the same comparison as in Theorem 1 finishes
the proof. $\square$ Since $\zeta\le h$, this is stronger than the first factor
of Theorem 1.

**Theorem 4 (the last checkpoint is forced to be strong).** Let $s$ and
$\theta$ be the per-visit probabilities that state $m-1$ discards or crosses to
$m$. Then, for $R<F$,

$$\frac{\theta}{s}\ \le\ \frac{F(R-1)}{F-R} .$$

*Proof.* Each $a_i^h\le1$, so (C2) gives $m-H\ge1-a^h_{m-1}$. Moreover
$a^h_{m-1}\le P_{m-1}(\text{discarded at }m-1\text{ before reaching }m)\le
s/(s+\theta)$. Under the scaling, $s/\theta$ grows as $e^t$. So
$\ln R\ge\int_0^{\ln F}dt/(1+e^t s/\theta)=\ln[F(1+s/\theta)/(1+Fs/\theta)]$.
Solve for $\theta/s$. $\square$

Near the limit $\theta/s\le\delta/c+O(\delta^2)$: at the last checkpoint every
crossing competes with about $c/\delta$ discards, whatever the topology.

**Theorem 5 (converse for the productive-edge current; every $m$).** For
$1\le R<F$,

$$\frac{J}{A}\ \le\ \frac14\,G(R)\Bigl[1+\frac{\ln R}{c}\,\frac{F(R-1)}{F-R}\Bigr] .$$

*Proof.* Per excursion, the net number of crossings $m-1\to m$ is at most one
crossing before $m$ is first reached, plus the crossings afterwards. Every
crossing after the first visit to $m$ starts from a visit to $m-1$. At such a
visit the discard and the crossing compete with probabilities $s$ and $\theta$.
At most one discard happens, and only if the walk dies after reaching $m$,
which has probability $hb$. Hence
$J/k_0\le h\,(1+b\,\theta/s)$. Use (C1), Theorem 3 ($h\le G(R)$), Theorem 1
($b\le\ln R/c$) and Theorem 4. $\square$

The correction is $1+\delta^2/c^2+O(\delta^3)$, so
$J_{\max}(\delta)=J_{\rm law}(\delta)\,(1+O(\delta))$ for the current the code
optimises, for every $m$. **The converse is complete.** Laps
($m\to k\to\dots\to m-1\to m$) needed no separate lemma. Each lap ends in a
crossing from $m-1$, and near the limit each crossing there is outnumbered by
discards. A cluster of states that "bounce" with $m$ cannot make the last
checkpoint look strong without also making it strong per visit.

**What the theorems say.** Under a fixed activity budget, each binding event
costs at least four transitions, and it reaches $m$ with probability at most
$G(R)$. These are purely kinetic statements: they hold for every rate set on
$m+1$ states, cycles included. The error ratio fixes how much of that
probability the machine may keep, and the series design keeps all of it.

### Stage shedding

The series design stops being optimal at a sharp error ratio $R^*=\varepsilon
F^m$. Above it the optimum leaves the chain and, at collapse, runs the shortcut
of section 9. Located by continuation downward in $R$ from a shed solution
(`checks/shedding_onset*.py`), since random starts miss the shed branch close to
the onset:

| $m$ | $F=20$ | $F=50$ | $F=200$ | $F=10^3,10^4$ |
|---|---|---|---|---|
| 3 | 7.1 | 7.9 | 8.35 | 8.47 |
| 4 | 15.0 | 17.2 | | |

Below $R^*$ the gap to the series design is below $10^{-12}$; above it, it grows
continuously from zero (2% at $R=10$, $m=3$, $F=20$). At $m=3$ the onset tends
to a constant near 8.5 as $F\to\infty$: the machine starts giving up a stage when
its error is about eight times the Hopfield limit, whatever the discrimination.
At $m=2$ there is no shedding; the series design is optimal up to $J_c$.

### The mandatory chain

If the shortcut is forbidden, the series design is the whole story and its
collapse point is $\max_r A/L(r)$:

| $m$ | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| $J_c$, $F=20$ | 0.1748 | 0.1402 | 0.1190 | 0.1041 | 0.0928 |
| $J_c$, $F=50$ | 0.1818 | 0.1485 | 0.1271 | 0.1116 | 0.0996 |

$J_c$ falls with $m$, and $A/J_c$ grows almost linearly. This is the statement
criterion S5 had in mind, and it holds for a mandatory cycle. On the complete
template it fails (section 9) precisely because of shedding: a longer mandatory
cycle collapses earlier; an optimal machine never lets it.

### What it predicts

The exponent counts the stages: if the error of a proofreading enzyme is measured
against its throughput under a fixed activity budget, $\varepsilon/\varepsilon_{\min}-1
\propto J^{1/(m-1)}$ reads off the number of checkpoints in use. Together with
section 9, where the optimal machine sheds stages near collapse, the picture is
of stages that cost nothing in capacity ($J_c$ rises towards $A/3$) and
everything in throughput when they are used to reach the limit.


## 11. Stalling, and DNA polymerase

### Theorem 6: stalling buys accuracy without spending activity

The template discriminates only by discard: every W rate into 0 is $F$ times the R
rate, every other W rate equals its R rate. Real proofreaders also *stall*: a
polymerase extends a mismatched primer far more slowly than a matched one. Let
the W branch keep the binding rates out of 0, multiply the discard rates by $F$,
and divide every other move out of bound state $i$ (to $j\ge1$), and the
product step out of $m$, by a stall factor $S_i\ge1$. Define the error by the
product fluxes, $\varepsilon=(\pi_W(m)/S_m)/\pi_R(m)$.

**Theorem 6.** (i) The stalled machine has exactly the **error** of the
discard-only machine with state-dependent discrimination $F_i=F S_i$. (ii) For a
discard-only machine with $F_i\le F_{\max}$, the error and the W traffic are at
least those with all $F_i=F_{\max}$. Hence $\varepsilon$ enters Theorems 1–5
with $F\to F_{\rm eff}=F\max_iS_i$, and exactly with $F\to FS$ when
$S_i\equiv S$.

*Proof.* (i) In W, the generator of the stalled machine is $Q'=DQ_F$, where
$Q_F$ is the generator of the discard-only machine with $F_i=FS_i$ and
$D={\rm diag}(1,1/S_1,\dots,1/S_m)$. The **unnormalised** weights satisfy
$w'=\pi_F D^{-1}$, so $w'_i=\pi_{F,i}S_i$ on bound states, and every
unnormalised flux $w'_iQ'_{ij}=\pi_{F,i}Q_{F,ij}$ is that of the discard-only
machine. The error is a ratio of two such fluxes, so the normalisation cancels
and (i) follows. (ii) Write the discard rate $F_{\max}k_{i0}$ as
$F_ik_{i0}+(F_{\max}-F_i)k_{i0}$: an extra killing clock. Coupled on the same
path, each W excursion from 0 is cut short at the first ring of the extra
clock, so its time in every bound state and its number of jumps can only fall.
The occupancy of $m$ relative to 0 and the W traffic are monotone in each
$F_i$. $\square$

**What the normalisation costs.** An earlier version of this section claimed
that the current and the traffic were unchanged as well. They are not, and the
error was to read $\pi'=\pi_FD^{-1}$ as a distribution. It is not one: it sums
to $Z=\sum_i\pi_{F,i}S_i>1$, and the stationary distribution is $w'/Z$. Dividing
by $Z$ is not free, and it does not divide R and W alike, because the two
branches share one normalisation: stalling raises the occupancy of the W bound
states, which takes weight from R and from 0. In one normalised chain both the
throughput and the activity fall, the activity by more, so

$$\frac{J}{A}\ \text{rises, and never falls.}$$

At $m=2$, where only one checkpoint stalls, $J/A$ is **exactly** unchanged; for
$m\ge3$ it rises strictly. With $m=4$, $F=20$, a discard rate one twentieth of
the advance rate and $S=10^4$: the throughput falls by 1.1%, the activity by
6.0%, their ratio rises by 5.2%, and the error falls 11.1 decades. Over $F$ from
5 to 100 and discard-to-advance ratios from 0.005 to 0.5 at $m=4$, the rise runs
from 0.007% to 23.7%, largest at small $F$ and a small discard rate.

This is the sense in which stalling is cheap: it costs time, not transitions,
and time is not the budget. It is not free in the fluxes.

Audit: `checks/stalling.py`. The closed form

$$\varepsilon=\left(\frac{e+x}{e+SFx}\right)^{m-1}\frac{u+x}{u+Fx}$$

is checked against an **exact rational** solve of the same chain, by Gaussian
elimination over `fractions.Fraction`, and agrees exactly over $m=2..5$,
$F=5..100$, $S=1..10^4$ and $x/e=0.005..0.5$. Exact arithmetic is used because
at large $S$ the error ratio falls below $10^{-40}$, which double precision
cannot resolve: a floating-point solve returns noise there, and a check built on
one passes while testing nothing. The $F_{\rm eff}=FS$ identity of (i) is checked
to $2\times10^{-15}$ on 300 random rate matrices with uniform and per-state
stalls, and the monotonicity of (ii) is never violated.

### T7 DNA polymerase

Rates from Dangerfield, Kirmizialtin & Johnson, *J. Biol. Chem.* 298:101627
(2022), doi:10.1016/j.jbc.2022.101627, 20 °C (Tables 3–5). A matched primer
moves to the exonuclease site at 0.023 s⁻¹ and is extended at about 400 s⁻¹, so
each checkpoint loses $r=5.8\times10^{-5}$ of correct product. A mismatch is
seen up to three positions back (`checks/t7.py`):

| position | $F_i$ (discard) | $S_i$ (stall) | stall share of $\ln F_iS_i$ | mismatch excised |
|---|---|---|---|---|
| n-0 | 126 | $1.6\times10^4$ | 0.67 | 0.992 |
| n-1 | 648 | $\ge4\times10^5$ | 0.67 | 1.000 |
| n-2 | 1348 | $\ge4\times10^5$ | 0.64 | 1.000 |
| n-3 | 317 | 84 | 0.43 | 0.61 |

The exonuclease improves fidelity by about $10^4$ (the paper's estimate:
200 from terminal excision, at least 50 from buried mismatches). With the
measured loss of correct product, $1.7\times10^{-4}$ over three checkpoints,
Theorem 3 caps what discard alone can give at **1.25**, even granting every
checkpoint the best discrimination, $F=1348$. Discard alone would need to lose
at least 4.5% of correct product, 260 times what T7 loses. With stalling,
Theorem 6 gives $F_{\rm eff}\ge2\times10^6$ and the cap rises to
$1.6\times10^6$, above what is observed.

So two thirds of the selectivity of T7 proofreading, on a log scale, is
stalling, and stalling is what lets it reach $10^4$ while losing one correct
nucleotide in six thousand. The time it costs is small: with about $10^{-5}$
mismatches per nucleotide, each held about 0.3 s, the enzyme spends about
$10^{-3}$ of a 300 nt/s run stalled. This is the content of the authors' own
remark that selectivity "is largely a function of stalling"; the theorems say
why it must be so: under an activity budget, discarding pays in correct
product, stalling only in time.

Caveats. One sequence context, in vitro, exonuclease-competent enzyme with
thioredoxin; the extension rates at n-1 and n-2 are upper limits, so $S$ there
is a lower bound; the loss $r$ is computed from rates, not measured as dNTP
turnover, which is the number that would test this directly.

### The ribosome: the same verdict

For one checkpoint, Theorem 3 reads: losing a fraction $\ell$ of right
substrate, discard alone improves the error at most $1+(F-1)\ell$, which for
small $\ell$ is $1+k_d^W/k_f^R$ (wrong discard rate over right forward rate),
whatever the right discard rate is (`checks/ribosome.py`).

| step (E. coli, Phe-tRNA on UUC) | observed gain | discard alone, at most | forward discrimination |
|---|---|---|---|
| initial selection, 20 °C$^a$ | 39 | 2.9 | GTPase 21× |
| proofreading, 20 °C$^a$ | ≥18 | 2.6 | peptide bond 12× |
| proofreading, 37 °C$^b$ | 18 | 1.04 | accommodation 650× |

$^a$ Zaher & Green, *Mol. Cell* 39:110 (2010), doi:10.1016/j.molcel.2010.06.009,
wild type, polymix 5 mM Mg²⁺. $^b$ Wohlgemuth, Pohl & Rodnina, *EMBO J.*
29:3701 (2010), doi:10.1038/emboj.2010.229.

The ribosome is not a Hopfield discard machine either: in both of its stages
most of the selectivity is a slower forward step for the wrong substrate
(induced fit), which by Theorem 6 costs no transitions. Johansson, Zhang &
Ehrenberg, *PNAS* 109:131 (2012), doi:10.1073/pnas.1116480109, measure a
linear trade-off between cognate efficiency and accuracy in initial
selection, $(k_{cat}/K_m)^c=k_a(d-A)/(d-1)$; for a single step our $m=2$ law
is likewise linear in the distance to the limit.

**What section 11 says.** In both copying machines with measured rates, the
fidelity that discard could buy at the measured loss of correct substrate is
1.04–2.9 per step, and what is observed is 18–$10^4$. The theorems explain the
choice: under a budget of transitions, discarding costs correct product at the
rate Theorem 3 fixes, while stalling costs only waiting time, and waiting is
spent almost entirely on the rare wrong substrate.

### Which polymerase proofreads most efficiently

With all four rates at the terminal checkpoint (exonuclease on matched and
mismatched ends, extension of matched and mismatched primers), every
single-checkpoint proofreader sits on the Theorem 3 frontier for its own
$F_{\rm eff}=FS$. They differ in how large an $F_{\rm eff}$ they build and how
much correct product they discard. The figure of merit is the fidelity bought per
correct nucleotide lost, $\log_{10}(\text{gain})/r$ (`checks/polymerases.py`):

| enzyme | extension (s⁻¹) | correct lost $r$ | $F$ | $S$ | stall share | gain | discard cap | orders per loss |
|---|---|---|---|---|---|---|---|---|
| T7, 20 °C | 400 | $5.8\times10^{-5}$ | 126 | $1.6\times10^4$ | 0.67 | 117 | 1.007 | $3.6\times10^4$ |
| Pol ε holoenzyme, C:A, 20 °C$^*$ | 201 | $9.0\times10^{-5}$ | 11 | $3.2\times10^4$ | 0.81 | 31 | 1.001 | $1.7\times10^4$ |
| Pol ε p261N, C:C / C:T / C:A, 20 °C | 201 | $8.5\times10^{-4}$ | 13–18 | $3\times10^4$–$8\times10^5$ | 0.80–0.83 | 350–11 500 | 1.01 | $3$–$5\times10^3$ |
| Pol γ, T:T, 37 °C | 37 | $1.4\times10^{-3}$ | 8 | 370 | 0.74 | 5 | 1.011 | $5\times10^2$ |
| Pol γ with nucleotides, 37 °C | | $1.4\times10^{-3}$ | | | | ~200 | | $1.7\times10^3$ |

Sources: Dangerfield et al., *JBC* 2022 (doi:10.1016/j.jbc.2022.101627);
Zahurancik, Klein & Suo, *NAR* 2014 (doi:10.1093/nar/gku1184), 100 µM dNTP;
Zahurancik & Suo, *DNA Repair* 2015 (doi:10.1016/j.dnarep.2015.01.008);
Johnson & Johnson, *JBC* 2001 (doi:10.1074/jbc.M106046200, abstract only) and
the Pol γ row of Zahurancik et al. 2014, Table 4. $^*$Holoenzyme exonuclease
rates with p261N extension rates, an assumption.

Every enzyme gets 67–83% of its selectivity (log scale) from stalling, and in
every one discard alone could buy at most 1.1%. T7 is the most efficient: it
discards the fewest correct nucleotides (one in 17 000) and still has the
largest discard discrimination, $F=126$. Pol ε reaches the largest single gain
(up to $10^4$ for C:C) mostly by stalling, at a tenfold higher loss in the
catalytic fragment; its holoenzyme discards fourfold to tenfold less (0.018 against
0.041–0.17 s⁻¹ for matched ends, preparation dependent), which moves it close to T7.
Pol γ is the least efficient: slow, discarding the most, with the weakest
stall. That matches the high mutation rate of mitochondrial DNA, though
replication fidelity is only one of its causes.

Missing rates: T4 (pol→exo 11 s⁻¹ and excision 145 s⁻¹ for a mismatch, Fidalgo
da Silva & Reha-Krantz, *NAR* 2007, doi:10.1093/nar/gkm591, but no matched-end
rate), phi29 (matched-end exo entry 11.5 s⁻¹ in binary complexes without dNTP,
Dahl et al., *Biochemistry* 2014, doi:10.1021/bi501216a), Pol III and Klenow
(fold effects only in open sources), Pol δ (no exonuclease rate).

RB69 (Xia et al., *J. Mol. Biol.* 2011, doi:10.1016/j.jmb.2010.12.033, 25 °C, wild
type) lacks the matched-end excision rate, but the discard cap $1+x_w/e_m$ does
not need it: for a T:G and an A:C terminus, excision 32 and 37 s⁻¹ against
matched extension 118 and 96 s⁻¹ (100 µM dNTP) cap discard at 1.27–1.38, while
the partition with mismatch extension ($5.9$–$7\times10^{-2}$ s⁻¹) gives about
540. The same pattern, a fifth time. (Their exo+/exo− reporter assay shows only
3.6-fold, but it counts all mutations in a gap-filling assay, not the terminal
partition.)

### A true discard machine: synthetase editing

Aminoacyl-tRNA synthetases edit by hydrolysis, and their transfer step does not
discriminate: *E. coli* LeuRS transfers Leu and Nva at 58 and 64 s⁻¹ (Cvetesic,
Perona & Gruic-Sovulj, *JBC* 2012, doi:10.1074/jbc.M112.372151), IleRS Ile and
Val at 0.7 and 0.4 s⁻¹ (Dulic et al., *JBC* 2010, doi:10.1074/jbc.M110.133553).
So $S\approx1$: post-transfer editing is the template's discard checkpoint. Its
discrimination is large, deacylation 64 against 0.058 s⁻¹ for Val- and Ile-tRNA
in IleRS (Cvetesic, Bilus & Gruic-Sovulj, *JBC* 2015, doi:10.1074/jbc.M115.648568),
310 against 0.098 s⁻¹ for Nva- and Leu-tRNA in LeuRS, 37 °C. The forward step
competing with editing (release of the aa-tRNA) is not measured; it is at least
the steady-state turnover, so we scan it (`checks/discard_machines.py`):

| enzyme | release $k_f$ (s⁻¹) | cognate lost | gain | Theorem 3 cap | orders per loss |
|---|---|---|---|---|---|
| IleRS (Val) | 1.3 / 3 / 10 | 4.3% / 1.9% / 0.6% | 48 / 22 / 7.4 | 48 / 22 / 7.4 | 38 / 69 / 149 |
| LeuRS (Nva) | 5 / 20 / 59 | 1.9% / 0.5% / 0.17% | 62 / 16 / 6.2 | 62 / 16 / 6.2 | 91 / 248 / 479 |

Whatever the release rate, the synthetases sit **on** the Theorem 3 frontier:
they are what the theorem describes, and they pay its price, 40–480 orders of
fidelity per unit loss against 500–36 000 for the polymerases. The cost is
visible in vivo: IleRS mutants that edit cognate Ile-tRNA burn 18 to 1100 times
the stoichiometric ATP and grow worse (Zivkovic et al., *NAR* 2022,
doi:10.1093/nar/gkac207).

### A proofreader whose discard runs backwards: SARS-CoV-2 ExoN

In isolation, the nsp10/nsp14 exonuclease removes a matched dsRNA 3' end at
2.0 s⁻¹ and an A:A mismatch at 0.046 s⁻¹ (Dangerfield, Kirmizialtin & Johnson,
*ACS Bio Med Chem Au* 2022, doi:10.1021/acsbiomedchemau.2c00046): $F=1/43$. By
Theorem 3 discard with $F<1$ can only make the error worse. Yet ExoN knockout
lowers fidelity 13–21-fold in cells (Eckerle et al., *PLoS Pathog.* 2010,
doi:10.1371/journal.ppat.1000896). If those rates hold in the replicase, the whole
effect is stalling, and with matched extension about 300 s⁻¹ (Dangerfield et al.,
*JBC* 2026, doi:10.1016/j.jbc.2026.111457) the RdRp must extend a mismatched
primer at most $2$–$4\times10^{-3}$ s⁻¹ ($S\ge8\times10^4$). That rate has not been
measured; it is a prediction. Either it holds, or ExoN discriminates very
differently inside the replication complex.

## 12. The law of the efficiency plane, and where it was already measured

**The law (one checkpoint, exact).** A checkpoint with right/wrong discard rates
$k_d^R,k_d^W$ and forward rates $k_f^R,k_f^W$ loses a fraction
$\ell=k_d^R/(k_d^R+k_f^R)$ of right substrate and improves the error by

$$G=1+(F_{\rm eff}-1)\,\ell,\qquad F_{\rm eff}=F\,S=\frac{k_d^W}{k_d^R}\cdot\frac{k_f^R}{k_f^W}.$$

Right throughput per binding attempt is $1-\ell$, so at binding rate $k_b$

$$J=k_b\,\frac{F_{\rm eff}-G}{F_{\rm eff}-1}.$$

With $k_b\le A/4$ (C1) this is Theorem 2 at $m=2$ with equality, now with
$F\to F_{\rm eff}$ (Theorem 6), and by Theorems 3 and 6 no network with the same
$F_{\rm eff}$ does better. For $k$ checkpoints Theorem 3 gives
$G\le[1+(F_{\rm eff}-1)(1-h^{1/k})]^k$. Two consequences that can be read off
data: the fidelity bought per unit loss, $(G-1)/\ell$, equals $F_{\rm eff}-1$ at
a checkpoint and is bounded by it in any network; and at fixed $F_{\rm eff}$
throughput falls *linearly* with accuracy. `checks/efficiency_law.py` checks the
identity on $10^4$ random checkpoints and on the ribosome, T7 and Pol ε rates.

**It has been measured, for the ribosome.** Johansson, Zhang & Ehrenberg, *PNAS*
2012 (doi:10.1073/pnas.1116480109), varied Mg²⁺ and found that cognate efficiency
falls on straight lines against initial-selection accuracy,
$(k_{cat}/K_m)^c=k_a(d-A)/(d-1)$, for every near-cognate codon they read, with
$d$ from 1530 to 24 900 (Table 2; wobble 9). Zhang et al., *PNAS* 2015
(doi:10.1073/pnas.1506823112, Eqs. 3–4) define
$d=k_c^c k_d^{nc}/(k_c^{nc}k_d^c)$ and $A=1+(d-1)\,a/(1+a)$ with $a=k_d^c/k_c^c$.
Term by term this is our law: $k_a=k_b$, $A=G$, $a/(1+a)=\ell$, and
$d=F_{\rm eff}$ — the off-rate ratio times the forward ratio, exactly the
combination Theorem 6 says is the only one that matters. Their lines were
derived for a one-step scheme; the theorems make them the frontier for any
network, at any number of internal steps, and identify $k_a$ with the binding
budget. Their in vivo inference, $A>0.4\,d$, means the ribosome's initial
selection rejects more than about 40% of cognate ternary complexes, at least
1.7 binding attempts per accepted cognate tRNA.

**What each machine throws away.** Rejection at initial selection releases an
intact ternary complex: it costs binding attempts, that is activity, and no
material. Every other discard destroys something:
- the ribosome's proofreading spends a GTP (cognate rejection under 10%, Zaher &
  Green 2010);
- synthetase editing spends an ATP and the amino acid (0.2–4%, section 11);
- exonuclease proofreading turns a dNTP into a dNMP (loss $6\times10^{-5}$ to
  $1.4\times10^{-3}$).

The loss each machine tolerates falls in that order, by four orders of
magnitude. This is an observation, with in vitro and in vivo numbers mixed (the
in vitro initial-selection loss is 2% at 20 °C in Zaher & Green), not a theorem.
But it is what the two costs predict: where discard only spends activity, a
machine can afford to discard much; where it destroys material, it buys its
fidelity by stalling.

**Antimutators.** For the T4 polymerase the same law reads a 1970s puzzle.
Gillin & Nossal, *JBC* 1976 (doi:10.1016/S0021-9258(17)33149-6, Table II), found
that the antimutator CB120 turns over 10–100 times more nucleotide per
incorporation than wild type, 0.075 against 0.004 dTMP per dTMP on sperm DNA,
without a more active exonuclease, and attributed it to slower translocation. In
the law, a slower forward step for *both* substrates leaves $S$ and $F$ alone
and raises $\ell$: the antimutator moves up the same line, buying fidelity with
correct product. Clayton et al., *JBC* 1979 (doi:10.1016/S0021-9258(17)37742-6,
abstract) lowered dNTP concentration, which raises $\ell$ for every enzyme, and
found that mutator, wild type and antimutator converge to nearly the same
misincorporation frequency, with the misinsertion step itself independent of
substrate and phenotype. That is the law's collapse: enzymes that differ only in
their partition sit on one line of fixed $F_{\rm eff}$. The numbers behind
Clayton's figure (and Muzyczka et al. 1972, doi:10.1016/S0021-9258(19)44602-4)
are needed to test the collapse quantitatively; both papers are open access at
jbc.org but could not be retrieved here.

## 13. Mutant ribosomes, the time price of a stall, and the loss a proofreader should accept

**Three ribosomes on one plane.** Zaher & Green, *Mol Cell* 2010
(doi:10.1016/j.molcel.2010.06.009, Table 1) measured wild-type, error-prone
rpsD(ram) and hyperaccurate rpsL(res) ribosomes side by side (polymix, 20 °C,
UUC codon, cognate Phe-tRNA vs near-cognate Leu-tRNA2). Initial selection, with
95% intervals from the printed errors (`checks/ribosome_variants.py`):

| ribosome | loss $\ell$ | gain | $F$ | $S$ | $F_{\rm eff}$ | stall share | proofreading gain | cognate $k_{pep}$ |
|---|---|---|---|---|---|---|---|---|
| wild type | 0.020 | 39 [32, 49] | 94 | 21 | 1960 | 0.40 | ≥18 | 8.5 s⁻¹ |
| rpsD(ram), error-prone | 0.014 | 2.0 [1.9, 2.2] | 9.3 | 7.9 | 74 | 0.48 | ≥18 | 7.7 s⁻¹ |
| rpsL(res), hyperaccurate | 0.029 | 92 [80, 107] | 112 | 29 | 3210 | 0.42 | ≥129 | 4.8 s⁻¹ |

Read with the law: the error-prone ribosome does not lose accuracy by
discarding less of the right tRNA; it loses discrimination, $F$ falling 10-fold
(near-cognate $k_{-2}$ 47 → 4 s⁻¹), and $F_{\rm eff}$ 26-fold. The hyperaccurate
ribosome raises $F_{\rm eff}$ 1.6-fold and its loss 1.45-fold, gaining 2.3× at
initial selection and ≥7× at proofreading; per binding its right throughput
barely moves (0.980 → 0.972), but it is slower (cognate GTPase 25 → 14 s⁻¹,
peptide bond 8.5 → 4.8 s⁻¹). Accuracy bought this way is paid in time, as
Theorem 6 says a stall is — consistent with the slow growth of
streptomycin-resistant hyperaccurate rpsL strains (literature to cite: to be
checked).

**The same $F_{\rm eff}$ measured two ways.** Zhang et al. *PNAS* 2015
(doi:10.1073/pnas.1506823112, main text and Table S2) compare, for Phe-tRNA
reading five near-cognate codons, $d$ from their 37 °C Mg²⁺ trade-off lines with
$d=F\,S$ computed from the Rodnina group's 20 °C rate constants: CUC 1760 vs
160 000 (HiFi); GUC 5020 vs 900 000; UCC 5900 vs 2.5×10⁶; UUA 1200 vs 340 000;
UUG 8200 vs 87 000 — 11- to 420-fold apart, which they attribute to temperature
and parameter uncertainty. The Zaher & Green wild type at 20 °C, a different
mismatch (U·G at the first position), gives 1960. The law makes both numbers
the same quantity; it does not settle which is right.

**The time price of a stall** (`checks/time_cost.py`). A checkpoint holds a
right substrate $\tau_R=1/(k_d^R+k_f^R)$ and a wrong one
$\tau_W=1/(k_d^W+k_f^W)$; with $\eta$ wrong arrivals per right one, stalling adds
occupancy $\eta\,\tau_W/\tau_R$. Measured (median, Monte Carlo over printed
errors, 20% where none):

| checkpoint | stall share | $\tau_W/\tau_R$ | $\eta$ giving 10% overhead |
|---|---|---|---|
| ribosome initial selection, WT | 0.40 | 0.53 | 0.19 |
| ribosome initial selection, res | 0.42 | 0.31 | 0.32 |
| T7 exo n-0 / n-1 / n-3 | 0.67 / 0.67 / 0.43 | 137 / 27 / 33 | 7×10⁻⁴ / 4×10⁻³ / 3×10⁻³ |
| Pol ε C:A | 0.80 | 91 | 1.1×10⁻³ |
| Pol γ T:T | 0.74 | 74 | 1.4×10⁻³ |

At the A site a near-cognate complex leaves *faster* than a cognate one
($\tau_W/\tau_R\approx0.5$): initial selection is discard-dominated and cheap in
time even when wrong complexes are as common as right ones. Polymerases hold a
mismatch 27–137 times longer than a match, affordable only because
misinsertions are rare (~$10^{-5}$–$10^{-4}$ before proofreading).

**The loss a proofreader should accept** (`checks/optimal_loss.py`). Suppose
discard discrimination is capped at $F_{\max}$ by binding energetics, stalling
spends no transitions (Theorem 6) but costs occupancy, and each discard destroys
material worth $c$ right dwell times. At a target gain $G$ the law fixes
$FS=1+(G-1)/\ell$; discard is never slower than stall at fixed $FS$, so
$F=F_{\max}$ and the rest is stall. Minimising material plus time per right
product gives, for small loss,

$$\ell^*=\sqrt{\frac{\eta\,(G-1)}{G\,F_{\max}\,c}},\qquad S^*=\frac{1+(G-1)/\ell^*}{F_{\max}},$$

within 5% of direct numerical minimisation over 400 random cases. A machine
should discard much (large $\ell$, little stall) where wrong substrate is common
and discards are cheap, and discard almost nothing, buying its fidelity by
stalling, where wrong substrate is rare and discards destroy material. Inverting
for $c$ at assumed $\eta$: in vivo ribosome initial selection ($\ell>0.4$,
releasing an intact ternary complex) implies $c\approx0.007$–$0.07$ for
$\eta=0.1$–1; T7 implies $c\approx2$–240 and Pol ε $0.1$–11 for
$\eta=10^{-6}$–$10^{-4}$. The ordering matches what each discard destroys
(nothing vs a dNTP). This is a model with assumed $\eta$, offered as a
falsifiable scaling, $\ell^*\propto\sqrt{\eta/(F_{\max}c)}$: raising the wrong
substrate's abundance (nucleotide-pool imbalance, near-cognate tRNA excess)
should raise the optimal loss as its square root.

## 14. RNA polymerase: transcription follows the same rule

**Yeast RNA polymerase III** (Alic et al., *PNAS* 2007, doi:10.1073/pnas.0704116104,
Table 1, 25 °C; read through an extract of the full text). A mismatched 3′ end
is extended at $9.4\times10^{-4}$ s⁻¹ (600 µM GTP), about $10^5$ times slower
than a matched one; intrinsic cleavage removes a matched end at 0.10 s⁻¹ and a
mismatched end at 0.83 s⁻¹ (estimated for 25 °C). Taking matched extension as
$10^5\times$ the mismatched rate (`checks/rnap.py`):

| | loss | $F$ | $S$ | stall share | gain | discard cap | $\tau_W/\tau_R$ |
|---|---|---|---|---|---|---|---|
| Pol III | $1.1\times10^{-3}$ | 8.3 | $10^5$ | 0.85 | 880 | 1.01 | 113 |

The gain reproduces the authors' $k_5/k_3\approx0.9\times10^3$. Discard alone
could improve fidelity by at most 1%; transcriptional proofreading, like DNA
proofreading, is bought by stalling (stall share 0.85, the highest of the
polymerases).

**E. coli RNA polymerase** (Esyunina et al., *NAR* 2016, doi:10.1093/nar/gkv1521,
Table 1, 37 °C, no NTP). Intrinsic cleavage of a matched rA·dT end 0.012 min⁻¹,
of a mismatched rA·dG end 0.39 min⁻¹ ($F=33$), but of rC·dT only 0.014 min⁻¹
($F\approx1.2$). For that mismatch discard cannot discriminate at all — the
situation of SARS-CoV-2 ExoN (§11) — so any proofreading of rC·dT must come from
stalling; the prediction is a mismatch-extension rate for rC·dT at least as slow,
relative to matched extension, as the fidelity it gains. GreA raises rA·dG
cleavage 2300-fold (to 890 min⁻¹), which raises $F$ but also $k_d^W$ against the
stall. NET-seq data (James et al., *NAR* 2016, doi:10.1093/nar/gkw969) find 3% of
E. coli and 1% of yeast elongation complexes stalled after a misincorporation,
rising to 5% without GreA/B and 7% without TFIIS, and argue that the factors'
main job is to clear stalled complexes rather than to edit: in our terms, they
pay the time price of the stall (§13). Ehrenberg's two-step RNAP model (Mellenius
& Ehrenberg, *NAR* 2017, doi:10.1093/nar/gkx849) gives 43- and 2.9-fold for its
two proofreading steps at a time cost of 0.008 s in 61.5 s; no linear trade-off
for RNAP has been measured — a test the law proposes.

Missing: matched extension at the same NTP concentration for Pol III; Pol II
mismatch-extension and TFIIS-cleavage rates (Thomas et al. 1998, Sydow et al. 2009,
paywalled); E. coli mismatch-extension rates.
