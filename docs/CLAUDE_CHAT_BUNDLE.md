# Bundle for Claude chat: hopfield-budget manuscript

Generated 2026-12-18 from the repository. Part A is the brief, Part B the full proofs and data analyses (THEORY.md §10–14), Part C the state-of-the-art review.

---

# PART A — MANUSCRIPT BRIEF

# Manuscript brief: proofreading under an activity budget

> **Nota para el autor (español).** Este archivo es el expediente completo para
> que Claude (chat) escriba el artículo. Súbelo junto con `THEORY.md`
> (secciones 10 y 11), `docs/estado_del_arte.md` y, si quieres, los JSON de
> `data/dec2026/`. La sección 9 lista lo que **tú** debes darle (autores,
> afiliaciones, PDFs faltantes, financiamiento). Todo lo demás está aquí.

> **Instructions for Claude (chat).** You are drafting a research article for
> *Nature Physics* (fallback: *PRX*, then *PRL*). Write in English. Use only the
> results, numbers and references in this brief and the attached files; every
> number below was produced by the code in the repository
> (github.com/Danpc11/hopfield-budget). **Do not invent citations or numbers.** If
> something is missing, write `[TODO: ...]` in the text and list it at the end.
> References marked *(not read in full)* must be checked by the authors before
> submission; do not state details from them beyond what is written here. Keep
> proofs in the Supplementary Information; the main text states theorems and
> gives one-paragraph intuitions.

---

## 1. The paper in one paragraph

Error correction in biology is usually costed in energy. We cost it in
**dynamical activity**: the number of transitions per unit time (the traffic),
the resource every binding, unbinding and chemical step consumes. For Hopfield's
kinetic proofreading on $m+1$ states we prove the exact frontier between
throughput and error at fixed activity, with a converse valid for every rate
network, and find that the optimal machine is a chain of checkpoints whose last
one must be strong. We then prove that discrimination comes in two kinds with
opposite costs: **discarding** the wrong substrate costs correct product, at a
rate the theorem fixes, while **stalling** it (a slower forward step) costs no
activity at all, only waiting time. Measured rates for six molecular machines of
four classes follow this rule: DNA polymerases and the ribosome buy 18- to
$10^4$-fold fidelity by stalling, where discard alone could buy at most 1.01- to
2.9-fold; aminoacyl-tRNA synthetase editing, the one pure discard machine, sits
exactly on the discard frontier and is 100–1000 times less efficient per correct
product lost. The theory predicts that the SARS-CoV-2 polymerase must extend a
mismatched primer at most $4\times10^{-3}$ s⁻¹.

**Possible titles**
- "Stalling is free: the activity cost of biological error correction"
- "Throughput limits of kinetic proofreading under an activity budget"
- "Why copying machines stall instead of discarding"

---

## 2. Model and definitions

- **Template.** States $\{0,1,\dots,m\}$; $0$ is the free enzyme. Two branches,
  right (R) and wrong (W), share state $0$; substrates of both kinds are supplied
  equally. All rates $k_{ij}$ of the complete graph are free (cycles allowed).
  The W branch has the same rates as R except every rate **into 0** (a discard,
  or release from $m$) is multiplied by $F>1$ (Hopfield's off-rate
  discrimination).
- **Error.** $\varepsilon=\pi_W(m)/\pi_R(m)$ (product formed from $m$ at the same
  rate in both branches). Hopfield limit: $\varepsilon\ge F^{-m}$. Error ratio
  $R=\varepsilon F^m\ge1$; distance to the limit $\delta=R-1$.
- **Activity (traffic).** $A=\sum_e (f^+_e+f^-_e)$ over all edges of both
  branches, with $f^\pm_e$ the steady-state one-way fluxes. The budget fixes $A$.
- **Throughput.** $J$ = net flux on the productive edge $m-1\to m$ in R (the
  code's objective); $J_{\rm rel}$ = release flux from $m$.
- **Shorthand.** $c=1-1/F$. $G(R)=\bigl[(1-R^{-1/(m-1)})/c\bigr]^{m-1}$.
- **Stalling (Theorem 6).** W also divides every move out of bound state $i$ to
  $j\ge1$, and the product step out of $m$, by $S_i\ge1$; error defined by product
  fluxes.
- **Important definitional note for the text.** "Stalling" here means
  discrimination by a slower forward step for the wrong substrate (kinetic /
  induced-fit discrimination). It is **not** the post-error delay of Ravasio et
  al. 2026 or Biswas & Mahadevan 2026. Define it in the abstract or first
  paragraph.

---

## 3. Theoretical results (all proven; proofs in THEORY.md §10–11)

**R1. Approach law (main formula).** At error $\varepsilon=(1+\delta)F^{-m}$,

$$J_{\max}(\delta)=\frac A4\left[\frac{\delta}{(m-1)(1-1/F)}\right]^{m-1}\bigl(1+O(\delta)\bigr),$$

equivalently $\varepsilon_{\min}(J)=F^{-m}[1+(m-1)(1-1/F)(4J/A)^{1/(m-1)}+\dots]$.
Each extra stage makes the approach to the Hopfield limit slower (linear in $J$
for $m=2$, square root for $m=3$, cube root for $m=4$). Exact at $m=2$; numerical
optimum over all rates matches it at 0.998–0.999 of the law at $\delta=10^{-3}$
for $m=2,3,4$, $F=20,50$ (local slopes 1.00, 2.00, 3.00).

**R2. Achievability: the series design.** $m-1$ discard checkpoints in series
with equal rejection ratios $r_k=(m-1)(1-1/F)/\delta$. Closed form:
$\varepsilon F^m=\prod_k(1+r_k)/(r_k+1/F)$; $A/J\to4\prod_k(1+r_k)$. The full
numerical optimum equals the best series design to $10^{-8}$.

**R3. Lemma 1 (product inequality).** For any finite Markov chain with killing,
the probability $h$ of reaching a target satisfies $h\le\prod_i(1-a_i)$, with
$a_i=-\partial\ln h/\partial\ln d_i$ the elasticity to the kill rate of state
$i$. Equality for the series design. Markov property essential (counterexample
with deterministic revisits). Lemma 2: $\sum_ia_i\le n(1-h^{1/n})$.

**R4. Theorem 1 (quantitative Hopfield bound).**
$\varepsilon F^m\ge(1-c\,\zeta^{1/(m-1)})^{-(m-1)}e^{cb}$, with $\zeta$ the release
probability per binding and $b$ the discard probability after reaching $m$.
Equality for the series design (checked to $3\times10^{-15}$).

**R5. Theorem 2 (converse, released current).** Traffic $\ge4k_0$ (each binding
costs at least four transitions, two per branch), hence
$J_{\rm rel}/A\le G(R)/4$ at every $R$; near the limit this is the law.

**R6. Exact identity.** $\ln(\varepsilon F^m)=\int_0^{\ln F}(m-H(t))\,dt$, $H$ the
expected hazard of a release-conditioned excursion.

**R7. Theorem 3 (bound in the reach probability; every design).**
$\varepsilon F^m\ge(1-c\,h^{1/(m-1)})^{-(m-1)}$, $h=P(\text{reach }m)$.
**Single-checkpoint form used for data:** losing a fraction $\ell$ of correct
substrate, discard alone improves the error at most $1+(F-1)\ell$ (for small
$\ell$, $1+k_d^W/k_f^R$). For a one-step scheme this is Ehrenberg's measured
linear trade-off $A=1+(d-1)\ell$ at equality; Theorem 3 extends it to any
network with $m$ stages.

**R8. Theorem 4 (strong last checkpoint).** Per visit to $m-1$, crossing/discard
$\theta/s\le F(R-1)/(F-R)$; near the limit each crossing competes with $\sim c/\delta$
discards.

**R9. Theorem 5 (converse, productive-edge current).**
$J/A\le\tfrac14G(R)[1+(\ln R/c)F(R-1)/(F-R)]$ for $1\le R<F$, a correction
$1+\delta^2/c^2$: $J_{\max}=J_{\rm law}(1+O(\delta))$ for every $m$.

**R10. Theorem 6 (stalling is free in activity).** (i) A stalled machine has
exactly the error, current and traffic of the discard-only machine with
$F_i=FS_i$ (generator $Q'=DQ_F$, $D=\mathrm{diag}(1,1/S_i)$, fluxes unchanged).
(ii) Error and W-traffic are monotone in each $F_i$ (pathwise coupling with an
extra killing clock). Hence every bound holds with $F\to F\max_iS_i$, exactly
with $FS$ for uniform $S$. Stalling costs only time: the enzyme is held while it
waits, mostly on the rare wrong substrate (T7: ~$10^{-3}$ of run time).

**R11. The efficiency-plane law (THEORY.md §12).** Per checkpoint, exactly,
$G=1+(F_{\rm eff}-1)\ell$ and $J=k_b(F_{\rm eff}-G)/(F_{\rm eff}-1)$, with
$\ell$ the right-substrate loss, $F_{\rm eff}=F\,S$ (discard ratio × forward
ratio) and $k_b\le A/4$ the binding rate; a bound for any network (Theorems 3, 6).
Fidelity per unit loss $(G-1)/\ell=F_{\rm eff}-1$; throughput falls linearly with
accuracy. **This is exactly the straight-line efficiency–accuracy trade-off
measured for E. coli ribosomes by Johansson, Zhang & Ehrenberg (PNAS 2012,
doi:10.1073/pnas.1116480109), with their $d=k_c^ck_d^{nc}/(k_c^{nc}k_d^c)$ (Zhang
2015, Eqs. 3–4) equal to our $F\,S$ and their $k_a$ the binding budget.** Our
theorems turn their one-step lines into the frontier for every network. Lead the
data section with this: an existing measurement, across many codons, of the law.

**Audits.** `checks/converse.py`, `checks/stalling.py`: adversarial searches
(Nelder–Mead, many starts) find no counterexample; worst cases at rounding level
($3\times10^{-13}$; stalling equivalence $10^{-14}$; heterogeneous-$F$ bounds
$\le +9\times10^{-16}$). 38 tests pass.

**Measured, not proven (Supplementary).** Stage shedding: above $R^*\approx7.1,
7.9,8.4$ ($m=3$; $F=20,50,\ge200$) and $15.0,17.2$ ($m=4$) the optimum leaves the
chain. Collapse capacity $J_c$ rises with $m$ (0.1748, 0.3175, 0.3324 for
$m=2,3,4$, $F=20$, towards $A/3$), while for the mandatory chain it falls (0.175,
0.140, 0.119, 0.104). Next-order coefficient of the law not derived.

---

## 4. Data analyses (scripts in `checks/`, outputs in `data/dec2026/`)

Per checkpoint: $x_m,x_w$ = exonuclease/discard rate for matched/mismatched;
$e_m,e_w$ = forward (extension) rate for matched/mismatched.
$r=x_m/e_m$ (correct lost), $F=x_w/x_m$, $S=e_m/e_w$,
gain $=(1+x_w/e_w)/(1+r)$, discard cap $=1+x_w/e_m$,
efficiency $=\log_{10}(\text{gain})/r$ (orders of fidelity per unit correct loss).

### 4.1 T7 DNA polymerase (`checks/t7.py`), 20 °C
Source: Dangerfield, Kirmizialtin & Johnson, JBC 2022, doi:10.1016/j.jbc.2022.101627
(Tables 3–5; the authors confirmed Tables 4–5 against the PDF). Matched primer
pol→exo 0.023 s⁻¹, extension ~400 s⁻¹ → $r=5.8\times10^{-5}$ per checkpoint.

| position | $F_i$ | $S_i$ | stall share (log) | mismatch excised |
|---|---|---|---|---|
| n-0 | 126 | $1.6\times10^4$ | 0.67 | 0.992 |
| n-1 | 648 | $\ge4\times10^5$ | 0.67 | 1.000 |
| n-2 | 1348 | $\ge4\times10^5$ | 0.64 | 1.000 |
| n-3 | 317 | 84 | 0.43 | 0.61 |

Observed exonuclease gain ~$10^4$ (paper: 200× terminal × ≥50× buried). Discard
alone at the measured loss ($1.7\times10^{-4}$, 3 checkpoints) caps the gain at
**1.25** even with $F=1348$; discard alone would need ≥4.5% correct loss.
With stalling, $F_{\rm eff}\ge2\times10^6$, cap $1.6\times10^6$.

### 4.2 Polymerase ranking (`checks/polymerases.py`)
| enzyme | $e_m$ (s⁻¹) | $r$ | $F$ | $S$ | stall share | gain | discard cap | efficiency |
|---|---|---|---|---|---|---|---|---|
| T7, n-0, 20 °C | 400 | $5.8\times10^{-5}$ | 126 | $1.6\times10^4$ | 0.67 | 117 | 1.007 | $3.6\times10^4$ |
| Pol ε holo, C:A, 20 °C* | 201 | $9.0\times10^{-5}$ | 11 | $3.2\times10^4$ | 0.81 | 31 | 1.001 | $1.7\times10^4$ |
| Pol ε p261N, C:C/C:T/C:A, 20 °C | 201 | $8.5\times10^{-4}$ | 13–18 | $3\times10^4$–$8\times10^5$ | 0.80–0.83 | 350–11 500 | 1.01 | $3$–$5\times10^3$ |
| Pol γ, T:T, 37 °C | 37 | $1.4\times10^{-3}$ | 8 | 370 | 0.74 | 5 | 1.011 | $5\times10^2$ |
| Pol γ with nucleotides | – | $1.4\times10^{-3}$ | – | – | – | ~200 | – | $1.7\times10^3$ |
| RB69, T:G / A:C, 25 °C | 118 / 96 | ? | ? | 2000 / 1400 | ? | ~540 | 1.27 / 1.38 | ? |

Sources: Pol ε p261N: Zahurancik, Klein & Suo, NAR 2014, doi:10.1093/nar/gku1184
(100 µM dNTP); holoenzyme exo: Zahurancik & Suo, DNA Repair 2015,
doi:10.1016/j.dnarep.2015.01.008 (*extension rates borrowed from p261N, an
assumption). Pol γ: Johnson & Johnson, JBC 2001, doi:10.1074/jbc.M106046200
(abstract only; two sources disagree, gain 4 vs 10 for a single mismatch) and
Zahurancik 2014 Table 4. RB69: Xia et al., J Mol Biol 2011,
doi:10.1016/j.jmb.2010.12.033 (Tables 1, 3, 4; matched excision missing; their
gap-filling exo+/exo− assay shows only 3.6×, counting all mutations).
**Message:** every polymerase gets 67–83% of its selectivity from stalling;
discard alone could buy ≤1.1–1.4×. T7 is most efficient; Pol γ least (consistent
with high mtDNA mutation rate, but replication fidelity is only one cause; say
it cautiously).

### 4.3 Ribosome (`checks/ribosome.py`)
| step (E. coli, Phe-tRNA on UUC) | observed gain | discard cap | forward discrimination |
|---|---|---|---|
| initial selection, 20 °C | 39 | 2.9 | GTPase 21× |
| proofreading, 20 °C | ≥18 | 2.6 | peptide bond 12× |
| proofreading, 37 °C | 18 | 1.04 | accommodation 650× |

Sources: Zaher & Green, Mol Cell 2010, doi:10.1016/j.molcel.2010.06.009 (20 °C,
polymix 5 mM Mg²⁺, wild type); Wohlgemuth, Pohl & Rodnina, EMBO J 2010,
doi:10.1038/emboj.2010.229 (37 °C). Do **not** use the Rodnina rate table as
reproduced in Wohlgemuth 2011 (Phil Trans): it mixes 20 °C cognate and 37 °C
near-cognate values. Ehrenberg and Rodnina groups disagree by orders of
magnitude on absolute accuracy; our conclusion holds with either.

### 4.4 Synthetase editing, the pure discard machine (`checks/discard_machines.py`)
Transfer is non-discriminating: LeuRS Leu 58 vs Nva 64 s⁻¹ (Cvetesic, Perona &
Gruic-Sovulj, JBC 2012, doi:10.1074/jbc.M112.372151); IleRS Ile 0.7 vs Val 0.4 s⁻¹
(Dulic et al., JBC 2010, doi:10.1074/jbc.M110.133553), whose abstract contrasts
this with editing DNA polymerases. Post-transfer deacylation: IleRS Val-tRNA 64
vs Ile-tRNA 0.058 s⁻¹ (Cvetesic, Bilus & Gruic-Sovulj, JBC 2015,
doi:10.1074/jbc.M115.648568); LeuRS Nva 310 vs Leu 0.098 s⁻¹ (37 °C). Release
rate $k_f$ not measured → scanned:

| enzyme | $k_f$ (s⁻¹) | cognate lost | gain | Theorem 3 cap | efficiency |
|---|---|---|---|---|---|
| IleRS (Val) | 1.3 / 3 / 10 | 4.3% / 1.9% / 0.6% | 48 / 22 / 7.4 | 48 / 22 / 7.4 | 38 / 69 / 149 |
| LeuRS (Nva) | 5 / 20 / 59 | 1.9% / 0.5% / 0.17% | 62 / 16 / 6.2 | same | 91 / 248 / 479 |

Gain equals the cap for any $k_f$: synthetases sit **on** the frontier.
In vivo cost: IleRS mutants that edit cognate Ile-tRNA burn 18–1100× the
stoichiometric ATP and grow worse (Zivkovic et al., NAR 2022,
doi:10.1093/nar/gkac207). Caveat for referees: Fersht 1977
(doi:10.1021/bi00624a034) argued much IleRS editing is pre-transfer; Dulic 2014
(doi:10.1021/bi5007699) puts ~1/3 pre-transfer. Base the pure-discard case on
post-transfer editing and on ValRS/LeuRS.

### 4.5 SARS-CoV-2: prediction (`checks/discard_machines.py`)
Isolated nsp10/nsp14 ExoN: matched dsRNA 2.0 s⁻¹, A:A mismatch 0.046 s⁻¹, $F=1/43$
(Dangerfield, Kirmizialtin & Johnson, ACS Bio Med Chem Au 2022,
doi:10.1021/acsbiomedchemau.2c00046); Baddock et al. NAR 2022
(doi:10.1093/nar/gkab1303) also find no mismatch preference, and stimulation by
nsp12/7/8. ExoN knockout lowers fidelity 13–21× in cells (Eckerle et al., PLoS
Pathog 2010, doi:10.1371/journal.ppat.1000896). RdRp matched extension ~300 s⁻¹
(Dangerfield et al., JBC 2026, doi:10.1016/j.jbc.2026.111457). With $F<1$ discard
cannot help, so the whole effect must be stalling: **mismatched-primer extension
by nsp12/7/8 must be $\le2$–$4\times10^{-3}$ s⁻¹ ($S\ge8\times10^4$)**, unless ExoN
discriminates differently inside the replicase. Not measured anywhere we found
(candidate to check: Ferron et al. PNAS 2018, doi:10.1073/pnas.1718806115).

### 4.6 Observations the law explains (THEORY.md §12)
- **What each machine throws away.** Tolerated loss of right substrate falls by
  four orders of magnitude with what a discard destroys: ribosome initial
  selection (intact ternary complex released, costs only activity) >40% in vivo
  (Johansson 2012 inference; 2% in vitro at 20 °C, Zaher & Green 2010);
  ribosome proofreading (GTP) <10%; synthetase editing (ATP + amino acid)
  0.2–4%; exonuclease proofreading (dNTP→dNMP) $6\times10^{-5}$–$1.4\times10^{-3}$.
  An observation, in vitro and in vivo mixed; present it as such.
- **T4 antimutators.** Gillin & Nossal, JBC 1976 (doi:10.1016/S0021-9258(17)33149-6,
  Table II): antimutator CB120 turns over 10–100× more nucleotide per
  incorporation (0.075 vs 0.004 dTMP/dTMP on sperm DNA) without a more active
  exonuclease, from slower translocation. In the law: same $F_{\rm eff}$, larger
  $\ell$, higher on the same line. Clayton et al., JBC 1979
  (doi:10.1016/S0021-9258(17)37742-6, abstract only): lowering dNTP makes mutator,
  wild type and antimutator converge to nearly the same error — the law's
  collapse onto one line. Numbers needed from Clayton 1979 and Muzyczka 1972
  (doi:10.1016/S0021-9258(19)44602-4) PDFs (open access at jbc.org).

### 4.7 New results added 2026-12-18 (THEORY.md §13–14)
- **Ribosome mutants** (Zaher & Green 2010 Table 1, with 95% intervals): wild type
  gain 39 [32, 49], $F_{\rm eff}$ 1960; error-prone rpsD(ram) loses discrimination,
  not loss: $F$ 94→9.3, $F_{\rm eff}$ 26× lower, gain 2.0; hyperaccurate rpsL(res)
  raises $F_{\rm eff}$ 1.6× and loss 1.45× (gain 92 [80, 107], proofreading ≥129 vs
  ≥18) and pays in time (cognate GTPase 25→14, peptide bond 8.5→4.8 s⁻¹). Ribosome
  analogue of T4 mutators/antimutators, with full rates. Strong figure panel.
- **Same $F_{\rm eff}$ two ways:** Zhang 2015 Table S2 already compares $d$ from
  37 °C trade-off lines with $FS$ from 20 °C rates (11–420× apart). The law makes
  them one quantity; it does not decide between them. Say so.
- **Time price of a stall,** $\eta\tau_W/\tau_R$: ribosome initial selection
  $\tau_W/\tau_R\approx0.3$–0.5 (wrong complexes leave faster; discard-dominated,
  stall share 0.40) vs polymerases 27–137 (stall share 0.67–0.85), affordable
  because misinsertions are rare.
- **Optimal loss (model, closed form):** $\ell^*=\sqrt{\eta(G-1)/(G F_{\max}c)}$
  ($\eta$ wrong arrivals per right, $c$ price of a discard in dwell times,
  $F_{\max}$ energetic cap on discard). Checked numerically to 5%. Predicts large
  loss where wrong substrate is common and discards cheap (ribosome initial
  selection, in vivo loss >40%, implied $c\approx0.01$–0.07) and tiny loss where
  errors are rare and discards destroy material (T7, Pol ε, implied $c\sim1$–200).
  Falsifiable scaling: $\ell^*\propto\sqrt\eta$. Present as a model with assumed $\eta$.
- **RNA polymerase III** (Alic et al. PNAS 2007, doi:10.1073/pnas.0704116104):
  loss $1.1\times10^{-3}$, $F=8.3$, $S\approx10^5$, stall share 0.85, gain 880
  (= authors' $k_5/k_3$), discard cap 1.01. Transcription follows the rule;
  a fourth class of machine. E. coli RNAP (Esyunina et al. NAR 2016,
  doi:10.1093/nar/gkv1521): rC·dT cleavage $F\approx1.2$ ⇒ its proofreading must be
  stall (prediction). James et al. NAR 2016 (doi:10.1093/nar/gkw969): Gre/TFIIS
  mainly clear stalled misincorporated complexes — the time price of the stall.

### 4.8 Predictions to state in the paper
1. SARS-CoV-2 RdRp mismatch extension ≤ $4\times10^{-3}$ s⁻¹ (above).
2. T7 dNTP→dNMP turnover per incorporated nucleotide ~$10^{-4}$ (if ~5%, T7 would
   be discarding). Check Dangerfield & Johnson JBC 2023 (doi:10.1016/j.jbc.2022.102744):
   pol↔exo transfer is stimulated by free dNTPs.
3. Synthetase ATP per cognate product follows the Theorem 3 frontier; mutants that
   raise cognate editing move along it.

---

## 5. Figures

**Fig. 1 (schematic).** Template with checkpoints, R/W branches, activity budget;
two ways to discriminate: discard ($F$, costs product) vs stall ($S$, costs time
only). Equivalence $S\to F\cdot S$.

**Fig. 2 (theory).** $J/A$ vs $\delta$ (log–log) for $m=2,3,4$: law (lines),
numerical optimum (points, `data/dec2026/exponent_law.json`), forbidden region
shaded (Theorems 2/5). Inset: optimal series design, last checkpoint strong.

**Fig. 3 (main, the efficiency plane).** x: fraction of correct product lost
(log); y: fidelity gain per step (log). Curves: Theorem 3 discard-only frontier
$1+(F-1)\ell$ for several $F$. Points: T7 (n-0..n-2), Pol ε, Pol γ, RB69 (cap
only), ribosome steps, IleRS/LeuRS (segments for the $k_f$ scan, lying on their
frontier). Arrow: height above the frontier = stalling contribution.
SARS-CoV-2 as a prediction band. Data: `data/dec2026/{t7,polymerases,ribosome,discard_machines}.json`.

**Fig. 4.** Efficiency ranking bar chart (orders per unit loss) with stall share;
predictions box.

**SI figures.** Audit histograms; stage shedding; $J_c(m)$; per-position T7.

---

## 6. Positioning (full review in `docs/estado_del_arte.md`)

- **New:** the throughput–error frontier at fixed total activity with a converse
  for every network (no prior work); Theorem 6's exact equivalence; decomposition
  of *observed* selectivity of six machines into stall vs discard; the SARS-CoV-2
  prediction.
- **Closest priors, cite and distinguish:**
  - Hasegawa 2026, arXiv:2605.24365: activity bounds a classifier's error; no
    product flux, no stages.
  - Yang & Dill 2026, Phys Rev Research, doi:10.1103/c8kc-rklj: single-edge
    "kinetic bandwidth" in T7/ribosome networks; no total budget, no converse.
  - Wong, Amir & Gunawardena 2018, PRE, doi:10.1103/PhysRevE.98.012420, and Ravi
    2026, arXiv:2612.11104: forward discrimination escapes the **dissipation**
    bound. Theorem 6 is the activity counterpart, plus an exact equivalence.
  - Yu, Kolomeisky & Igoshin 2022, J R Soc Interface, doi:10.1098/rsif.2021.0883:
    $n$-stage error–cost (energy) bound applied to T7, ribosome, IleRS; optimum
    uniform. Ours: activity, converse, strong last checkpoint.
  - Johansson, Zhang & Ehrenberg 2012, PNAS, doi:10.1073/pnas.1116480109; Zhang
    2015, doi:10.1073/pnas.1506823112: linear efficiency–accuracy trade-off
    $A=1+(d-1)\ell$ = Theorem 3 for one step.
  - Owen, Gingrich & Horowitz 2020, PRX, doi:10.1103/PhysRevX.10.011066 (force
    axis); Owen & Horowitz 2023, Nat Commun, doi:10.1038/s41467-023-36705-8 (size
    axis); Liang & Bao 2026, arXiv:2608.06368.
  - Sartori & Pigolotti 2013, PRL, doi:10.1103/PhysRevLett.110.188101: classify T7
    as energetic at the **incorporation** step; we analyse the exonuclease
    partition after an error, so no conflict. Say so explicitly.
  - Banerjee, Kolomeisky & Igoshin 2017, PNAS, doi:10.1073/pnas.1614838114 (T7 and
    ribosome optimise speed); Yu et al. 2020 JPCL, doi:10.1021/acs.jpclett.0c01073
    (IleRS near dissipation bound); Mallory et al. 2021 JPCL,
    doi:10.1021/acs.jpclett.1c00190 (coronavirus proofreading cost-benefit) *(not
    read in full)*.
  - "Stalling" terminology: Ravasio et al. 2026, Science, doi:10.1126/science.adt1275
    *(not read in full)*; Biswas & Mahadevan 2026, arXiv:2606.12795.
  - Background: Hopfield 1974, doi:10.1073/pnas.71.10.4135; Murugan, Huse &
    Leibler 2012 PNAS doi:10.1073/pnas.1119911109 and 2014 PRX
    doi:10.1103/PhysRevX.4.021016; Sartori & Pigolotti 2015 PRX
    doi:10.1103/PhysRevX.5.041039; Piñeros & Tlusty 2020 PRE
    doi:10.1103/PhysRevE.101.022415; Chiuchiù, Tu & Pigolotti 2019 PRL
    doi:10.1103/PhysRevLett.123.038101; Poulton, ten Wolde & Ouldridge 2019 PNAS
    doi:10.1073/pnas.1808775116; Pigolotti & Sartori 2016 J Stat Phys
    doi:10.1007/s10955-015-1399-2; Gaspard 2016 PRE doi:10.1103/PhysRevE.93.042420;
    Aslyamov & Esposito 2024 PRL doi:10.1103/PhysRevLett.132.037101; Ptaszyński,
    Aslyamov & Esposito 2024 PRL doi:10.1103/PhysRevLett.133.227101; Liu & Gu 2025
    Commun Phys doi:10.1038/s42005-025-01982-w; Di Terlizzi & Baiesi 2018 J Phys A
    doi:10.1088/1751-8121/aaee34; Maes 2020 Phys Rep
    doi:10.1016/j.physrep.2020.01.002; Johnson 1993 Annu Rev Biochem
    doi:10.1146/annurev.bi.62.070193.003345; Johnson 2010 BBA
    doi:10.1016/j.bbapap.2010.01.006; Malone et al. 2021 PNAS
    doi:10.1073/pnas.2102516118; Clayton et al. 1979 JBC
    doi:10.1016/S0021-9258(17)37742-6 and Wu, Nossal & Benkovic 1998 Biochemistry
    doi:10.1021/bi980835a (fidelity bought with nucleotide turnover in T4).
  All DOIs above were resolved against Crossref on 2026-12-18; none retracted.

---

## 7. Anticipated referee objections and answers

1. *Why activity and not energy?* Each transition is a binding, unbinding or
   chemical event that occupies the enzyme and consumes substrate; traffic is the
   natural kinetic resource (response formulas are written in edge traffic,
   Aslyamov & Esposito 2024). Energy bounds exist (Wong 2018, Yu 2022, Ravi 2026);
   ours is the complementary axis, and it separates stall from discard sharply.
2. *Equal supply of right and wrong substrate.* The template assumes it (as
   Hopfield). State it; the data analyses use per-checkpoint partitions, which do
   not depend on supply.
3. *Stalling costs time.* Yes; quantify (T7 ~$10^{-3}$ of run time) and note that
   at fixed activity time is not the constraint.
4. *Data heterogeneity.* Temperatures differ (T7, Pol ε 20 °C; Pol γ, ribosome
   37 °C; RB69 25 °C); Pol γ from abstracts; synthetase release rate unmeasured
   (scanned); n-1/n-2 stalls are lower bounds. Show ranges.
5. *Terminology clash with "stalling"* (Ravasio 2026). Define early.
6. *Sartori & Pigolotti call T7 energetic.* Different step (incorporation vs
   post-error partition).

---

## 8. Suggested structure (Nature Physics article, ~3000 words + Methods)

1. Introduction: copying fidelity, Hopfield, energy-centred literature; activity
   as the missing axis; question: what does a transition budget allow?
2. Model (Fig. 1).
3. The throughput–error frontier (R1–R2, Theorems 2–5, Fig. 2).
4. Two ways to discriminate (Theorem 3 single-step form, Theorem 6).
5. Six machines on one plane (Fig. 3, Fig. 4).
6. Predictions (SARS-CoV-2, T7 turnover, synthetases).
7. Discussion: why stall; limits; outlook (other machines, in vivo tests).
Methods: definitions; series design; proof sketches; numerical certification;
data extraction (table of all rates with sources); code availability.
SI: full proofs (THEORY.md §10–11), audits, stage shedding, $J_c$.

---

## 9. What the authors must supply (the "faltante")

- Author list, affiliations (INMEGEN), corresponding author, ORCIDs, funding,
  competing interests, author contributions.
- PDFs of Clayton et al. 1979 JBC and Muzyczka et al. 1972 JBC (T4 mutator/antimutator error vs turnover; quantitative test of the law's collapse).
- PDFs to confirm details (not read in full): Ravasio 2026 *Science*;
  Dangerfield & Johnson 2023 *JBC*; Ferron 2018 *PNAS* (any nsp12 mismatch
  extension rate?); Johnson & Johnson 2001 *JBC* (Pol γ single-mismatch rates);
  Kuchta et al. 1987–88 *Biochemistry* (Klenow, to add a machine); Muzyczka 1972
  *JBC* / Clayton 1979 *JBC* (measured turnover ratio).
- Decision on title and target journal.
- Code/data availability statement: repository URL and a release/DOI (e.g. Zenodo).
- Confirmation of all numbers in §4 against the PDFs (Tables 4–5 of Dangerfield
  2022 already confirmed by the authors).

---

## 10. Repository map

- `THEORY.md` — all derivations; §10 approach law and converse (Lemma 1,
  Theorems 1–5), §11 stalling (Theorem 6) and every data analysis; status table §9.
- `docs/estado_del_arte.md` — state-of-the-art review (Spanish), with verified DOIs.
- `hopfield/series.py` — series design in closed form; `hopfield/collapse.py` —
  numerical optimum `jmax_at_ratio`, $J_c$.
- `checks/converse.py`, `checks/stalling.py` — adversarial audits of the theorems.
- `checks/t7.py`, `checks/polymerases.py`, `checks/ribosome.py`,
  `checks/discard_machines.py` — data analyses; outputs `data/dec2026/*.json`.
- `checks/efficiency_law.py`, `checks/ribosome_variants.py`, `checks/time_cost.py`,
  `checks/optimal_loss.py`, `checks/rnap.py` — §12–14.
- `checks/exponent_law.py` — law vs numerics (`data/dec2026/exponent_law.json`).
- `test/test_core.py` — 38 tests (`source env.sh && python -m pytest -q test`).

---

# PART B — THEORY.md §10–14 (proofs, audits, data analyses)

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

### Theorem 6: stalling is free in activity

The template discriminates only by discard: every W rate into 0 is $F$ times the R
rate, every other W rate equals its R rate. Real proofreaders also *stall*: a
polymerase extends a mismatched primer far more slowly than a matched one. Let
the W branch keep the binding rates out of 0, multiply the discard rates by $F$,
and divide every other move out of bound state $i$ (to $j\ge1$), and the
product step out of $m$, by a stall factor $S_i\ge1$. Define the error by the
product fluxes, $\varepsilon=(\pi_W(m)/S_m)/\pi_R(m)$.

**Theorem 6.** (i) The stalled machine has exactly the error, the productive
current and the traffic of the discard-only machine with state-dependent
discrimination $F_i=F S_i$. (ii) For a discard-only machine with
$F_i\le F_{\max}$, the error and the W traffic are at least those with all
$F_i=F_{\max}$. Hence Theorems 1–5 hold for stalling machines with
$F\to F_{\rm eff}=F\max_iS_i$, and exactly with $F\to FS$ when $S_i\equiv S$.

*Proof.* (i) In W, the generator of the stalled machine is
$Q'=DQ_F$, where $Q_F$ is the generator of the discard-only machine with
$F_i=FS_i$ and $D={\rm diag}(1,1/S_1,\dots,1/S_m)$. Hence
$\pi'=\pi_F D^{-1}$: occupancies of bound states grow by $S_i$ and the
occupancy of 0 is unchanged. Every flux $\pi'_iQ'_{ij}=\pi_{F,i}Q_{F,ij}$ is
unchanged, so traffic is unchanged, and the product flux out of $m$,
$\pi'_m k/S_m=\pi_{F,m}k$, is that of the discard-only machine. R is untouched.
(ii) Write the discard rate $F_{\max}k_{i0}$ as $F_ik_{i0}+(F_{\max}-F_i)k_{i0}$:
an extra killing clock. Coupled on the same path, each W excursion from 0 is
cut short at the first ring of the extra clock, so its time in every bound
state and its number of jumps can only fall. The occupancy of $m$ relative to
0 and the W traffic are monotone in each $F_i$. Theorem 3 bounds $\varepsilon$
from below in terms of $h$, which lives in R; Theorems 2 and 5 bound
$J/\text{traffic}$ by a function increasing in $R$; both survive the
replacement. $\square$

Stalling costs time, not activity: a stalled complex waits without jumping.
Its only price is that the enzyme is held while it waits, which matters in
proportion to how often it holds a wrong intermediate. Audit:
`checks/stalling.py` (`data/dec2026/stalling.json`): equivalence to
$10^{-14}$ on 2000 random machines with uniform and per-state stalls;
monotonicity never violated; Theorems 2 and 3 with $F_{\max}$ under adversarial
search, worst $-1\times10^{-7}$ and $+9\times10^{-16}$ (rounding).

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
(induced fit), which Theorem 6 makes free in activity. Johansson, Zhang &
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
is free in activity (Theorem 6) but costs occupancy, and each discard destroys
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

---

# PART C — ESTADO DEL ARTE

# Estado del arte: corrección cinética con presupuesto de actividad

Nadie ha publicado una cota del flujo de producto de la corrección cinética en
función de la actividad dinámica total, ni un converso que valga para toda red de
tasas. La ley $J_{\max}=\tfrac A4[\delta/((m-1)(1-1/F))]^{m-1}$ y los Teoremas 1 a 5
son nuevos. Las otras dos piezas del artículo tienen antecedentes cercanos que hay
que citar y de los que hay que distinguirse: la idea de que discriminar hacia
adelante escapa al costo que paga el descarte ya existe para la energía, y el
análisis de varias máquinas con una sola cota ya se hizo para la disipación. Lo que
no existe es la versión con actividad, la equivalencia exacta $S\leftrightarrow FS$,
y la descomposición de la selectividad observada en frenado y descarte para muchas
máquinas a la vez.

## El eje de la actividad

### Cotas por actividad dinámica

La actividad (tráfico, frenesí) se ha usado como recurso para acotar precisión,
velocidad y respuesta, pero no el flujo de una máquina que discrimina. Las cotas
genéricas acotan la precisión de corrientes ([Di Terlizzi 2018](https://doi.org/10.1088/1751-8121/aaee34) (not read in full)),
la velocidad de evolución ([Shiraishi 2018](https://doi.org/10.1103/PhysRevLett.121.070601) (not read in full)) y la
precisión de la respuesta a perturbaciones ([Liu 2025](https://doi.org/10.1038/s42005-025-01982-w)), y
[Maes 2020](https://doi.org/10.1016/j.physrep.2020.01.002) (not read in full) da el marco del frenesí. Las
fórmulas exactas de respuesta de [Aslyamov 2024](https://doi.org/10.1103/PhysRevLett.132.037101)
expresan la respuesta a una fuerza en términos del tráfico de cada arista, lo que
respalda tomar el tráfico como el recurso cinético natural.

El antecedente más cercano a nuestro Teorema 1 es reciente y lateral.
[Hasegawa 2026](https://doi.org/10.48550/arXiv.2605.24365) acota por abajo el error de
un clasificador binario construido con dos procesos de Markov usando solo la
actividad integrada en el tiempo: con actividad cero el error es 1/2. Es una
decisión en tiempo finito leída en el estado final; no tiene flujo de producto, ni
el piso $F^{-m}$, ni dependencia en el número de etapas, ni se aplica a la plantilla
de Hopfield. [Yang 2026](https://doi.org/10.1103/c8kc-rklj), en *Phys. Rev. Research*,
es el más cercano en espíritu: en la red de cuatro estados de T7 y el ribosoma
muestra que la incorporación y la corrección inútil comparten el tráfico de una
sola arista, un "ancho de banda cinético". Es una desigualdad para una arista de
una red; no hay presupuesto total, ni ley con $m$, ni converso. Nuestro artículo
generaliza ambos: el flujo máximo a error dado, con presupuesto total y para toda
red.

### Cotas por fuerza y por tamaño

El eje que complementamos está bien establecido.
[Owen 2020](https://doi.org/10.1103/PhysRevX.10.011066) acota la respuesta y la
discriminación por la fuerza termodinámica máxima de un ciclo, con la corrección
de Hopfield como ejemplo, y [Owen 2023](https://doi.org/10.1038/s41467-023-36705-8)
acota la sensibilidad por el tamaño del soporte de la perturbación, de donde sale
que la discriminación crece como mucho con una potencia por etapa.
[Liang 2026](https://doi.org/10.48550/arXiv.2608.06368) llega a la misma estructura de
"una potencia de selectividad por punto de control" desde las sensibilidades de
tiempos de primer paso. Ninguno de los tres involucra flujo de producto ni
actividad. [Ptaszyński 2024](https://doi.org/10.1103/PhysRevLett.133.227101) muestra que
la respuesta a perturbaciones de barreras cinéticas se paga en disipación; es el
contraste natural de nuestro Teorema 6, donde frenar no cuesta actividad.

## Velocidad, error y costo en la corrección

### Compromisos energéticos y de velocidad

La corrección cinética nació como un compromiso entre error, energía y retraso
([Hopfield 1974](https://doi.org/10.1073/pnas.71.10.4135) (not read in full)), y la
literatura moderna lo ha cuantificado casi siempre en disipación.
[Murugan 2012](https://doi.org/10.1073/pnas.1119911109) identificó regímenes donde la
corrección cambia velocidad por error, y [Murugan 2014](https://doi.org/10.1103/PhysRevX.4.021016)
mostró que la topología de la red acota el exponente del error.
[Sartori 2015](https://doi.org/10.1103/PhysRevX.5.041039) acotó el error con la
producción de entropía, [Piñeros 2020](https://doi.org/10.1103/PhysRevE.101.022415) situó
a T7 y al ribosoma frente a la relación de incertidumbre termodinámica, y
[Chiuchiù 2023](https://doi.org/10.1088/1367-2630/acc757) (not read in full) calculó
frentes de Pareto de velocidad, error y disipación, con mejores frentes al añadir
etapas. [Çetiner 2026](https://doi.org/10.48550/arXiv.2608.25748) muestra que el lugar
donde se gasta la energía fija la profundidad de la corrección; es una cuestión de
dónde se impulsa la cascada, distinta de nuestro "último punto de control fuerte".

El paralelo energético más directo de nuestra ley es
[Yu 2022](https://doi.org/10.1098/rsif.2021.0883): una cota cerrada de error contra costo
(NTP por producto) para $n$ etapas con discriminación en las tasas de salida, con
diseño óptimo de cocientes uniformes, aplicada a T7, al ribosoma y a IleRS. Nuestro
resultado es su análogo en actividad, con flujo en lugar de costo, converso para
toda red y un óptimo distinto (cadena con el último punto fuerte).

### Discriminación cinética contra energética

La distinción entre discriminar por las tasas de salida (energética) y por las
tasas hacia adelante (cinética) es clásica en esta literatura y hay que alinear
nuestras definiciones con ella. [Sartori 2013](https://doi.org/10.1103/PhysRevLett.110.188101)
la formalizó en un modelo de un paso y clasificó a la polimerasa de T7 como
energética y a Pol γ como cinética; [Pigolotti 2015](https://doi.org/10.1007/s10955-015-1399-2)
mostró que el "ajuste inducido" alcanza errores muy bajos, y
[Poulton 2019](https://doi.org/10.1073/pnas.1808775116) que en el copiado persistente toda
discriminación duradera es cinética. [Chiuchiù 2019](https://doi.org/10.1103/PhysRevLett.123.038101)
clasificó al ribosoma y a un modelo de T7 como discriminadores hacia adelante a
partir de correlaciones entre error y velocidad. Ninguno dice que la discriminación
hacia adelante sea gratis en algún recurso. La tensión con Sartori 2013 se resuelve
por la etapa: ellos ajustan la incorporación en el sitio de polimerización y
nosotros la competencia entre exonucleasa y extensión después del error.

Que discriminar hacia adelante escape al costo del descarte ya está probado para la
energía. [Wong 2018](https://doi.org/10.1103/PhysRevE.98.012420) acota error, velocidad y
disipación cuando la discriminación está solo en las aristas de disociación y da un
ejemplo con discriminación interna que rompe la cota, y
[Ravi 2026](https://doi.org/10.48550/arXiv.2612.11104), publicado el 4 de diciembre,
prueba esa conjetura para toda la clase y construye contraejemplos exactos cuando el
factor catalítico supera al de salida. Nuestro Teorema 6 es la contraparte en
actividad, con una equivalencia exacta ($S$ entra como $F\cdot S$) que ellos no tienen.
La otra mitad, que el descarte cuesta producto correcto, generaliza el compromiso
lineal medido en el ribosoma por [Johansson 2012](https://doi.org/10.1073/pnas.1116480109):
en su esquema la precisión es $A=1+(d-1)\ell$, con $\ell$ la fracción de cognados
rechazados ([Zhang 2015](https://doi.org/10.1073/pnas.1506823112)), que es nuestro
Teorema 3 para un punto de control con igualdad. El teorema lo extiende a cualquier
red con $m$ etapas.

### Frenar después del error

"Frenar" tiene ya otro sentido en la literatura reciente, y hay que definir el
nuestro desde el resumen. [Ravasio 2026](https://doi.org/10.1126/science.adt1275) (not read in full),
en *Science*, propone que la corrección evolucionó por velocidad, porque el atasco
tras un error cuesta más tiempo que corregirlo, y
[Biswas 2026](https://doi.org/10.48550/arXiv.2606.12795) muestra que las fluctuaciones de
esos atascos deciden cuándo la corrección acelera. Ambos hablan del retraso que causa
un error ya incorporado; nosotros, de la extensión lenta del sustrato equivocado
como mecanismo de discriminación.

## Datos de máquinas reales

### Varias máquinas en un mismo plano

El análisis de máquinas reales con un solo marco existe, pero siempre para dos o
tres sistemas y como optimización de un modelo. [Banerjee 2017](https://doi.org/10.1073/pnas.1614838114)
mostró que T7 y el ribosoma optimizan velocidad y no precisión;
[Mallory 2019](https://doi.org/10.1021/acs.jpcb.9b03757) (not read in full) ordenó los
compromisos entre velocidad, disipación, error y ruido en los mismos sistemas; y
[Yu 2020](https://doi.org/10.1021/acs.jpclett.0c01073) encontró a IleRS cerca de una cota
de error contra disipación. [Savir 2013](https://doi.org/10.1016/j.cell.2013.03.032) (not read in full)
argumentó que el paisaje del ribosoma es un decodificador óptimo. Lo nuestro añade
seis máquinas de cuatro clases y descompone la selectividad observada, no la de un
modelo ajustado.

### Polimerasas y la evidencia de frenado

Que la polimerasa se detiene después de un error es conocido desde los trabajos de
Johnson ([Johnson 1993](https://doi.org/10.1146/annurev.bi.62.070193.003345) (not read in full);
[Johnson 2010](https://doi.org/10.1016/j.bbapap.2010.01.006) (not read in full)), y la
fuente de nuestras tablas de T7 lo dice expresamente
([Dangerfield 2022](https://doi.org/10.1016/j.jbc.2022.101627)). Lo que no hacen es separar
la selectividad en frenado y descarte, traducirla en producto perdido, ni comparar
máquinas. [Gaspard 2016](https://doi.org/10.1103/PhysRevE.93.042420) modeló T7 y Pol γ con
exonucleasa y atribuyó la ganancia a que un error frena la siguiente incorporación.
El costo de corregir se ha medido poco: con T4, más actividad de exonucleasa compra
fidelidad a costa de recambio de nucleótidos
([Clayton 1979](https://doi.org/10.1016/S0021-9258%2817%2937742-6) (not read in full);
[Wu 1998](https://doi.org/10.1021/bi980835a) (not read in full)), pero no hay un número
moderno de dNMP por nucleótido incorporado, que es la predicción que hacemos para T7.
La transferencia entre los sitios de polimerasa y exonucleasa depende de los
nucleótidos libres ([Dangerfield 2023](https://doi.org/10.1016/j.jbc.2022.102744) (not read in full)),
lo que hay que leer antes de fijar esa predicción.

### Sintetasas y coronavirus

Para las sintetasas hay acuerdo en que la transferencia no discrimina y el descarte
sí, y antecedentes en costo. [Fersht 1977](https://doi.org/10.1021/bi00624a034) (not read in full)
midió el rechazo de valina por IleRS y argumentó que gran parte de la edición es
previa a la transferencia; un revisor lo sabrá, y conviene basar el caso de descarte
puro en la edición posterior y en enzimas sin edición previa. Para el SARS-CoV-2,
[Baddock 2022](https://doi.org/10.1093/nar/gkab1303) confirma que la exonucleasa no prefiere
los extremos mal apareados y que el complejo de la polimerasa la estimula, y
[Malone 2021](https://doi.org/10.1073/pnas.2102516118) (not read in full) muestra que un extremo
mal apareado se deshilacha y retrocede por el túnel de entrada. Ambos apoyan que la
selectividad venga de la polimerasa. [Mallory 2021](https://doi.org/10.1021/acs.jpclett.1c00190) (not read in full)
ya analizó costo y beneficio de la corrección del coronavirus, lo que afecta el
encuadre pero no la predicción. No encontramos ninguna medición de la extensión de
un cebador mal apareado por nsp12/7/8; el candidato a revisar es
[Ferron 2018](https://doi.org/10.1073/pnas.1718806115) (not read in full).

## Lo que es nuevo y lo que hay que citar

Son nuevos la ley $J_{\max}$ con su converso para toda red, el Teorema 6 con la
equivalencia exacta, la descomposición de la selectividad observada de seis
máquinas en frenado y descarte, y la predicción para el SARS-CoV-2. Hay que
presentar el Teorema 6 como la contraparte en actividad de Wong 2018 y Ravi 2026, el
tope por descarte como generalización del compromiso de Ehrenberg, el plano de
máquinas como extensión de Yu 2022, y definir "frenar" frente a Ravasio 2026. Quedan
por leer completos Ravasio 2026, Dangerfield 2023 y Ferron 2018.
