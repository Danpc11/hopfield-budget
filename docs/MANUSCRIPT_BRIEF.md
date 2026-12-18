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
