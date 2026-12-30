# Changelog

## v1.1-prl

The revision: the exponent is the depth, and the manuscript sources are in the
repository.

- The exponent of the activity law is the number of discriminating checkpoints
  a route crosses in series, not the cycle rank of the discriminating edges.
  Networks with parallel routes separate the two: a fork with two
  discriminating discards on different routes behaves as one checkpoint, and a
  diamond with three, two in series, as two. `data/manuscript/cycle_rank.json`
  is replaced by `depth_exponents.json`.
- Added `manuscript/topology_exponents.py`, which optimises the fork and the
  diamond against chains under one protocol, so Table S2 compares like with
  like.
- Added `manuscript/activity_vs_affinity.py`, the comparison with the energetic
  bound: affinity buys distance to the Hopfield floor exponentially and
  activity buys it as a power.
- Added `manuscript/fig3_stats.py`: the P values of Fig. 3b, the reassignment
  null that permutes the wrong-branch rates while every loss stays in place,
  and the discard-only comparison of Table S3.
- Removed six of the earlier twenty-two checkpoints. They were scenarios, not
  measurements: two synthetases at three assumed forward rates each.
- Added `checks/t7_currencies.py`. It asks whether dynamical activity and
  entropy production ever select different designs, using the free-energy drops
  measured for T7 DNA polymerase. They do not: at fixed error, raising the
  discard discrimination changes `J/A` by under 8% while `J/sigma` falls by 61
  to 72%. The branch asymmetry that would separate them is the one quantity the
  published kinetics leave undetermined, so the script sweeps it over the whole
  range those kinetics allow rather than fixing it.
- Put `manuscript/prl.tex` and `manuscript/supplement.tex` in the repository.

## v1.0-prl

The version submitted to Physical Review Letters.

- Corrected the stalling theorem. The earlier Theorem 6 claimed that stalling
  the wrong branch leaves every flux, and so the dynamical activity, unchanged.
  It does not: normalisation divides every flux by `Z = sum_i pi_i / d_i`, so
  both the throughput and the activity fall, the activity faster. What rises is
  their ratio.
- Replaced `checks/stalling.py`. The old check compared unnormalised fluxes and
  would have passed whatever the code did. The new one compares `J/A` and
  validates the closed form against an exact rational solve, because at large
  stall factors the error ratio falls below 1e-40 and double precision returns
  noise there.
- Corrected the range of the `J/A` rise over `F = 5..100` and
  `x/e = 0.005..0.5`: it is 0.007% to 23.7%, not 0.2% to 20%.
- Restored, in `checks/stalling.py`, the part of the old Theorem 6 that is
  true: the error of a stalled machine is that of a discard-only machine with
  `F_i = F S_i`, on an arbitrary rate matrix. The old check obtained the
  current and the traffic by normalising the two branches separately, as if
  they were two machines rather than two branches of one, which is why it saw
  them unchanged. `test_stalling_moves_the_fluxes` now covers the fluxes.
- Rewrote Theorem 6 in `THEORY.md`. The proof read the unnormalised weight
  vector as a distribution; it sums to `Z > 1`, and dividing by `Z` does not
  treat the two branches alike because they share one normalisation. The
  error identity and the monotonicity survive; the claim about the current
  and the traffic does not.
- Filled in the authors and the version in `CITATION.cff`, which still held
  placeholders.
- The sixteen checkpoints of Table S1 are now in the repository, under
  `data/manuscript/`, together with the optimisation, the cycle-rank scan and
  the engineered-enzyme data behind the figures. `checks/polymerases.py` held
  a different set: nine entries, two of them RB69, without the Klenow rows or
  three of the four Pol gamma rows. The paper's table has no RB69.
- Added `manuscript/figures.py`, which draws all four figures from those
  files. The figures are no longer tracked; `make -C manuscript figures`
  regenerates them. It reproduces the published regression exactly: slope
  -4.94 decades, r = -0.763, n = 16, leave-one-enzyme-out -5.29 to -3.71.
- Added matplotlib and pandas to `requirements.txt`, which the figures need.
- Added the manuscript sources under `manuscript/`.
- Removed `docs/CLAUDE_CHAT_BUNDLE.md` and `docs/MANUSCRIPT_BRIEF.md`, which
  were scaffolding for drafting the paper and are superseded by it.
- The built PDFs are no longer committed; `make -C manuscript` rebuilds them.
