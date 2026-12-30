"""Activity and entropy production under T7 DNA polymerase's measured rates.

The Letter bounds proofreading accuracy by dynamical activity rather than by
free energy.  A referee may reasonably ask whether the two currencies ever
pick different designs, and if so which of them a real enzyme obeys.

This script answers that for the one proofreader whose forward and reverse
rates have been resolved step by step.  It builds a three-checkpoint chain,
gives each edge the free-energy drop measured for T7, holds the error fixed
with the stall factor while sweeping the discard discrimination F, and
compares J/A against J/sigma.

The outcome is a null result, and that is the point: raising F at fixed error
changes J/A by less than 8% while J/sigma falls by 61 to 72%.  The two
currencies do not select opposite designs, and neither is improved by raising
F.  The asymmetry between branches that *would* separate them is the one
quantity the published kinetics leave undetermined, which is why the range of
the wrong branch's advance drive is swept rather than fixed.

Provenance of every drive, in kT:

  binding, right branch   +1.715   ln([dNTP]/Kd), Kd = 18 uM           [Patel]
  binding, wrong branch   -4.248   ln([dNTP]/Kd), Kd = 6 to 8 mM        [Wong]
  advance, right branch   +1.099   ln(300/100), the conformational
                                   change preceding chemistry          [Patel]
  advance, wrong branch   +1.099 to -6.377   NOT MEASURED, see below
  discard                 20       taken irreversible

[dNTP] = 100 uM throughout, the physiological value Patel et al. use for
their own free-energy profile.

The wrong branch's advance drive is the undetermined quantity.  Wong et al.
state that the reverse reaction cannot be measured, that the internal
equilibrium constants are therefore inaccessible, and that in their free-energy
diagrams these were fixed at the correct-incorporation values.  That gives the
upper end, +1.099, equal to the right branch.  The lower end comes from their
own Appendix: a forward conformational rate of at least 0.17 s^-1 with the
reverse rate at the right-branch value of 100 s^-1 admits an equilibrium
constant as low as 1.7e-3, a step uphill by 6.377 kT.

The chain is a model, not T7's topology: T7 carries one nucleotide-selection
checkpoint and a separate exonuclease site.  What is taken from T7 is the set
of measured free-energy drops, not the wiring.

Sources:
  Patel, Wong & Johnson, Biochemistry 30, 511 (1991).  10.1021/bi00216a029
  Wong, Patel & Johnson, Biochemistry 30, 526 (1991).  10.1021/bi00216a030

Run:  python checks/t7_currencies.py
"""

import os
import sys

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from hopfield.core import Net  # noqa: E402

# --- the measured drives ---------------------------------------------------
DNTP, KD_RIGHT, KD_WRONG = 100.0, 18.0, 7000.0     # uM
D_BIND_RIGHT = np.log(DNTP / KD_RIGHT)             # +1.715 kT
D_BIND_WRONG = np.log(DNTP / KD_WRONG)             # -4.248 kT
D_ADV_RIGHT = np.log(3.0)                          # +1.099 kT, K = 300/100
D_ADV_WRONG_ASSUMED = np.log(3.0)                  # Wong's own assumption
D_ADV_WRONG_LIMIT = np.log(0.17 / 100.0)           # -6.377 kT, their bound
D_DISCARD = 20.0

TARGET_ERROR = 1e-6
M = 3


def chain(m, F, S, d_adv_wrong,
          d_adv_right=D_ADV_RIGHT, d_bind_right=D_BIND_RIGHT,
          d_bind_wrong=D_BIND_WRONG, d_discard=D_DISCARD,
          u=1.0, e=1.0, x=0.05, kb=1.0):
    """Throughput, activity, entropy production and error of the chain.

    Every edge is reversible with k_back = k_forward * exp(-drive).  The wrong
    branch discards F times faster and advances S times slower; the first
    checkpoint does not stall.
    """
    right = lambda i: i                 # noqa: E731
    wrong = lambda i: m + i             # noqa: E731
    edges = [(0, right(1), kb, kb * np.exp(-d_bind_right)),
             (0, wrong(1), kb, kb * np.exp(-d_bind_wrong))]
    for i in range(1, m + 1):
        fwd = u if i == 1 else e
        stall = 1.0 if i == 1 else S
        nxt_r = right(i + 1) if i < m else 0
        nxt_w = wrong(i + 1) if i < m else 0
        edges += [
            (right(i), nxt_r, fwd, fwd * np.exp(-d_adv_right)),
            (right(i), 0, x, x * np.exp(-d_discard)),
            (wrong(i), nxt_w, fwd / stall, (fwd / stall) * np.exp(-d_adv_wrong)),
            (wrong(i), 0, F * x, (F * x) * np.exp(-d_discard)),
        ]
    net = Net(1 + 2 * m, edges)
    pi = net.pi
    activity = sum(pi[i] * kf + pi[j] * kb_ for i, j, kf, kb_ in edges)
    last = u if m == 1 else e
    J = pi[right(m)] * last
    err = pi[wrong(m)] * (last / (1.0 if m == 1 else S)) / J
    return J, activity, net.epr(), err


def stall_for_error(F, d_adv_wrong, target=TARGET_ERROR, m=M):
    """The stall factor S that puts the chain at the target error."""
    def gap(log_S):
        return np.log(chain(m, F, np.exp(log_S), d_adv_wrong)[3] / target)
    return np.exp(brentq(gap, -5, 45))


def sweep(d_adv_wrong, F_values=None, m=M):
    """J/A and J/sigma along F, with the error held fixed at each point."""
    F_values = np.geomspace(1.5, 3000, 40) if F_values is None else F_values
    rows = []
    for F in F_values:
        S = stall_for_error(F, d_adv_wrong, m=m)
        J, A, sigma, err = chain(m, F, S, d_adv_wrong)
        rows.append((F, S, J / A, J / sigma, err))
    return np.array(rows)


def main():
    print(__doc__.split("Provenance")[0].strip())
    print()
    print("drives (kT):  bind %+.3f / %+.3f    advance %+.3f / %+.3f to %+.3f"
          % (D_BIND_RIGHT, D_BIND_WRONG, D_ADV_RIGHT,
             D_ADV_WRONG_ASSUMED, D_ADV_WRONG_LIMIT))
    print("binding discrimination %.0f-fold; error held at %.0e; m = %d\n"
          % (KD_WRONG / KD_RIGHT, TARGET_ERROR, M))

    print("  advance drive        J/A              change     J/sigma          change")
    worst_JA, worst_Jsigma = 0.0, 0.0
    for d_w, tag in [(D_ADV_WRONG_ASSUMED, "  (equal, as Wong assumes)"),
                     (0.0, ""), (-2.0, ""), (-4.0, ""),
                     (D_ADV_WRONG_LIMIT, "  (uphill limit)")]:
        o = sweep(d_w)
        dJA = 100 * (o[-1, 2] / o[0, 2] - 1)
        dJs = 100 * (o[-1, 3] / o[0, 3] - 1)
        span_JA = 100 * (o[:, 2].max() / o[:, 2].min() - 1)
        worst_JA = max(worst_JA, span_JA)
        worst_Jsigma = max(worst_Jsigma, -dJs)
        assert np.allclose(o[:, 4], TARGET_ERROR, rtol=1e-6), "error not held"
        print("  %+6.2f kT   %.5f -> %.5f  %+6.2f%%   %.5f -> %.5f  %+6.1f%%%s"
              % (d_w, o[0, 2], o[-1, 2], dJA, o[0, 3], o[-1, 3], dJs, tag))

    print("\n  J/A varies by at most %.1f%% over the admissible range;"
          % worst_JA)
    print("  J/sigma falls by up to %.1f%%." % worst_Jsigma)

    assert worst_JA < 10.0, "J/A moved more than the Letter claims"
    assert worst_Jsigma > 55.0, "J/sigma fell less than the Letter claims"

    # the sentence in Limitations quotes these two bounds
    o_assumed, o_limit = sweep(D_ADV_WRONG_ASSUMED), sweep(D_ADV_WRONG_LIMIT)
    lo = 100 * (o_assumed[-1, 3] / o_assumed[0, 3] - 1)
    hi = 100 * (o_limit[-1, 3] / o_limit[0, 3] - 1)
    print("\n  Letter, Limitations: J/A under 8%% (full span %.1f%%),"
          "\n  J/sigma falls %.0f to %.0f%%." % (worst_JA, -lo, -hi))
    assert 60 < -lo < 62 and 71 < -hi < 74
    print("\nAll checks passed.")


if __name__ == "__main__":
    main()
