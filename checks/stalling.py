"""Stalling under a finite activity budget.

This replaces the earlier claim that stalling the wrong branch leaves every
flux, and therefore the traffic, unchanged.  It does not.  Normalisation is
not free: the stationary weights divide by Z = sum_i pi_i / d_i, so the
current and the activity both fall.  What rises is their ratio, and that is
the quantity the activity bound is about.

The error ratio of a stalled chain falls below 1e-40 at large S, which double
precision cannot resolve, so the closed form is validated against an exact
rational solve of the same chain rather than a floating-point one.

Run:  python checks/stalling.py
"""
import os
import sys
from fractions import Fraction as Fr

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import converse as cv  # noqa: E402


# ----------------------------------------------------------------- the chain
# States 0, R1..Rm, W1..Wm.  Checkpoint 1 advances at u and does not stall;
# 2..m advance at e and are stalled by S in the wrong branch.  The wrong
# branch discards F times faster throughout.

def rates(m, F, S, u, e, x, kb):
    n = 1 + 2 * m
    Q = [[0 * u for _ in range(n)] for _ in range(n)]
    R = lambda i: i
    W = lambda i: m + i
    Q[0][R(1)] += kb
    Q[0][W(1)] += kb
    for i in range(1, m + 1):
        f = u if i == 1 else e
        sr = 1 if i == 1 else S
        Q[R(i)][R(i + 1) if i < m else 0] += f
        Q[R(i)][0] += x
        Q[W(i)][W(i + 1) if i < m else 0] += f / sr
        Q[W(i)][0] += F * x
    return Q, R, W


def stationary_exact(Q):
    """Exact stationary distribution by Gaussian elimination over Fractions."""
    n = len(Q)
    A = [[Q[j][i] for j in range(n)] for i in range(n)]      # transpose
    for i in range(n):
        A[i][i] -= sum(Q[i])
    A[n - 1] = [Fr(1)] * n                                   # replace with sum = 1
    b = [Fr(0)] * n
    b[n - 1] = Fr(1)
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        b[c], b[p] = b[p], b[c]
        inv = Fr(1) / A[c][c]
        A[c] = [v * inv for v in A[c]]
        b[c] *= inv
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [A[r][k] - f * A[c][k] for k in range(n)]
                b[r] -= f * b[c]
    return b


def eps_exact(m, F, S, u=Fr(1), e=Fr(1), x=Fr(1, 20), kb=Fr(1)):
    F, S = Fr(F), Fr(S)
    Q, R, W = rates(m, F, S, u, e, x, kb)
    pi = stationary_exact(Q)
    fwd = u if m == 1 else e
    return (pi[W(m)] * (fwd / (Fr(1) if m == 1 else S))) / (pi[R(m)] * fwd)


def ja_exact(m, F, S, u=Fr(1), e=Fr(1), x=Fr(1, 20), kb=Fr(1)):
    """Exact throughput and activity."""
    F, S = Fr(F), Fr(S)
    Q, R, W = rates(m, F, S, u, e, x, kb)
    pi = stationary_exact(Q)
    fwd = u if m == 1 else e
    n = len(Q)
    return pi[R(m)] * fwd, sum(pi[i] * Q[i][j] for i in range(n) for j in range(n))


def eps_closed(m, F, S, u=Fr(1), e=Fr(1), x=Fr(1, 20)):
    F, S = Fr(F), Fr(S)
    return ((e + x) / (e + S * F * x)) ** (m - 1) * (u + x) / (u + F * x)


def flux_and_activity(m, F, S, u=1.0, e=1.0, x=0.05, kb=1.0):
    """Throughput and dynamical activity, in floating point.  Both are O(1),
    so double precision is adequate here; the error ratio is not."""
    Q, R, W = rates(m, F, float(S), u, e, x, kb)
    Q = np.array(Q, dtype=float)
    n = len(Q)
    Qg = Q.copy()
    np.fill_diagonal(Qg, -Q.sum(1))
    M = np.vstack([Qg.T, np.ones(n)])
    rhs = np.zeros(n + 1)
    rhs[-1] = 1.0
    pi = np.linalg.lstsq(M, rhs, rcond=None)[0]
    fwd = u if m == 1 else e
    return pi[R(m)] * fwd, float((pi[:, None] * Q).sum())


# ------------------------------------------------- the F_eff = F S identity
# This part of the old Theorem 6 survives: a stalled machine has the ERROR of a
# discard-only machine with F_i = F S_i, on an arbitrary rate matrix.  What did
# not survive is the claim about the current and the traffic, which the old
# check obtained by normalising the two branches separately, as if they were two
# machines rather than two branches of one.

def stalled_eps(K, m, F, S):
    """Error ratio of the stalled machine on an arbitrary rate matrix K."""
    KW = K.copy()
    KW[1:, 1:] /= np.asarray(S)[:, None]
    KW[1:, 0] *= F
    return cv.stat(KW)[m] / np.asarray(S)[-1] / cv.stat(K)[m]


def discard_only_eps(K, m, Fi):
    """Error ratio of the discard-only machine with per-state discrimination."""
    KW = K.copy()
    KW[1:, 0] *= Fi
    return cv.stat(KW)[m] / cv.stat(K)[m]


def equivalence(n, seed):
    """Worst log discrepancy of the error over n random networks: uniform S,
    per-state S_i, and the monotonicity of the error in F_i."""
    rng = np.random.default_rng(seed)
    worst = worst_h = worst_mon = 0.0
    for _ in range(n):
        m = int(rng.integers(2, 6))
        F = np.exp(rng.uniform(0.5, 7))
        K = np.exp(rng.normal(0, 3, (m + 1, m + 1)))
        np.fill_diagonal(K, 0)

        S = np.full(m, np.exp(rng.uniform(0, 8)))
        worst = max(worst, abs(np.log(stalled_eps(K, m, F, S)
                                     / discard_only_eps(K, m, F * S[0]))))

        S = np.exp(rng.uniform(0, 8, m))
        worst_h = max(worst_h, abs(np.log(stalled_eps(K, m, F, S)
                                          / discard_only_eps(K, m, F * S))))

        Fi = np.exp(rng.uniform(0.5, 7, m))
        k = rng.integers(m)
        Fj = Fi.copy()
        Fj[k] *= 1 + rng.uniform(0, 5)
        worst_mon = max(worst_mon, np.log(discard_only_eps(K, m, Fj)
                                          / discard_only_eps(K, m, Fi)))
    return worst, worst_h, worst_mon


# --------------------------------------------------------------- the checks

def check_closed_form():
    """Eq. (3) of the Letter, against an exact rational solve of the chain."""
    for m in (2, 3, 4, 5):
        for F in (5, 20, 100):
            for S in (1, 10, 1000, 10000):
                for x in (Fr(1, 200), Fr(1, 20), Fr(1, 2)):
                    a = eps_exact(m, F, S, x=x)
                    b = eps_closed(m, F, S, x=x)
                    assert a == b, "m=%d F=%s S=%s x=%s: %s != %s" % (m, F, S, x, a, b)
    return "exact"


def check_stalling_is_not_flux_preserving(m=4, F=20.0, S=1e4, x=0.05):
    """Stalling does NOT leave the fluxes alone.  Both the throughput and the
    activity fall, the activity faster, so their ratio rises."""
    J0, A0 = flux_and_activity(m, F, 1.0, x=x)
    J1, A1 = flux_and_activity(m, F, S, x=x)
    dJ = J1 / J0 - 1.0
    dA = A1 / A0 - 1.0
    dR = (J1 / A1) / (J0 / A0) - 1.0
    dec = float(np.log10(float(eps_closed(m, F, S) / eps_closed(m, F, 1))))
    assert dJ < 0 and dA < 0, "both must fall, not stay put"
    assert abs(dA) > abs(dJ), "the activity must fall faster than the throughput"
    assert dR > 0, "J/A must rise"
    # the values quoted in the Letter
    assert abs(100 * dJ - (-1.1)) < 0.05, 100 * dJ
    assert abs(100 * dA - (-6.0)) < 0.05, 100 * dA
    assert abs(100 * dR - 5.2) < 0.05, 100 * dR
    assert abs(dec + 11.1) < 0.05, dec
    return dJ, dA, dR, dec


def check_m2_is_exactly_flat():
    """With m = 2 only one checkpoint stalls, and J/A is exactly unchanged.
    Exact rational arithmetic, so this is an identity and not a near miss."""
    for F, x in ((5, Fr(1, 200)), (20, Fr(1, 20)), (100, Fr(1, 2))):
        J0, A0 = ja_exact(2, F, 1, x=x)
        J1, A1 = ja_exact(2, F, 10 ** 6, x=x)
        assert (J1 / A1) == (J0 / A0), "m=2 F=%s x=%s moved" % (F, x)
    return True


def check_ratio_never_falls():
    """Over the box quoted in the Letter, J/A never falls, and for m >= 3 it
    rises strictly.  The largest rise sits at small F and small discard rate."""
    out = []
    for F in np.geomspace(5.0, 100.0, 25):
        for x in np.geomspace(0.005, 0.5, 25):
            J0, A0 = flux_and_activity(4, F, 1.0, x=x)
            J1, A1 = flux_and_activity(4, F, 1e6, x=x)
            out.append((J1 / A1) / (J0 / A0) - 1.0)
    lo, hi = min(out), max(out)
    assert lo > 0, "J/A fell somewhere at m=4: %g" % lo
    assert hi < 0.25, hi
    assert 0.23 < hi, hi          # the value quoted in the Letter
    return lo, hi


def check_error_slope():
    """Raising S lowers the error with asymptotic slope -(m-1)."""
    S = np.logspace(2, 6, 40)
    out = {}
    for m in (2, 3, 4, 5):
        y = [float(np.log10(float(eps_closed(m, 20, Fr(s).limit_denominator(10**9)))))
             for s in S]
        slope = np.polyfit(np.log10(S), y, 1)[0]
        assert abs(slope + (m - 1)) < 0.01, "m=%d slope %.3f" % (m, slope)
        out[m] = slope
    return out


if __name__ == "__main__":
    check_closed_form()
    print("Eq. (3) reproduces an exact rational solve of the chain, exactly,")
    print("  over m = 2..5, F = 5..100, S = 1..1e4, x/e = 0.005..0.5.")

    dJ, dA, dR, dec = check_stalling_is_not_flux_preserving()
    print("m = 4, F = 20, x/e = 0.05, S = 1e4:")
    print("  throughput  %+.1f%%" % (100 * dJ))
    print("  activity    %+.1f%%" % (100 * dA))
    print("  J/A         %+.1f%%" % (100 * dR))
    print("  error       %.1f decades" % dec)

    check_m2_is_exactly_flat()
    print("m = 2, where only one checkpoint stalls: J/A exactly unchanged.")

    lo, hi = check_ratio_never_falls()
    print("m = 4, over F = 5..100 and x/e = 0.005..0.5: J/A rises by %.3f%% to %.1f%%,"
          % (100 * lo, 100 * hi))
    print("  never falls; the largest rise is at small F and a small discard rate.")

    sl = check_error_slope()
    print("error-vs-S asymptotic slope: " +
          ", ".join("m=%d %.3f" % (m, s) for m, s in sl.items()))

    print("")
    print("All checks passed.")
