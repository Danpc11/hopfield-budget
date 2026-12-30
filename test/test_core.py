"""
Fast tests (under one minute). They cover the exact identities and the checks
that, when they broke during development, produced wrong results.

    pytest -q
"""
import numpy as np
import pytest

from hopfield.core import Net, sigma_numeric, perspective
from hopfield import analytic as an
from hopfield import epistasis as ep
from hopfield import literature as lit


# ------------------------------------------------------------------ core ---
def unicycle(N=4, A=4.0, kb=1.0):
    f = kb * np.exp(A / N)
    return Net(N, [(i, (i + 1) % N, f, kb) for i in range(N)])


def test_epr_equals_current_times_affinity():
    """On a single cycle, sigma = J * A exactly (Schnakenberg)."""
    for A in (0.1, 1.0, 5.0, 20.0):
        net = unicycle(4, A)
        assert abs(net.epr() - net.mean_currents()[0] * A) < 1e-9 * max(net.epr(), 1)


def test_equilibrium_has_zero_epr():
    assert unicycle(4, 0.0).epr() < 1e-12


def test_covariance_rank_equals_cycle_rank():
    """Currents live in the cycle space, so rank(C) = m - n + 1."""
    rng = np.random.default_rng(0)
    n = 5
    edges = [(i, (i + 1) % n, 1.3, 0.7) for i in range(n)]
    edges += [(0, 2, 0.9, 1.1), (1, 4, 0.6, 1.4)]
    C = Net(n, edges).covariance()
    m = len(edges)
    w = np.linalg.eigvalsh(C)
    assert np.linalg.matrix_rank(C, tol=1e-8 * w.max()) == m - n + 1
    assert np.min(w) > -1e-10                      # positive semidefinite


def test_perspective_identity():
    """sigma = a phi(j/a) with a = 2 sqrt(f+ f-), the geometric traffic."""
    rng = np.random.default_rng(1)
    fp, fm = rng.uniform(0.01, 10, 500), rng.uniform(0.01, 10, 500)
    j, a = fp - fm, 2 * np.sqrt(fp * fm)
    assert np.max(np.abs(perspective(j, a) - (fp - fm) * np.log(fp / fm))) < 1e-10


def test_cosh_flux_force_relation():
    """j = a sinh(xi/2): the cosh gradient structure of Mielke, Peletier and Renger."""
    rng = np.random.default_rng(2)
    fp, fm = rng.uniform(0.01, 10, 500), rng.uniform(0.01, 10, 500)
    j, a, xi = fp - fm, 2 * np.sqrt(fp * fm), np.log(fp / fm)
    assert np.max(np.abs(j - a * np.sinh(xi / 2))) < 1e-10


def test_sigma_jointly_convex_in_one_way_fluxes():
    """Joint convexity: this is what makes the single-branch optimum global."""
    rng = np.random.default_rng(3)
    viol = 0
    for _ in range(4000):
        x, y = rng.uniform(0.02, 6, (2, 4)), rng.uniform(0.02, 6, (2, 4))
        t = rng.uniform()
        mid = sigma_numeric(t * x[0] + (1 - t) * y[0], t * x[1] + (1 - t) * y[1])
        ends = t * sigma_numeric(*x) + (1 - t) * sigma_numeric(*y)
        viol += int(mid > ends + 1e-9)
    assert viol == 0


# ------------------------------------------------------------- epistasis ---
def test_fixed_window_gives_exact_multiplicativity():
    assert ep.test_fixed_window(n=50_000) < 1e-9


def test_sign_constraint_never_negative():
    """A shared clock cannot give negative epistasis. This is what makes the model
    more falsifiable than the specificity model, which allows both signs."""
    r = ep.test_sign_constraint(n_trials=800, n=2000, seed=0)
    assert r["n_negative"] == 0
    assert r["E_min"] >= 1.0 - 1e-6


def test_closed_form_law():
    r = ep.test_closed_form(n_trials=6, n=120_000, seed=1)
    assert r["max_rel_error"] < 0.25


def test_epistasis_increases_with_window_heterogeneity():
    vals = [E for _, E in ep.sweep_cv([0.0, 0.5, 1.0, 2.0], n=60_000)]
    assert vals[0] == pytest.approx(1.0, abs=1e-9)
    assert all(vals[i] < vals[i + 1] for i in range(len(vals) - 1))


# -------------------------------------------------------------- analitico ---
M2_J0 = [5e-3, 2e-2, 4e-2, 8e-2, 1.3e-1]
M2_WALL_RATIO = [1.020, 1.088, 1.205, 1.538, 2.460]      # measured, F=50, 60 nodes


def test_closed_form_law_matches_sweep_with_no_free_parameter():
    """The law has no fitted parameter, so this is a direct test, not a fit."""
    w = [r / 50.0 ** 2 for r in M2_WALL_RATIO]
    c = an.check(M2_J0, w, 50.0)
    assert c["n_points"] == 5
    assert c["max_abs_residual"] < 0.02


def test_residuals_are_biased_low_by_the_search_bias():
    """The branch and bound reports the wall too high when it misses an
    incumbent, by about 1% (see the convergence study). So the law must sit
    slightly BELOW the numerics, not scatter around them."""
    w = [r / 50.0 ** 2 for r in M2_WALL_RATIO]
    c = an.check(M2_J0, w, 50.0)
    assert -0.02 < c["mean_residual"] < 0.0


def test_analytic_limits_in_r():
    """r -> inf gives 1/F^m (Hopfield); r -> 0 gives 1/F (one stage left)."""
    for F in (20.0, 50.0, 200.0):
        assert an.eps_of_r(1e9, F) == pytest.approx(F ** -2, rel=1e-6)
        assert an.eps_of_r(1e-9, F) == pytest.approx(1 / F, rel=1e-6)


def test_traffic_is_not_monotone_in_the_rejection_ratio():
    """L(0) = 2(m+1) = 6, but a small rejection ratio lowers the traffic by
    suppressing the wrong branch. Missing this puts the collapse point in the
    wrong place."""
    for F in (20.0, 50.0, 200.0):
        assert an.L_of_r(1e-12, F) == pytest.approx(6.0, rel=1e-6)
        assert an.L_min(F) < 6.0
        assert an.r_star(F) > 0.0


def test_asymptotic_form_of_the_minimum_traffic():
    """L_min = 5 + 4/sqrt(F) and r* = 1/(2 sqrt(F)), to leading order."""
    for F, tol in ((200.0, 0.02), (1e4, 2e-3)):
        assert an.L_min(F) == pytest.approx(an.L_min_asymptotic(F), rel=tol)
        assert an.r_star(F) == pytest.approx(1 / (2 * np.sqrt(F)), rel=0.15)


def test_Jc_matches_the_independent_free_fit():
    """A free fit of 1/beta against 1/J gave 0.182 for F = 50, A = 1."""
    assert an.Jc(50.0, 1.0) == pytest.approx(0.182, rel=0.02)
    assert an.Jc(50.0, 2.0) == pytest.approx(2 * an.Jc(50.0, 1.0))


# ------------------------------------------------------------- literatura ---
def test_morrison_epistasis_is_supermultiplicative():
    """This agrees with the sign constraint of the shared clock."""
    assert lit.observed_epistasis()["E"] > 1.0


def test_tmb_deviation_dwarfs_predicted_effect():
    """The comparison between genotypes is dominated by censoring, not kinetics:
    we predict 1-5% and the data show 80%, with the opposite sign."""
    pred_hi = lit.predicted_epistasis_from_rt()["E_minus_1_range"][1]
    obs = max(abs(x["E"] - 1) for x in lit.tmb_epistasis())
    assert obs > 10 * pred_hi


# --------------------------------------------------------------------- bb ---
def test_bb_status_is_three_valued():
    """PROVED infeasible and not-found are DIFFERENT states. Mixing them makes the
    error wall look higher and invents transitions that do not exist."""
    from hopfield.bb import BilinearDesign, FEASIBLE, PROVEN_INFEASIBLE, UNDETERMINED
    from hopfield.models import proofreading, rate_space_seeder, default_vbox
    F, m, J0 = 50.0, 2, 1e-2
    seen = set()
    for ratio in (20.0, 1.0, 0.2):
        b, nv = proofreading(m, F, ratio * F ** -m, J0)
        P = BilinearDesign(nv, b, default_vbox(m))
        P.set_seeder(rate_space_seeder(m, F, eps_target=ratio * F ** -m, n_draw=120))
        seen.add(P.solve(max_nodes=12, seed=0)["status"])
    assert seen <= {FEASIBLE, PROVEN_INFEASIBLE, UNDETERMINED}
    assert FEASIBLE in seen                       # the loose requirement must be solvable


def test_collapse_reproduces_closed_form_at_m2():
    """J_c = A max (fwd - bwd)/traffic must equal A / min_r L(r) at m=2."""
    from hopfield.collapse import jc_multistart
    for F in (20.0, 50.0):
        r = jc_multistart(2, F, starts=16)
        assert abs(r["Jc"] / an.Jc(F) - 1) < 1e-4


def test_collapse_m3_is_above_m2():
    """The complete m=3 graph contains a path that skips a stage, so J_c rises:
    0.3175 = 1/(3 + 3/F) at F=20, with error exactly 1/F."""
    from hopfield.collapse import jc_multistart
    r = jc_multistart(3, 20.0, starts=16)
    assert abs(r["Jc"] - 1 / (3 + 3 / 20)) < 1e-4


def test_inverse_wall_matches_closed_form_m2():
    from hopfield.collapse import jmax_at_ratio
    for J0 in (1e-4, 1e-2):
        R = float(np.atleast_1d(an.wall(J0, 20.0))[0]) * 400
        assert abs(jmax_at_ratio(2, 20.0, R, starts=8)["J"] / J0 - 1) < 1e-6


def test_approach_law_m3():
    """J_max = (A/4) [delta / ((m-1)(1-1/F))]^(m-1), within 1% at delta = 1e-3."""
    from hopfield.collapse import jmax_at_ratio
    d, F = 1e-3, 20.0
    J = jmax_at_ratio(3, F, 1 + d, starts=24)["J"]
    assert abs(J / (0.25 * (d / (2 * (1 - 1 / F))) ** 2) - 1) < 0.01


def test_series_design_is_the_m2_closed_form():
    from hopfield.series import j_series_opt
    for J0 in (1e-3, 1e-2, 0.1):
        R = float(np.atleast_1d(an.wall(J0, 20.0))[0]) * 400
        assert abs(j_series_opt(2, 20.0, R - 1) / J0 - 1) < 1e-6


def test_series_design_matches_full_search_m3():
    """Below the shedding onset the full template is the series design."""
    from hopfield.collapse import jmax_at_ratio
    from hopfield.series import j_series_opt
    for d in (1e-2, 1.0):
        J = jmax_at_ratio(3, 20.0, 1 + d, starts=16)["J"]
        assert abs(J / j_series_opt(3, 20.0, d) - 1) < 1e-6


def test_series_law_all_m():
    from hopfield.series import j_series_opt, j_law
    for m in (2, 3, 4, 5):
        assert abs(j_series_opt(m, 50.0, 1e-4) / j_law(m, 50.0, 1e-4) - 1) < 1e-3


def test_product_inequality_and_quantitative_hopfield():
    """Lemma 1 and Theorem 1 of THEORY.md section 10 on random designs, and
    equality for the series design with equal ratios."""
    import importlib.util, os
    spec = importlib.util.spec_from_file_location(
        "converse", os.path.join(os.path.dirname(__file__), "..", "checks", "converse.py"))
    cv = importlib.util.module_from_spec(spec); spec.loader.exec_module(cv)
    rng = np.random.default_rng(7)
    for n in (2, 3, 4):
        for _ in range(200):
            h, a = cv.hit_and_elasticities(*cv.chain(rng.normal(0, 2, n * (n - 1) + 3 * n), n, 1.0))
            assert h <= np.prod(1 - a) * (1 + 1e-9)
    for m in (2, 3, 4):
        for F in (20.0, 1000.0):
            c = 1 - 1 / F
            for _ in range(100):
                o = cv.observables(cv.template(rng.normal(0, 2, (m + 1) * m), m), m, F)
                lhs = np.log(o["R"])
                rhs = -(m - 1) * np.log(1 - c * o["zeta"] ** (1 / (m - 1))) + c * o["b"]
                assert lhs >= rhs - 1e-9
                assert o["Jrel"] / o["traffic"] <= cv.G(o["R"], m, F) / 4 * (1 + 1e-9)
                assert lhs >= -(m - 1) * np.log(1 - c * o["h"] ** (1 / (m - 1))) - 1e-9
                R = o["R"]
                if R < F:
                    corr = 1 + np.log(R) / c * F * (R - 1) / (F - R)
                    assert o["th_last"] / o["s_last"] <= F * (R - 1) / (F - R) * (1 + 1e-9)
                    assert o["J"] / o["traffic"] <= cv.G(R, m, F) / 4 * corr * (1 + 1e-9)
    for m in (2, 3, 5):
        assert abs(cv.series_equality(m, 50.0, 30.0)) < 1e-12


def test_converse_near_the_limit():
    """Theorems 3-5 on perturbed near-limit designs (R < F), where Theorem 4 and
    Theorem 5 bite."""
    import importlib.util, os
    spec = importlib.util.spec_from_file_location(
        "converse", os.path.join(os.path.dirname(__file__), "..", "checks", "converse.py"))
    cv = importlib.util.module_from_spec(spec); spec.loader.exec_module(cv)
    rng = np.random.default_rng(3)
    hits = 0
    for m in (3, 4):
        F = 20.0; c = 1 - 1 / F
        idx = [(i, j) for i in range(m + 1) for j in range(m + 1) if i != j]
        for _ in range(300):
            base = np.array([(4.0 if (j == 0 and 0 < i < m) else
                              3.0 if (j == i + 1 or (i == m and j == 0)) else -6.0)
                             for i, j in idx])
            lr = base + rng.normal(0, 1.5, len(idx))
            o = cv.observables(cv.template(np.arctanh(np.clip(lr / cv.BOX, -0.999, 0.999)), m), m, F)
            R = o["R"]
            assert np.log(R) >= -(m - 1) * np.log(1 - c * o["h"] ** (1 / (m - 1))) - 1e-9
            if R < F:
                hits += 1
                corr = 1 + np.log(R) / c * F * (R - 1) / (F - R)
                assert o["th_last"] / o["s_last"] <= F * (R - 1) / (F - R) * (1 + 1e-9)
                assert o["J"] / o["traffic"] <= cv.G(R, m, F) / 4 * corr * (1 + 1e-9)
    assert hits > 100

    # Large F: perturbed series designs with kill rate between 2/F and 1/2 reach R < F.
    for m, F, need in ((3, 1000.0, 100), (4, 1000.0, 20)):
        c = 1 - 1 / F; hits = 0
        rng = np.random.default_rng(11)
        for _ in range(400):
            L = np.full((m + 1, m + 1), -22.0)
            for i in range(m): L[i, i + 1] = 0.0
            L[m, 0] = 0.0
            for i in range(1, m): L[i, 0] = rng.uniform(np.log(2 / F), np.log(0.5))
            L += rng.normal(0, 0.5, L.shape)
            K = np.exp(L); np.fill_diagonal(K, 0)
            o = cv.observables(K, m, F); R = o["R"]
            assert np.log(R) >= -(m - 1) * np.log(1 - c * o["h"] ** (1 / (m - 1))) - 1e-9
            if R < F:
                hits += 1
                corr = 1 + np.log(R) / c * F * (R - 1) / (F - R)
                assert o["th_last"] / o["s_last"] <= F * (R - 1) / (F - R) * (1 + 1e-9)
                assert o["J"] / o["traffic"] <= cv.G(R, m, F) / 4 * corr * (1 + 1e-9)
        assert hits >= need


def test_stalling_equals_discard_with_F_times_S():
    """The ERROR of a stalled machine is that of a discard-only machine with
    F_i = F S_i, on an arbitrary rate matrix, and it is monotone in F_i.  The
    current and the traffic are NOT preserved; test_stalling_moves_the_fluxes
    covers those.  T7: discard alone caps the gain far below the observed 1e4."""
    import importlib.util, os
    here = os.path.join(os.path.dirname(__file__), "..", "checks")
    spec = importlib.util.spec_from_file_location("stalling", os.path.join(here, "stalling.py"))
    st = importlib.util.module_from_spec(spec); spec.loader.exec_module(st)
    eq, eqh, mon = st.equivalence(300, 5)
    assert eq < 1e-10 and eqh < 1e-10 and mon <= 1e-12
    spec = importlib.util.spec_from_file_location("t7", os.path.join(here, "t7.py"))
    t7 = importlib.util.module_from_spec(spec); spec.loader.exec_module(t7)
    loss = 1 - (1 / (1 + 0.023 / 400)) ** 3
    assert t7.max_gain(1348, loss, 3) < 1.3
    assert t7.max_gain(126 * 1.6e4, loss, 3) > 1e4


def test_stalling_moves_the_fluxes():
    """Stalling is not free in the fluxes.  In one normalised chain the
    throughput and the activity both fall, the activity faster, so J/A rises;
    with m = 2, where only one checkpoint stalls, J/A is exactly unchanged.
    The old Theorem 6 said all three were untouched, which came of normalising
    the two branches separately."""
    import importlib.util, os
    here = os.path.join(os.path.dirname(__file__), "..", "checks")
    spec = importlib.util.spec_from_file_location("stalling", os.path.join(here, "stalling.py"))
    st = importlib.util.module_from_spec(spec); spec.loader.exec_module(st)

    st.check_closed_form()
    st.check_m2_is_exactly_flat()

    dJ, dA, dR, dec = st.check_stalling_is_not_flux_preserving()
    assert dJ < 0 and dA < 0 and dR > 0
    assert abs(dA) > abs(dJ)
    assert dec < -11

    lo, hi = st.check_ratio_never_falls()
    assert lo > 0 and 0.23 < hi < 0.25

    for m, slope in st.check_error_slope().items():
        assert abs(slope + (m - 1)) < 0.01


def test_efficiency_plane_law():
    """G = 1 + (F S - 1) l exactly per checkpoint (THEORY.md section 12), and the
    Ehrenberg form A = (1 + d a)/(1 + a) is the same law with d = F S."""
    import importlib.util, os
    spec = importlib.util.spec_from_file_location(
        "eff", os.path.join(os.path.dirname(__file__), "..", "checks", "efficiency_law.py"))
    eff = importlib.util.module_from_spec(spec); spec.loader.exec_module(eff)
    rng = np.random.default_rng(7)
    for _ in range(2000):
        kd_r, kd_w, kf_r, kf_w = np.exp(rng.uniform(-6, 6, 4))
        loss, G, F, S = eff.checkpoint(kd_r, kd_w, kf_r, kf_w)
        assert abs(G / (1 + (F * S - 1) * loss) - 1) < 1e-9
        a = kd_r / kf_r; d = F * S
        assert abs(G / ((1 + d * a) / (1 + a)) - 1) < 1e-9
    loss, G, F, S = eff.checkpoint(0.50, 47.0, 25.0, 1.2)      # Zaher & Green 2010
    assert abs(G - 39.38) < 0.01


def test_optimal_loss_closed_form_and_ribosome_variants():
    """THEORY.md section 13: closed-form optimal loss, and Zaher & Green variants."""
    import importlib.util, os
    def load(name):
        spec = importlib.util.spec_from_file_location(
            name, os.path.join(os.path.dirname(__file__), "..", "checks", name + ".py"))
        mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod
    from scipy.optimize import minimize_scalar
    ol = load("optimal_loss")
    for eta, G, Fm, c in [(1e-5, 100, 100, 20), (1e-3, 30, 50, 5), (1e-4, 500, 20, 100)]:
        r = minimize_scalar(lambda x: ol.cost(10 ** x, eta, G, Fm, c), bounds=(-12, -0.3), method="bounded")
        assert abs(np.log(10 ** r.x / ol.closed(eta, G, Fm, c))) < 0.1
    rv = load("ribosome_variants")
    l, G, F, S = rv.plane(0.43, 4.0, 31, 3.9)              # rpsD(ram)
    assert abs(G - 2.0) < 0.05 and abs(F - 9.3) < 0.05
    l, G, F, S = rv.plane(0.41, 46, 14, 0.49)              # rpsL(res)
    assert abs(G - 92.2) < 0.2


def test_rnap_pol3_gain_matches_authors():
    import importlib.util, os
    spec = importlib.util.spec_from_file_location(
        "rnap", os.path.join(os.path.dirname(__file__), "..", "checks", "rnap.py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    r = m.metrics(0.10, 0.83, 1e5 * 9.4e-4, 9.4e-4)
    assert 800 < r["gain"] < 950 and r["cap"] < 1.01 and r["stall_share"] > 0.8
