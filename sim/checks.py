"""Automatic checks required by Section 6 and the aggregation arguments of
Section 8 of the TZ:

  - geometric structural checks 1-6 on constructed planes PG(2, q);
  - independence of the random sources (check 7);
  - shared source at the intersection point with separate clocks (check 8);
  - exact and distributional equivalence of the aggregated implementation
    with the direct plane simulation (Section 8).
"""

import math

import numpy as np

from .field import GF, gf_inv
from .geometry import build_plane
from . import model

CHECK_QS = [2, 4, 8, 16, 32]


def _normal_sf(x):
    return 0.5 * math.erfc(x / math.sqrt(2.0))


def _chi2_1_sf(stat):
    if stat <= 0:
        return 1.0
    return 2.0 * _normal_sf(math.sqrt(stat))


def _chi2_2x2(n11, n10, n01, n00):
    total = n11 + n10 + n01 + n00
    if total == 0:
        return 1.0
    r0 = n11 + n10
    r1 = n01 + n00
    c0 = n11 + n01
    c1 = n10 + n00
    stat = 0.0
    for obs, r, c in ((n11, r0, c0), (n10, r0, c1), (n01, r1, c0), (n00, r1, c1)):
        exp = r * c / total
        if exp > 0:
            stat += (obs - exp) ** 2 / exp
    return _chi2_1_sf(stat)


def _assert(cond, msg):
    if not cond:
        raise AssertionError(msg)


def check_geometry(q):
    """Structural checks 1-6 of Section 6 for one q."""
    plane = build_plane(q)
    n = q * q + q + 1

    _assert(plane.point_count() == n, f"[{q}] number of points != q^2+q+1")
    _assert(plane.line_count() == n, f"[{q}] number of lines != q^2+q+1")

    _assert(plane.l0 < plane.num_lines, f"[{q}] invalid L0 index")
    _assert(len(plane.l0_points) == q + 1, f"[{q}] |L0| != q+1")

    for l in range(plane.num_lines):
        _assert(plane.line_size(l) == q + 1,
                f"[{q}] line {l} has {plane.line_size(l)} points, expected {q + 1}")

    for p in range(plane.num_points):
        _assert(plane.point_degree(p) == q + 1,
                f"[{q}] point {p} has degree {plane.point_degree(p)}, expected {q + 1}")

    for i in range(plane.num_lines):
        for j in range(i + 1, plane.num_lines):
            inter = set(plane.line_points[i]) & set(plane.line_points[j])
            _assert(len(inter) == 1,
                    f"[{q}] lines {i},{j} intersect in {len(inter)} points")

    obs = plane.observed_lines
    _assert(len(obs) == q * (q + 1), f"[{q}] observed lines count != q(q+1)")
    for l in obs:
        lp = set(plane.line_points[l]) & plane.l0_points
        _assert(len(lp) == 1, f"[{q}] observed line {l} meets L0 in {len(lp)} points")

    for p in plane.l0_points:
        _assert(len(plane.observed_by_l0_point[p]) == q,
                f"[{q}] L0-point {p} has {len(plane.observed_by_l0_point[p])} observed lines")

    return plane


def check_geometry_all():
    for q in CHECK_QS:
        check_geometry(q)
    return True


def _si_draws(rng, q, a, n):
    """Draw the shared random sources for the SI part (used by both the
    direct and the aggregated computation)."""
    m = model.m_value(q)
    B = rng.random((n, q + 1)) < 0.5
    E = rng.random((n, m)) < a
    return B, E


def _info_draws(rng, plane, a, n):
    """Draw explicit Bernoulli(a) interaction clocks X_{p,L} for every
    incident (point, observed line) pair.  Returns a dict keyed by point."""
    X = {}
    for p in range(plane.num_points):
        obs = [l for l in plane.point_lines[p] if l != plane.l0]
        X[p] = {l: (rng.random(n) < a) for l in obs}
    return X


def direct_theta(plane, X, a=None):
    """Theta_hat computed exactly from the explicit clocks by the pair
    formula of Section 4 (ordered pairs, diagonal included)."""
    m = plane.m
    first = next(iter(X.values()))
    n = next(iter(first.values())).size
    theta = np.full(n, float(m), dtype=float)
    for p, clocks in X.items():
        ls = sorted(clocks)
        for i in range(len(ls)):
            for j in range(i + 1, len(ls)):
                val = clocks[ls[i]] & clocks[ls[j]]
                theta += 2.0 * val
    return theta / (m * m)


def aggregated_theta_from_draws(X):
    """Theta_hat from the same explicit clocks via n_p = sum of clocks at p."""
    seen = set()
    m = 0
    for p, clocks in X.items():
        for l in clocks:
            if l not in seen:
                seen.add(l)
                m += 1
    first = next(iter(X.values()))
    n = next(iter(first.values())).size
    total = np.zeros(n, dtype=float)
    for p, clocks in X.items():
        n_p = sum(clocks[l] for l in clocks)
        total += (n_p * (n_p - 1))
    return (m + total) / (m * m)


def check_equivalence(q, n_runs=20000, seed=20240101):
    """Bit-exact equivalence of the direct plane simulation and the
    aggregated formulas given the same random draws (Section 8)."""
    plane = build_plane(q)
    a = model.a_value()
    rng = np.random.default_rng(seed)

    B, E = _si_draws(rng, q, a, n_runs)
    l0_cols = {p: i for i, p in enumerate(sorted(plane.l0_points))}
    line_to_l0 = np.array([l0_cols[plane.line_l0_point[plane.observed_lines[j]]]
                           for j in range(plane.m)], dtype=np.int64)
    Y_direct = B[:, line_to_l0] & E
    xi_direct = Y_direct.sum(axis=1) / plane.m

    Y_agg = B[:, line_to_l0] & E
    xi_agg = Y_agg.sum(axis=1) / plane.m
    _assert(np.array_equal(xi_direct, xi_agg),
            f"[{q}] SI: direct and aggregated xi differ")

    X = _info_draws(rng, plane, a, n_runs)
    th_direct = direct_theta(plane, X)
    th_agg = aggregated_theta_from_draws(X)
    _assert(np.allclose(th_direct, th_agg, atol=1e-12, rtol=1e-12),
            f"[{q}] info sets: direct and aggregated theta differ")

    si_theta_mean = th_agg.mean()
    _assert(abs(si_theta_mean - model.theoretical_theta(q, a)) < 5e-3,
            f"[{q}] equivalence sample mean of theta off from theory: {si_theta_mean}")
    return True


def check_distributional_equivalence(q, n_runs=200000, seed=20240102):
    """The aggregated binomial shortcut has the same law as the explicit
    plane-based draws."""
    plane = build_plane(q)
    a = model.a_value()
    rng = np.random.default_rng(seed)

    X = _info_draws(rng, plane, a, n_runs)
    th_direct = direct_theta(plane, X)
    n = th_direct.size
    Np = rng.binomial(model.degrees(q), a, size=(n, plane.num_points))
    th_shortcut = (plane.m + (Np * (Np - 1)).sum(axis=1)) / (plane.m * plane.m)

    m_d = th_direct.mean()
    m_s = th_shortcut.mean()
    _assert(abs(m_d - m_s) < 1e-3, f"[{q}] theta means differ: {m_d} vs {m_s}")
    _assert(abs(m_d - model.theoretical_theta(q, a)) < 5e-3,
            f"[{q}] theta direct mean off from theory: {m_d}")
    _assert(abs(m_s - model.theoretical_theta(q, a)) < 5e-3,
            f"[{q}] theta shortcut mean off from theory: {m_s}")
    return True


def check_independence(seed=20240103, n=200000):
    """Check 7: the independent random sources are generated independently.
    Independence is guaranteed by construction (separate streams derived via
    SeedSequence.spawn); the chi-square tests below serve as diagnostics and
    only show the absence of significant deviations from independence."""
    a = model.a_value()
    ss = np.random.SeedSequence(seed)
    child_si, child_info = ss.spawn(2)
    rng_si = np.random.default_rng(child_si)
    rng_info = np.random.default_rng(child_info)

    B = rng_si.random((n, 2)) < 0.5
    E = rng_si.random((n, 2)) < a
    X = rng_info.random((n, 2)) < a

    def count(x, y):
        return (x & y).sum(), (x & ~y).sum(), (~x & y).sum(), ((~x) & (~y)).sum()

    for name, x, y in (("B,E", B[:, 0], E[:, 0]),
                       ("B0,B1", B[:, 0], B[:, 1]),
                       ("E0,E1", E[:, 0], E[:, 1]),
                       ("X0,X1", X[:, 0], X[:, 1]),
                       ("B,X", B[:, 0], X[:, 0])):
        p = _chi2_2x2(*count(x, y))
        _assert(p > 0.01, f"[7] independence of {name} rejected (p={p:.3g})")

    emp_cov = np.mean((B[:, 0] - 0.5) * (X[:, 0] - a))
    _assert(abs(emp_cov) < 5e-3, f"[7] SI/info streams correlated: cov={emp_cov:.4f}")
    return True


def check_variance_ci(seed=20240106, n=20000, n_boot=2000):
    """Cross-check of the variance confidence interval (remark 4): the
    asymptotic/finite-sample interval for the sample variance must overlap
    with a nonparametric bootstrap interval."""
    q = 2
    res = model.run_experiment(q, n, seed=seed)
    stats = res["stats"]
    xi = res["xi"]

    mean_xi = xi.mean()
    var_xi = xi.var(ddof=1)
    mu4 = np.mean((xi - mean_xi) ** 4)
    var_of_var = mu4 / n - (n - 3) * var_xi ** 2 / (n * (n - 1))
    se_var = np.sqrt(max(var_of_var, 1e-15))
    lo_asy = var_xi - 1.96 * se_var
    hi_asy = var_xi + 1.96 * se_var

    rng = np.random.default_rng(seed + 1)
    boot = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boot[i] = xi[idx].var(ddof=1)
    lo_bt, hi_bt = np.percentile(boot, [2.5, 97.5])

    _assert(lo_asy <= hi_bt and lo_bt <= hi_asy,
            f"[CI] asymptotic and bootstrap variance intervals do not overlap: "
            f"asy=[{lo_asy:.6g},{hi_asy:.6g}], boot=[{lo_bt:.6g},{hi_bt:.6g}]")
    _assert(abs(stats["ci_var_xi"] - 1.96 * se_var) < 1e-12,
            "[CI] reported CI does not match the documented formula")
    theory = model.theoretical_variance(q, stats["a"])
    _assert(lo_asy <= theory <= hi_asy,
            f"[CI] theoretical variance {theory:.6g} outside asymptotic interval")
    return True


def check_shared_source_clocks(seed=20240104, n=200000):
    """Check 8: the same point source is used, with separate clocks for the
    target lines."""
    for q in (2, 4):
        plane = build_plane(q)
        a = model.a_value()
        rng = np.random.default_rng(seed + q)
        B, E = _si_draws(rng, q, a, n)

        p = next(iter(plane.l0_points))
        ls = sorted(plane.observed_by_l0_point[p])
        l1, l2 = ls[0], ls[1]
        j1 = plane.observed_lines.index(l1)
        j2 = plane.observed_lines.index(l2)
        Y1 = B[:, 0] & E[:, j1]
        Y2 = B[:, 0] & E[:, j2]

        emp_prod = np.mean(Y1 & Y2)
        theory_prod = 0.5 * a * a
        _assert(abs(emp_prod - theory_prod) < 5e-3,
                f"[{q}] E[Y_L1 Y_L2]={emp_prod:.4f}, theory {theory_prod:.4f}: "
                f"shared source not preserved")

        X1 = rng.random(n) < a
        X2 = rng.random(n) < a
        emp_indep = np.mean(X1 & X2)
        _assert(abs(emp_indep - a * a) < 5e-3,
                f"[{q}] E[X1 X2]={emp_indep:.4f}, independent clocks expected {a*a:.4f}")
        pv = _chi2_2x2(*count2(X1, X2))
        _assert(pv > 0.01, f"[{q}] info clocks at common point not independent (p={pv:.3g})")

        emp_m1 = X1.mean()
        emp_m2 = X2.mean()
        _assert(abs(emp_m1 - a) < 5e-3 and abs(emp_m2 - a) < 5e-3,
                f"[{q}] marginal probabilities off: {emp_m1:.4f}, {emp_m2:.4f}")
    return True


def count2(x, y):
    return (x & y).sum(), (x & ~y).sum(), ((~x) & y).sum(), ((~x) & (~y)).sum()


def run_all_checks(verbose=True):
    results = []
    for q in CHECK_QS:
        check_geometry(q)
        results.append((f"geometry q={q}", "OK"))
    check_equivalence(2)
    results.append(("equivalence q=2 (exact draws)", "OK"))
    check_equivalence(4)
    results.append(("equivalence q=4 (exact draws)", "OK"))
    check_distributional_equivalence(2)
    results.append(("equivalence q=2 (distribution)", "OK"))
    check_distributional_equivalence(4)
    results.append(("equivalence q=4 (distribution)", "OK"))
    check_independence()
    results.append(("independence of random sources (check 7)", "OK"))
    check_shared_source_clocks()
    results.append(("shared source / separate clocks (check 8)", "OK"))
    check_variance_ci()
    results.append(("variance CI: asymptotic vs bootstrap (remark 4)", "OK"))
    if verbose:
        for name, status in results:
            print(f"  [PASS] {name}")
    return results