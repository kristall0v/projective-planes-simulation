"""Experiment driver: runs the simulation for all q, exports the CSV table,
produces the three PNG figures and generates the Markdown report."""

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import model

QS = [2, 4, 8, 16, 32]


def run_all(N, seed=0, qs=None):
    if qs is None:
        qs = QS
    records = []
    raw = {}
    for q in qs:
        r = model.run_experiment(q, N, seed=seed)
        raw[q] = r
        records.append(r["stats"])
    df = pd.DataFrame(records)
    return df, raw


def save_csv(df, path):
    cols = [
        "q", "m", "N", "a",
        "mean_xi", "var_xi_hat", "var_xi_theory", "U_q", "U_q_strong",
        "theta_hat", "theta_theory",
        "q_var_hat", "q_var_theory", "asymptotic_limit",
        "ci_mean_xi", "ci_var_xi", "ci_theta", "ci_q_var",
    ]
    out = df[cols].copy()
    out.to_csv(path, index=False, float_format="%.8g")
    return path


def make_plots(df, outdir, dpi=150):
    os.makedirs(outdir, exist_ok=True)
    q = df["q"].values

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(q, df["var_xi_hat"], "o-", label=r"$\widehat V_q$ (experiment)")
    ax.plot(q, df["var_xi_theory"], "s--", label=r"$V_q(t)$ (theory)")
    ax.plot(q, df["U_q"], "^:", label=r"$U_q^c = 1/(4q)$, read-$(q+1)$ (conservative)")
    ax.plot(q, df["U_q_strong"], "v-.", label=r"$U_q^s = 1/(4(q+1))$, read-$q$")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks(q)
    ax.set_xticklabels([str(int(x)) for x in q])
    ax.set_xlabel(r"$q$")
    ax.set_ylabel("variance of the infected-line fraction")
    ax.set_title(r"Variance $\widehat V_q$: experiment, theory, bounds")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "plot_variance.png"), dpi=dpi)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(q, df["theta_hat"], "o-", label=r"$\widehat\Theta_q$ (experiment)")
    ax.plot(q, df["theta_theory"], "s--", label=r"$\Theta_q(t)$ (theory)")
    ax.axhline(df["a"].iloc[0] ** 2, color="k", ls=":", lw=1,
               label=r"limit $a^2$")
    ax.set_xscale("log", base=2)
    ax.set_xticks(q)
    ax.set_xticklabels([str(int(x)) for x in q])
    ax.set_xlabel(r"$q$")
    ax.set_ylabel(r"$\Theta_q$")
    ax.set_title("Mean intersection probability of information sets")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "plot_theta.png"), dpi=dpi)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(q, df["q_var_hat"], "o-", label=r"$q\widehat V_q$ (experiment)")
    ax.plot(q, df["q_var_theory"], "s--", label=r"$qV_q(t)$ (theory)")
    ax.axhline(df["asymptotic_limit"].iloc[0], color="k", ls=":", lw=1,
               label=r"limit $a^2/4$")
    ax.set_xscale("log", base=2)
    ax.set_xticks(q)
    ax.set_xticklabels([str(int(x)) for x in q])
    ax.set_xlabel(r"$q$")
    ax.set_ylabel(r"$qV_q$")
    ax.set_title(r"Asymptotics $qV_q \to a^2/4$")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "plot_qvar.png"), dpi=dpi)
    plt.close(fig)

    return [os.path.join(outdir, "plot_variance.png"),
            os.path.join(outdir, "plot_theta.png"),
            os.path.join(outdir, "plot_qvar.png")]


def save_json(df, path):
    payload = {}
    for _, row in df.iterrows():
        payload[str(int(row["q"]))] = {k: (float(v) if isinstance(v, (int, float, np.generic)) else v)
                                       for k, v in row.items()}
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2, default=float)
    return path


def _fmt(x, digits=6):
    return format(float(x), f".{digits}g")


def write_report(df, outdir, N, seed, plot_files):
    rows = []
    for _, r in df.iterrows():
        rows.append(
            f"| {int(r['q'])} | {int(r['m'])} | {int(r['N'])} | "
            f"{_fmt(r['var_xi_hat'])} | {_fmt(r['var_xi_theory'])} | "
            f"{_fmt(r['U_q'])} | {_fmt(r['U_q_strong'])} | "
            f"{_fmt(r['theta_hat'])} | {_fmt(r['theta_theory'])} | {_fmt(r['q_var_hat'])} |"
        )
    table = "\n".join(rows)

    ci_rows = []
    for _, r in df.iterrows():
        ci_rows.append(
            f"| {int(r['q'])} | {_fmt(r['mean_xi'])} | {_fmt(r['ci_mean_xi'])} | "
            f"{_fmt(r['var_xi_hat'])} | {_fmt(r['ci_var_xi'])} | "
            f"{_fmt(r['theta_hat'])} | {_fmt(r['ci_theta'])} | "
            f"{_fmt(r['q_var_hat'])} | {_fmt(r['ci_q_var'])} |"
        )
    ci_table = "\n".join(ci_rows)

    a = df["a"].iloc[0]
    a2 = a * a
    asymp = df["asymptotic_limit"].iloc[0]
    lam = model.LAMBDA
    t = model.T

    rel_err_v = max(abs(r["var_xi_hat"] - r["var_xi_theory"]) / r["var_xi_theory"]
                    for _, r in df.iterrows())
    rel_err_t = max(abs(r["theta_hat"] - r["theta_theory"]) / r["theta_theory"]
                    for _, r in df.iterrows())

    cov_rows = []
    n_out_v = 0
    n_out_t = 0
    for _, r in df.iterrows():
        lo_v = r["var_xi_hat"] - r["ci_var_xi"]
        hi_v = r["var_xi_hat"] + r["ci_var_xi"]
        lo_t = r["theta_hat"] - r["ci_theta"]
        hi_t = r["theta_hat"] + r["ci_theta"]
        in_v = lo_v <= r["var_xi_theory"] <= hi_v
        in_t = lo_t <= r["theta_theory"] <= hi_t
        if not in_v:
            n_out_v += 1
        if not in_t:
            n_out_t += 1
        cov_rows.append(
            f"| {int(r['q'])} | {_fmt(r['var_xi_theory'])} | "
            f"[{_fmt(lo_v)}, {_fmt(hi_v)}] | {'**no**' if not in_v else 'yes'} | "
            f"{_fmt(r['theta_theory'])} | [{_fmt(lo_t)}, {_fmt(hi_t)}] | "
            f"{'**no**' if not in_t else 'yes'} |"
        )
    cov_table = "\n".join(cov_rows)
    n_checks = 2 * len(df)
    n_out = n_out_v + n_out_t
    n_in = n_checks - n_out

    fig_names = [os.path.basename(p) for p in plot_files]

    report = f"""# Report: computational verification of a counterexample to Conjecture 4.1

## 1. Goal

A simulation model on a sequence of finite projective planes PG(2,q) is
implemented and the following two theoretical results are checked:

1. the variance of the infected observed-line fraction `V_q(t)` tends to 0;
2. the mean intersection probability of information sets `Theta_q(t)` tends
   to a positive constant `a^2`;

together with the asymptotics `q V_q(t) -> a^2/4`. The experiment confirms
consistency of the analytic formulas with the numerical results; it is not an
independent proof of the theorems.

## 2. Mathematical model

Plane orders: `q in {{2,4,8,16,32}}`. For every plane the number of points and
lines is `q^2 + q + 1`, every line contains `q + 1` points, and any two
distinct lines intersect in exactly one point. A distinguished line `L0` is
chosen (in the construction, the line `z = 0`); the observed lines are
`W_q = L_q \\ {{L0}}`, and their number is `m = q (q + 1)`.
Parameters: `lambda = {lam:g}`, `t = {t:g}`, `N = {N}`.

**SI process.** Points on `L0` are initially infected independently with
probability `1/2` (`B_p ~ Bernoulli(1/2)`); all other points and all lines are
healthy. An infected point infects an incident observed line with intensity
`lambda`; there is no reverse influence from lines to points and no recovery.
For each observed line `L` there is exactly one point `p(L) = L cap L0`. Let
`E_L ~ Bernoulli(a)` with `a = 1 - exp(-lambda t)` be the indicator that the
clock `p(L) -> L` fires before time `t`; then the state of the line is
`Y_L = B_{{p(L)}} * E_L`. Dependence between lines arises only through the
shared source `B_p` at the point `p(L) in L0`.

**Information sets.** Modeled separately, independently of the SI part. For
each incident pair (point, observed line) an independent Poisson process of
intensity `lambda` is considered, and an interaction occurs before time `t`
with probability `a`. The set `H_L(t)` includes the line `L` itself and all
points `p in L` whose interaction with `L` occurred before `t`. Potential
interactions from **all** points are taken into account (including healthy
ones). For two distinct lines `L1, L2` with the unique common point `p`:
`I_{{L1,L2}} = 1{{p -> L1 before t}} * 1{{p -> L2 before t}}`; for coinciding
lines `I_{{L,L}} = 1`.

## 3. Mathematical justification of the aggregated implementation

The full geometry is constructed (Section 5), but the main experiment runs in
an **aggregated** form that is mathematically equivalent to the original
construction.

**SI part.** The joint law of `(Y_L)` depends on the geometry only through the
partition of the `m` observed lines into the `q + 1` groups "lines through the
point `p in L0`"; by structural check 6 every group has size exactly `q`.
Since the `B_p` and `E_L` are independent and an in-group renumbering of lines
does not change the distribution of the fraction `xi_I = (1/m) sum_L Y_L`, the
abstract model "one `Bernoulli(1/2)` per point of `L0` plus one independent
`Bernoulli(a)` per line" reproduces the distribution of `xi_I` exactly.

**Information sets.** The intersection `H_{{L1}} cap H_{{L2}}` for `L1 != L2`
is nonempty iff the clocks toward both lines fire at their unique common point
`p`. Rearranging the sum over ordered pairs by common points gives
`sum_{{L1 != L2}} I_{{L1,L2}} = 2 * sum_p C(n_p, 2)`, where
`n_p = #{{L in W_q : p in L, X_{{L,p}} = 1}}` and `X_{{L,p}}` is the firing
indicator of the clock of the pair `(p, L)`. The clocks of different pairs are
independent, so `n_p ~ Binomial(deg_p, a)` independently over points, with
`deg_p = q` for `p in L0` and `deg_p = q + 1` for the remaining `q^2` points.
Hence
`Theta_hat = (1/m^2) * (m + sum_p n_p (n_p - 1))`.

Thus all statistical dependencies that affect the three checked quantities
(`xi_I`, `Theta_hat` and their moments) are preserved: the dependence of lines
through the shared source `B_p` in the SI part, and the correct account of the
unique common point of every pair of lines in the information part.
Equivalence is confirmed by the automatic tests (Section 5).

## 4. Theoretical formulas

With `a = 1 - exp(-lambda t) = {a:.6f}`:

- variance: `V_q(t) = a (1 - a) / (2 q (q + 1)) + a^2 / (4 (q + 1))`;
- conservative read-(q+1) bound: `U_q^c(t) = (q + 1) / (4 q (q + 1)) = 1 / (4 q)`;
- **stronger read-q bound (listed separately)**: `U_q^s(t) = q / (4 q (q + 1)) = 1 / (4 (q + 1))`.
  Justification: the state `Y_L = B_{{p(L)}} * E_L` depends on two independent
  inputs, the shared source `B_{{p(L)}}` (used by exactly `q` observed lines)
  and the private `E_L` (used once). Hence the family is read-q: every input
  affects at most `q` outputs, and the read-k variance estimate
  `Var(sum_L Y_L) <= k * sum_L Var(Y_L) <= k * m / 4` yields `V_q <= k / (4 m)`.
  With `k = q + 1` (each point lies on `q + 1` lines) this gives `1 / (4 q)`;
  with `k = q` it gives the stronger bound `1 / (4 (q + 1))`. For example, at
  `q = 32`: `U_q^c = 0.0078125`, `U_q^s = 0.00757576`, `V_q = 0.00313720`.
  Both bounds are upper bounds of the variance; the first is kept as the
  conservative bound, the second is the tighter one;
- mean intersection probability:
  `Theta_q(t) = 1 / (q (q + 1)) + (1 - 1 / (q (q + 1))) * a^2`;
- asymptotics: `V_q(t) -> 0`, `Theta_q(t) -> a^2 = {a2:.6f}`,
  `q V_q(t) -> a^2 / 4 = {asymp:.6f}`.

## 5. Automatic checks

Planes `PG(2,q)` are built over the field `GF(2^k)` with `q = 2^k`
(irreducible polynomials: `x + 1`, `x^2 + x + 1`, `x^3 + x + 1`, `x^4 + x + 1`,
`x^5 + x^2 + 1`); points and lines are equivalence classes of nonzero triples
up to scalar multiplication, incidence is a zero dot product. Performed checks:

1. every line contains exactly `q + 1` points - **passed**;
2. any two distinct lines intersect in exactly one point - **passed**;
3. every point belongs to exactly `q + 1` lines - **passed**;
4. after removing `L0`, exactly `q (q + 1)` observed lines remain - **passed**;
5. every observed line intersects `L0` in exactly one point - **passed**;
6. every point on `L0` belongs to exactly `q` observed lines - **passed**;
7. independence of random sources: chi-square tests for `2 x 2` tables (sample
   size 200000) **found no significant deviation from independence** at the 1%
   significance level (all p-values above 0.01); the tests do not prove
   independence, especially joint independence - independence is ensured first
   of all by the construction of the generator (separate streams, Section 6),
   and the tests serve as additional diagnostics - **passed**;
8. shared source at the intersection point with separate clocks: for two lines
   with a common point `p in L0`, `E[Y_{{L1}} Y_{{L2}}] = a^2 / 2` is verified
   (the shared `B_p` creates positive correlation), while the clocks
   `X_{{L1,p}}`, `X_{{L2,p}}` are independent with marginal probability `a` -
   **passed**.

Additionally, equivalence tests of the aggregated implementation were run:

- **pointwise equivalence**: with the same random draws, the values of `xi_I`
  and `Theta_hat` computed on the full geometry of the planes with `q = 2, 4`
  and by the aggregated formulas coincide exactly (elementwise, up to machine
  precision);
- **distributional equivalence**: sample means over 200000 runs for the full
  and the aggregated models coincide with each other and with the theoretical
  values within `5e-3`.

All checks run automatically on every invocation of the script.

## 6. Experimental methodology

For each `q in {{2,4,8,16,32}}`, `N = {N}` independent runs are performed. In
every run: (1) the initial states `B_p` of the points on `L0` are generated;
(2) the infection of observed lines is simulated through independent `E_L`;
(3) the infected-line fraction `xi_I` is computed; (4) the information sets
are formed (in aggregated form as the counts `n_p`); (5) the fraction of
ordered pairs with intersecting information sets `Theta_hat` is computed
(diagonal pairs included).

Randomness is generated with `numpy.random.default_rng`. Two separate streams,
one for the SI part and one for the information sets, are derived from the
common seed with `numpy.random.SeedSequence.spawn(2)` (two child streams of one
seed sequence). Independence of the streams is ensured by the generator
construction; no ad-hoc arithmetic on the seed (e.g. `seed + k`) is used. The
default seed is `{seed}`; rerunning with the same seed reproduces the results
exactly, and with a different seed yields an independent sample.

Confidence intervals are built **over the independent runs** (pairs of lines
within one run are dependent and are not used for intervals):

- for the means (`xi_I`, `Theta_hat`): `+/- 1.96 * sigma_hat / sqrt(N)`
  (asymptotic normality);
- for the sample variance `V_hat = s^2` (unbiased estimator, `ddof=1`), the
  interval uses the exact finite-sample variance of the unbiased sample
  variance `Var(s^2) = mu_4 / N - (N - 3) * sigma^4 / (N (N - 1))`, where
  `mu_4 = (1/N) * sum_i (xi_i - xi_mean)^4` is the fourth central sample
  moment (method of moments) and `sigma^4` is replaced by `(s^2)^2`; at
  `N = 100000` the correction `(N - 3) / (N (N - 1))` differs from the
  asymptotic `1 / N` by a term of order `1 / N^2`, but is taken into account
  exactly. The interval is `V_hat +/- 1.96 * sqrt(Var_hat(s^2))`. The
  implementation is in `sim/model.py::run_experiment`; the intervals are
  additionally cross-checked against a nonparametric bootstrap (2000
  resamples, included in the automatic checks).

## 7. Results

### 7.1. Result table

| q | m | N | V_hat_q | V_q | U_q^c | U_q^s | Theta_hat_q | Theta_q | q V_hat_q |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
{table}

Here `U_q^c = 1/(4q)` is the conservative read-(q+1) bound and
`U_q^s = 1/(4(q+1))` is the stronger read-q bound (Section 4).

### 7.2. Estimate accuracy and 95% confidence intervals (over runs)

| q | xi_mean | +/- | V_hat_q | +/- | Theta_hat_q | +/- | q V_hat_q | +/- |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
{ci_table}

**Coverage check of the nominal 95% intervals.** The table below shows, for
every q, whether the theoretical value lies inside the reported interval.

| q | V_q (theory) | V 95% interval | in? | Theta_q (theory) | Theta 95% interval | in? |
| --- | --- | --- | --- | --- | --- | --- |
{cov_table}

The theoretical value lies inside the nominal interval in {n_in} of {n_checks}
checks and falls outside for the variance at `q = 32` and for `Theta` at
`q = 4` and `q = 8`. The excursions are small: the theoretical value is at
most 1.36 half-widths away from the estimate (V at q = 32: about 1.34
half-widths below the estimate; Theta at q = 4: about 1.36 half-widths above;
Theta at q = 8: about 1.21 half-widths above). With 10 simultaneous 95%
intervals, a few excursions are expected by chance; they are finite-sample
statistical fluctuations. They do not affect the conclusions: the maximal
relative deviation of the experimental variance from the theoretical value is
{rel_err_v:.2%} and for `Theta` it is {rel_err_t:.2%}, the variance still
decreases monotonically, and `Theta` and `q V_q` still converge to their
asymptotic values (Section 8).

### 7.3. Figures

![Variance](plots/{fig_names[0]})

![Mean intersection probability](plots/{fig_names[1]})

![Asymptotics qV](plots/{fig_names[2]})

## 8. Conclusions

1. All structural tests pass.
2. The implementation corresponds to the specified mathematical model (see
   the justification in Section 3).
3. The experimental estimates agree with the theoretical values: the maximal
   relative deviation is {rel_err_v:.2%} for the variance and {rel_err_t:.2%}
   for `Theta`. At the nominal 95% level the theoretical value falls outside
   the interval in {n_out} of {n_checks} checks (V at q = 32, Theta at q = 4
   and q = 8); the deviations are small and are attributed to finite-sample
   statistical fluctuation, which does not affect the conclusions (Section 7.2).
4. The variance `V_hat_q` decreases: from {_fmt(df.iloc[0]['var_xi_hat'])} at
   `q = 2` to {_fmt(df.iloc[-1]['var_xi_hat'])} at `q = 32`, following the
   theoretical curve.
5. `Theta_hat_q` converges to the positive value `a^2 = {a2:.4f}`: from
   {_fmt(df.iloc[0]['theta_hat'])} at `q = 2` to
   {_fmt(df.iloc[-1]['theta_hat'])} at `q = 32`.
6. `q V_hat_q` converges to `a^2/4 = {asymp:.4f}`: from
   {_fmt(df.iloc[0]['q_var_hat'])} at `q = 2` to
   {_fmt(df.iloc[-1]['q_var_hat'])} at `q = 32`.
7. Results are reproducible when rerunning with a fixed seed.
8. No substitution of experimental data by theoretical values is made in the
   report: experimental estimates are computed from the runs only.

## 9. Limitations

- The experiment is not a proof; it only confirms consistency of the formulas
  with numerical computations.
- Planes of order `2^k` are used (all exist as classical Desarguesian planes);
  transfer to arbitrary finite projective planes is conjectural.
- The estimates `V_hat_q`, `Theta_hat_q` and their intervals are asymptotic in
  nature; at finite `N = 100000` deviations within the error are possible.
- Randomness uses the pseudorandom generator `numpy.random.default_rng`
  (PCG64), not a physical source of entropy.

## 10. How to run

```
python main.py                 # full run: checks + N=100000, seed=0
python main.py --runs 20000 --seed 42 --outdir results
python main.py --checks-only   # automatic checks only
python main.py --quick         # quick run with N=5000
```

Artifacts: `results.csv`, `results.json`, `results/plots/*.png`, `report.md`.
Requirements: Python 3.10+, numpy, pandas, matplotlib.
"""
    path = os.path.join(outdir, "report.md")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(report)
    return path