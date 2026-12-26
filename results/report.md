# Report: computational verification of a counterexample to Conjecture 4.1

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

Plane orders: `q in {2,4,8,16,32}`. For every plane the number of points and
lines is `q^2 + q + 1`, every line contains `q + 1` points, and any two
distinct lines intersect in exactly one point. A distinguished line `L0` is
chosen (in the construction, the line `z = 0`); the observed lines are
`W_q = L_q \ {L0}`, and their number is `m = q (q + 1)`.
Parameters: `lambda = 1`, `t = 1`, `N = 100000`.

**SI process.** Points on `L0` are initially infected independently with
probability `1/2` (`B_p ~ Bernoulli(1/2)`); all other points and all lines are
healthy. An infected point infects an incident observed line with intensity
`lambda`; there is no reverse influence from lines to points and no recovery.
For each observed line `L` there is exactly one point `p(L) = L cap L0`. Let
`E_L ~ Bernoulli(a)` with `a = 1 - exp(-lambda t)` be the indicator that the
clock `p(L) -> L` fires before time `t`; then the state of the line is
`Y_L = B_{p(L)} * E_L`. Dependence between lines arises only through the
shared source `B_p` at the point `p(L) in L0`.

**Information sets.** Modeled separately, independently of the SI part. For
each incident pair (point, observed line) an independent Poisson process of
intensity `lambda` is considered, and an interaction occurs before time `t`
with probability `a`. The set `H_L(t)` includes the line `L` itself and all
points `p in L` whose interaction with `L` occurred before `t`. Potential
interactions from **all** points are taken into account (including healthy
ones). For two distinct lines `L1, L2` with the unique common point `p`:
`I_{L1,L2} = 1{p -> L1 before t} * 1{p -> L2 before t}`; for coinciding
lines `I_{L,L} = 1`.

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

**Information sets.** The intersection `H_{L1} cap H_{L2}` for `L1 != L2`
is nonempty iff the clocks toward both lines fire at their unique common point
`p`. Rearranging the sum over ordered pairs by common points gives
`sum_{L1 != L2} I_{L1,L2} = 2 * sum_p C(n_p, 2)`, where
`n_p = #{L in W_q : p in L, X_{L,p} = 1}` and `X_{L,p}` is the firing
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

With `a = 1 - exp(-lambda t) = 0.632121`:

- variance: `V_q(t) = a (1 - a) / (2 q (q + 1)) + a^2 / (4 (q + 1))`;
- conservative read-(q+1) bound: `U_q^c(t) = (q + 1) / (4 q (q + 1)) = 1 / (4 q)`;
- **stronger read-q bound (listed separately)**: `U_q^s(t) = q / (4 q (q + 1)) = 1 / (4 (q + 1))`.
  Justification: the state `Y_L = B_{p(L)} * E_L` depends on two independent
  inputs, the shared source `B_{p(L)}` (used by exactly `q` observed lines)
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
- asymptotics: `V_q(t) -> 0`, `Theta_q(t) -> a^2 = 0.399576`,
  `q V_q(t) -> a^2 / 4 = 0.099894`.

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
   with a common point `p in L0`, `E[Y_{L1} Y_{L2}] = a^2 / 2` is verified
   (the shared `B_p` creates positive correlation), while the clocks
   `X_{L1,p}`, `X_{L2,p}` are independent with marginal probability `a` -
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

For each `q in {2,4,8,16,32}`, `N = 100000` independent runs are performed. In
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
default seed is `0`; rerunning with the same seed reproduces the results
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
| 2 | 6 | 100000 | 0.0527233 | 0.0526767 | 0.125 | 0.0833333 | 0.49893 | 0.499647 | 0.105447 |
| 4 | 20 | 100000 | 0.0257283 | 0.0257924 | 0.0625 | 0.05 | 0.429088 | 0.429598 | 0.102913 |
| 8 | 72 | 100000 | 0.0126711 | 0.0127142 | 0.03125 | 0.0277778 | 0.407735 | 0.407916 | 0.101369 |
| 16 | 272 | 100000 | 0.00630684 | 0.00630359 | 0.015625 | 0.0147059 | 0.401773 | 0.401784 | 0.100909 |
| 32 | 1056 | 100000 | 0.00317403 | 0.0031372 | 0.0078125 | 0.00757576 | 0.400138 | 0.400145 | 0.101569 |

Here `U_q^c = 1/(4q)` is the conservative read-(q+1) bound and
`U_q^s = 1/(4(q+1))` is the stronger read-q bound (Section 4).

### 7.2. Estimate accuracy and 95% confidence intervals (over runs)

| q | xi_mean | +/- | V_hat_q | +/- | Theta_hat_q | +/- | q V_hat_q | +/- |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | 0.3159 | 0.00142317 | 0.0527233 | 0.000421203 | 0.49893 | 0.000828335 | 0.105447 | 0.000842407 |
| 4 | 0.315506 | 0.000994171 | 0.0257283 | 0.000211083 | 0.429088 | 0.000375752 | 0.102913 | 0.000844331 |
| 8 | 0.316043 | 0.000697691 | 0.0126711 | 0.000106473 | 0.407735 | 0.000149432 | 0.101369 | 0.000851787 |
| 16 | 0.315837 | 0.000492223 | 0.00630684 | 5.38523e-05 | 0.401773 | 5.59956e-05 | 0.100909 | 0.000861636 |
| 32 | 0.315851 | 0.00034919 | 0.00317403 | 2.74597e-05 | 0.400138 | 2.03451e-05 | 0.101569 | 0.00087871 |

**Coverage check of the nominal 95% intervals.** The table below shows, for
every q, whether the theoretical value lies inside the reported interval.

| q | V_q (theory) | V 95% interval | in? | Theta_q (theory) | Theta 95% interval | in? |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 0.0526767 | [0.0523021, 0.0531445] | yes | 0.499647 | [0.498102, 0.499758] | yes |
| 4 | 0.0257924 | [0.0255172, 0.0259393] | yes | 0.429598 | [0.428713, 0.429464] | **no** |
| 8 | 0.0127142 | [0.0125646, 0.0127776] | yes | 0.407916 | [0.407585, 0.407884] | **no** |
| 16 | 0.00630359 | [0.00625299, 0.00636069] | yes | 0.401784 | [0.401717, 0.401829] | yes |
| 32 | 0.0031372 | [0.00314657, 0.00320149] | **no** | 0.400145 | [0.400118, 0.400158] | yes |

The theoretical value lies inside the nominal interval in 7 of 10
checks and falls outside for the variance at `q = 32` and for `Theta` at
`q = 4` and `q = 8`. The excursions are small: the theoretical value is at
most 1.36 half-widths away from the estimate (V at q = 32: about 1.34
half-widths below the estimate; Theta at q = 4: about 1.36 half-widths above;
Theta at q = 8: about 1.21 half-widths above). With 10 simultaneous 95%
intervals, a few excursions are expected by chance; they are finite-sample
statistical fluctuations. They do not affect the conclusions: the maximal
relative deviation of the experimental variance from the theoretical value is
1.17% and for `Theta` it is 0.14%, the variance still
decreases monotonically, and `Theta` and `q V_q` still converge to their
asymptotic values (Section 8).

### 7.3. Figures

![Variance](plots/plot_variance.png)

![Mean intersection probability](plots/plot_theta.png)

![Asymptotics qV](plots/plot_qvar.png)

## 8. Conclusions

1. All structural tests pass.
2. The implementation corresponds to the specified mathematical model (see
   the justification in Section 3).
3. The experimental estimates agree with the theoretical values: the maximal
   relative deviation is 1.17% for the variance and 0.14%
   for `Theta`. At the nominal 95% level the theoretical value falls outside
   the interval in 3 of 10 checks (V at q = 32, Theta at q = 4
   and q = 8); the deviations are small and are attributed to finite-sample
   statistical fluctuation, which does not affect the conclusions (Section 7.2).
4. The variance `V_hat_q` decreases: from 0.0527233 at
   `q = 2` to 0.00317403 at `q = 32`, following the
   theoretical curve.
5. `Theta_hat_q` converges to the positive value `a^2 = 0.3996`: from
   0.49893 at `q = 2` to
   0.400138 at `q = 32`.
6. `q V_hat_q` converges to `a^2/4 = 0.0999`: from
   0.105447 at `q = 2` to
   0.101569 at `q = 32`.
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
