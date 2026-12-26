# Imitation model on finite projective planes

Simulation of an SI process and of information sets on finite projective
planes `PG(2,q)` for `q in {2, 4, 8, 16, 32}`, verifying the theoretical
formulas for the variance `V_q(t)`, the upper bounds
`U_q^c = 1/(4q)` (read-(q+1), conservative) and `U_q^s = 1/(4(q+1))`
(read-q, tighter), and the mean intersection probability of information sets
`Theta_q(t)`.

The experiment confirms that the analytic formulas agree with the numerical
results (variance tends to 0, `Theta_q` tends to `a^2 > 0`, `q V_q` tends to
`a^2/4`). It is not an independent proof of the theorems.

## Structure

```
main.py                 CLI: checks + experiment + artifacts
sim/
  field.py              arithmetic of the field GF(2^k)
  geometry.py           construction of the projective plane PG(2,q)
  model.py              aggregated model of the SI process and information sets
  checks.py             automatic checks
  experiment.py         experiment driver, CSV, figures, report
results/
  results.csv           results table
  results.json          results in JSON
  report.md             full report
  plots/                PNG figures
experiment.ipynb        reproducible notebook (equivalent to the script)
```

## Installation

Python 3.10+ with:

```
pip install numpy pandas matplotlib
```

Jupyter is not required for the script.

## Usage

```
python main.py                   # full run: checks + N=100000, seed=0
python main.py --quick           # quick run (N=5000)
python main.py --runs 20000 --seed 42 --outdir results
python main.py --checks-only     # automatic checks only
python main.py --skip-checks     # experiment only, no checks
```

Artifacts after a run: `results/results.csv`, `results/results.json`,
`results/report.md`, `results/plots/*.png`.

## Reproducibility

Randomness uses `numpy.random.default_rng`. Two separate streams, one for the
SI part and one for the information sets, are derived from the common
`--seed` with `numpy.random.SeedSequence.spawn(2)` (independence of the
streams is ensured by the generator construction). Rerunning with the same
`--seed` reproduces the results exactly; a different `--seed` gives an
independent sample.