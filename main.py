"""CLI entry point for the imitation-model experiment.

Usage examples:
    python main.py                 # full run: checks + N=100000, seed=0
    python main.py --quick         # fast run with N=5000
    python main.py --runs 20000 --seed 42 --outdir results
    python main.py --checks-only
"""

import argparse
import os
import sys
import time

from sim import checks, experiment, model


def main():
    parser = argparse.ArgumentParser(description="Imitation model on projective planes")
    parser.add_argument("--checks-only", action="store_true",
                        help="run only the automatic checks")
    parser.add_argument("--skip-checks", action="store_true",
                        help="skip the automatic checks")
    parser.add_argument("--runs", type=int, default=None,
                        help="number of runs N (default 100000)")
    parser.add_argument("--quick", action="store_true",
                        help="quick run with N=5000")
    parser.add_argument("--seed", type=int, default=0,
                        help="RNG seed (default 0)")
    parser.add_argument("--outdir", default="results",
                        help="output directory for results")
    args = parser.parse_args()

    N = args.runs if args.runs else (5000 if args.quick else 100000)
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    plots_dir = os.path.join(outdir, "plots")
    os.makedirs(plots_dir, exist_ok=True)

    t0 = time.time()

    if not args.skip_checks:
        print("[1/4] Running automatic checks ...")
        res = checks.run_all_checks()
        ok = all(status == "OK" for _, status in res)
        print(f"      All checks passed: {ok}")
        if not ok:
            sys.exit(1)
    else:
        print("[1/4] Checks skipped (--skip-checks)")

    print(f"[2/4] Experiment: q={experiment.QS}, N={N}, seed={args.seed}")
    df, _ = experiment.run_all(N, seed=args.seed)
    print("      Experiment finished")

    print("[3/4] Saving artifacts: CSV, JSON, figures")
    csv_path = os.path.join(outdir, "results.csv")
    json_path = os.path.join(outdir, "results.json")
    experiment.save_csv(df, csv_path)
    experiment.save_json(df, json_path)
    plot_paths = experiment.make_plots(df, plots_dir)

    print("[4/4] Generating the report")
    report_path = experiment.write_report(df, outdir, N=N, seed=args.seed,
                                          plot_files=plot_paths)
    print(f"      Report: {os.path.relpath(report_path)}")

    print()
    summary = df[["q", "m", "N", "var_xi_hat", "var_xi_theory", "U_q",
                  "theta_hat", "theta_theory", "q_var_hat"]]
    print(summary.to_string(index=False))
    print()
    print(f"Total time: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()