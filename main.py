"""CLI entry point for the imitation-model experiment (TZ, Sections 1-10).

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
    parser = argparse.ArgumentParser(description="Имитационная модель на проективных плоскостях")
    parser.add_argument("--checks-only", action="store_true",
                        help="только автоматические проверки (п.6, п.8)")
    parser.add_argument("--skip-checks", action="store_true",
                        help="пропустить автоматические проверки")
    parser.add_argument("--runs", type=int, default=None,
                        help="число прогонов N (по умолчанию 100000)")
    parser.add_argument("--quick", action="store_true",
                        help="быстрый прогон: N=5000")
    parser.add_argument("--seed", type=int, default=0,
                        help="seed генератора (по умолчанию 0)")
    parser.add_argument("--outdir", default="results",
                        help="каталог для результатов")
    args = parser.parse_args()

    N = args.runs if args.runs else (5000 if args.quick else 100000)
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    plots_dir = os.path.join(outdir, "plots")
    os.makedirs(plots_dir, exist_ok=True)

    t0 = time.time()

    if not args.skip_checks:
        print("[1/4] Автоматические проверки (п.6, п.8) ...")
        res = checks.run_all_checks()
        ok = all(status == "OK" for _, status in res)
        print(f"      Все проверки пройдены: {ok}")
        if not ok:
            sys.exit(1)
    else:
        print("[1/4] Проверки пропущены (--skip-checks)")

    print(f"[2/4] Эксперимент: q={experiment.QS}, N={N}, seed={args.seed} (п.7)")
    df, _ = experiment.run_all(N, seed=args.seed)
    print("      Эксперимент завершён")

    print("[3/4] Сохранение артефактов: CSV, JSON, графики (п.9, п.10)")
    csv_path = os.path.join(outdir, "results.csv")
    json_path = os.path.join(outdir, "results.json")
    experiment.save_csv(df, csv_path)
    experiment.save_json(df, json_path)
    plot_paths = experiment.make_plots(df, plots_dir)

    print("[4/4] Генерация отчёта (п.9)")
    report_path = experiment.write_report(df, outdir, N=N, seed=args.seed,
                                          plot_files=plot_paths)
    print(f"      Отчёт: {os.path.relpath(report_path)}")

    print()
    summary = df[["q", "m", "N", "var_xi_hat", "var_xi_theory", "U_q",
                  "theta_hat", "theta_theory", "q_var_hat"]]
    print(summary.to_string(index=False))
    print()
    print(f"Всего затрачено {time.time() - t0:.1f} с")


if __name__ == "__main__":
    main()