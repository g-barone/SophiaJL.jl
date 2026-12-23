from pathlib import Path
import sys
import numpy as np #type: ignore
from scipy import stats #type: ignore
import matplotlib #type: ignore
matplotlib.use("Agg")
import matplotlib.pyplot as plt #type: ignore


DATA_IN  = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(
    "/home/barone/SophiaJL/test/sampling_tests/transition_test")
DATA_OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(
    "/home/barone/SophiaJL/test/sampling_tests/CDF_test")

S0 = 10.0
SMAX_LABELS = ["9", "9.9999", "10", "10.0001", "11", "20", "100", "400"]
ALPHA = 0.01
ALPHA_BONF = ALPHA / 8


def load_cdf(path):
    data = np.loadtxt(path, comments="#")
    return data[:, 0], data[:, 1], data[:, 2]  # s, F_alg, F_phys


def empirical_cdf(samples, s_grid):
    s_sorted = np.sort(samples)
    idx = np.searchsorted(s_sorted, s_grid, side="right")
    return idx / len(samples)


def analyze_case(k, report):
    fpath = DATA_IN  / f"fortran_s_case{k}.txt"
    jpath = DATA_IN  / f"julia_s_case{k}.txt"
    tpath = DATA_OUT / f"julia_theo_cdf_case{k}.txt"
    if not (fpath.exists() and jpath.exists() and tpath.exists()):
        print(f"case {k}: arquivos ausentes em {DATA_IN} ou {DATA_OUT}, pulando",
              file=report)
        return

    f = np.loadtxt(fpath)
    j = np.loadtxt(jpath)
    s_grid, F_alg, F_phys = load_cdf(tpath)

    F_emp_f = empirical_cdf(f, s_grid)
    F_emp_j = empirical_cdf(j, s_grid)

    ks_fj = stats.ks_2samp(f, j)

    D_f_alg    = np.max(np.abs(F_emp_f - F_alg))
    D_j_alg    = np.max(np.abs(F_emp_j - F_alg))
    D_f_phys   = np.max(np.abs(F_emp_f - F_phys))
    D_alg_phys = np.max(np.abs(F_alg   - F_phys))

    n_f = len(f)
    D_crit = 1.36 / np.sqrt(n_f)

    print(f"\n=== case {k} (smax = {SMAX_LABELS[k-1]}) ===", file=report)
    print(f"N = {n_f} (F), {len(j)} (J);  grid = {len(s_grid)} pontos", file=report)
    print(f"KS F vs J:            D = {ks_fj.statistic:.4e}  p = {ks_fj.pvalue:.4f}",
          file=report)
    print(f"max|F_emp_F - F_alg|  D = {D_f_alg:.4e}  (crit ~{D_crit:.4e})", file=report)
    print(f"max|F_emp_J - F_alg|  D = {D_j_alg:.4e}  (crit ~{D_crit:.4e})", file=report)
    print(f"max|F_emp_F - F_phys| D = {D_f_phys:.4e}", file=report)
    print(f"max|F_alg  - F_phys|  D = {D_alg_phys:.4e}", file=report)

    verdicts = []
    if ks_fj.pvalue < ALPHA_BONF:
        verdicts.append("F vs J REJEITA")
    if D_f_alg > 1.5 * D_crit:
        verdicts.append("F vs alg > 1.5x crit")
    if D_j_alg > 1.5 * D_crit:
        verdicts.append("J vs alg > 1.5x crit")
    if D_f_phys > 3 * D_crit and D_alg_phys > 3 * D_crit:
        verdicts.append("alg vs fisica diverge (esperado em reg. 2)")
    print("  veredito: " + (", ".join(verdicts) if verdicts else "OK"), file=report)

    # --- plots ---
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8))

    ax1.plot(s_grid, F_emp_f, "b-",  label="Fortran (empírica)", alpha=0.7, lw=1)
    ax1.plot(s_grid, F_emp_j, "r--", label="Julia (empírica)",   alpha=0.7, lw=1)
    ax1.plot(s_grid, F_alg,   "k:",  label="Teórica (algoritmo)", lw=2)
    ax1.plot(s_grid, F_phys,  "g-.", label="Teórica (física)",    lw=1.5)
    ax1.axvline(S0, color="gray", ls=":", alpha=0.5)
    ax1.set_xscale("log")
    ax1.set_xlabel(r"$s\ [\mathrm{GeV}^2]$")
    ax1.set_ylabel("CDF")
    ax1.set_title(f"Case {k}: smax = {SMAX_LABELS[k-1]}")
    ax1.legend(loc="lower right")
    ax1.grid(True, alpha=0.3)

    ax2.plot(s_grid, F_emp_f - F_alg, "b-",  label="F empírica − alg", alpha=0.7, lw=1)
    ax2.plot(s_grid, F_emp_j - F_alg, "r--", label="J empírica − alg", alpha=0.7, lw=1)
    ax2.plot(s_grid, F_alg   - F_phys, "g-.", label="alg − física", lw=1)
    ax2.axhline(0, color="k", lw=0.5)
    ax2.axhline( D_crit, color="k", ls="--", alpha=0.4)
    ax2.axhline(-D_crit, color="k", ls="--", alpha=0.4)
    ax2.axvline(S0, color="gray", ls=":", alpha=0.5)
    ax2.set_xscale("log")
    ax2.set_xlabel(r"$s\ [\mathrm{GeV}^2]$")
    ax2.set_ylabel("Resíduo")
    ax2.legend(loc="best")
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(DATA_OUT / f"cdf_case{k}.png", dpi=150)
    plt.close()


def main():
    report = DATA_OUT / "comparison_cdf.txt"
    with report.open("w") as r:
        print("Validação 3-way: Fortran vs Julia vs CDF teórica", file=r)
        print(f"DATA_IN  = {DATA_IN}",  file=r)
        print(f"DATA_OUT = {DATA_OUT}", file=r)
        print(f"alpha = {ALPHA}; Bonferroni = {ALPHA_BONF:.4f}", file=r)
        print("=" * 70, file=r)
        for k in range(1, 9):
            analyze_case(k, r)
    print(f"Relatório salvo em: {report}")


if __name__ == "__main__":
    main()