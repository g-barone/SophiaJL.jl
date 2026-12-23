from pathlib import Path

import numpy as np #type: ignore
from scipy import stats #type: ignore


DATA_DIR = Path(__file__).resolve().parent
REPORT_PATH = DATA_DIR / "comparison_transition.txt"
QUANTILES = (0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)
DATASETS = (
    ("sample_s — s_max=9", "fortran_s_case1.txt", "julia_s_case1.txt"),
    ("sample_s — s_max=9.9999", "fortran_s_case2.txt", "julia_s_case2.txt"),
    ("sample_s — s_max=10", "fortran_s_case3.txt", "julia_s_case3.txt"),
    ("sample_s — s_max=10.0001", "fortran_s_case4.txt", "julia_s_case4.txt"),
    ("sample_s — s_max=11", "fortran_s_case5.txt", "julia_s_case5.txt"),
    ("sample_s — s_max=20", "fortran_s_case6.txt", "julia_s_case6.txt"),
    ("sample_s — s_max=100", "fortran_s_case7.txt", "julia_s_case7.txt"),
    ("sample_s — s_max=400", "fortran_s_case8.txt", "julia_s_case8.txt"),
)


def load_samples(path):
    values = np.loadtxt(path, dtype=np.float64, ndmin=1)
    if values.size == 0:
        raise ValueError(f"Arquivo sem amostras: {path}")
    if values.ndim != 1:
        raise ValueError(f"Esperava uma amostra por linha: {path}")
    if not np.isfinite(values).all():
        raise ValueError(f"Arquivo contém NaN ou infinito: {path}")
    if np.any(values < 0.0):
        raise ValueError(f"Arquivo contém valores negativos: {path}")
    return values


def merge_sparse_bins(fortran_counts, julia_counts, min_expected=5):
    n_fortran = int(fortran_counts.sum())
    n_julia = int(julia_counts.sum())
    total = n_fortran + n_julia
    groups = []
    current_fortran = 0
    current_julia = 0

    for fortran_count, julia_count in zip(fortran_counts, julia_counts):
        current_fortran += int(fortran_count)
        current_julia += int(julia_count)
        pooled = current_fortran + current_julia
        expected_fortran = pooled * n_fortran / total
        expected_julia = pooled * n_julia / total
        if min(expected_fortran, expected_julia) >= min_expected:
            groups.append((current_fortran, current_julia))
            current_fortran = 0
            current_julia = 0

    if current_fortran + current_julia:
        if groups:
            previous_fortran, previous_julia = groups[-1]
            groups[-1] = (
                previous_fortran + current_fortran,
                previous_julia + current_julia,
            )
        else:
            groups.append((current_fortran, current_julia))

    return np.asarray(groups, dtype=np.int64).T


def compare(report, name, fortran_path, julia_path, n_bins=60):
    fortran = load_samples(fortran_path)
    julia = load_samples(julia_path)
    fortran_zeros = int(np.count_nonzero(fortran == 0.0))
    julia_zeros = int(np.count_nonzero(julia == 0.0))

    print(f"\n==================== {name} ====================", file=report)
    print(
        f"N_Fortran={fortran.size}, N_Julia={julia.size}; "
        f"zeros: Fortran={fortran_zeros} ({fortran_zeros / fortran.size:.3%}), "
        f"Julia={julia_zeros} ({julia_zeros / julia.size:.3%})",
        file=report,
    )

    print("\n--- Momentos (incluem zeros) ---", file=report)
    print(f"mean:    F={fortran.mean():.8e}  J={julia.mean():.8e}", file=report)
    print(f"std:     F={fortran.std():.8e}  J={julia.std():.8e}", file=report)
    print(f"median:  F={np.median(fortran):.8e}  J={np.median(julia):.8e}", file=report)
    print(
        f"min/max: F=[{fortran.min():.4e}, {fortran.max():.4e}]  "
        f"J=[{julia.min():.4e}, {julia.max():.4e}]",
        file=report,
    )

    print("\n--- Quantis (q, F, J, diferenca relativa/absoluta) ---", file=report)
    for quantile in QUANTILES:
        q_fortran = np.quantile(fortran, quantile)
        q_julia = np.quantile(julia, quantile)
        difference = abs(q_julia - q_fortran)
        if q_fortran != 0.0:
            difference /= abs(q_fortran)
            difference_label = "rel"
        else:
            difference_label = "abs"
        print(
            f"q={quantile:.2f}: F={q_fortran:.8e}  J={q_julia:.8e}  "
            f"{difference_label}_diff={difference:.4e}",
            file=report,
        )

    ks = stats.ks_2samp(fortran, julia, alternative="two-sided", method="auto")
    verdict = (
        "nao rejeita H0 a 1% (isso nao prova equivalencia)"
        if ks.pvalue > 0.01
        else "rejeita H0 a 1%"
    )
    print("\n--- Kolmogorov-Smirnov (inclui zeros) ---", file=report)
    print(f"D={ks.statistic:.6e}  p={ks.pvalue:.4e}", file=report)
    print(f"veredito: {verdict}", file=report)

    fortran_positive = fortran[fortran > 0.0]
    julia_positive = julia[julia > 0.0]
    if fortran_positive.size == 0 or julia_positive.size == 0:
        print("\nHistograma omitido: falta amostra positiva em um dos arquivos.", file=report)
        return

    lower = min(fortran_positive.min(), julia_positive.min())
    upper = max(fortran_positive.max(), julia_positive.max())
    if lower == upper:
        print("\nHistograma omitido: todas as amostras positivas sao iguais.", file=report)
        return

    bins = np.geomspace(lower, upper, n_bins + 1)
    fortran_counts, _ = np.histogram(fortran_positive, bins=bins)
    julia_counts, _ = np.histogram(julia_positive, bins=bins)

    table = merge_sparse_bins(fortran_counts, julia_counts)
    print("\n--- Histograma logarítmico (amostras positivas) ---", file=report)
    if table.shape[1] >= 2:
        chi2, pvalue, dof, _ = stats.chi2_contingency(table, correction=False)
        print(f"chi2={chi2:.2f}  dof={dof}  p={pvalue:.4e}", file=report)
    else:
        print("Qui-quadrado omitido: dados insuficientes em bins distintos.", file=report)

    print("\n--- Razao J/F por bin (bins com pelo menos 100 amostras) ---", file=report)
    for index, (fortran_count, julia_count) in enumerate(zip(fortran_counts, julia_counts)):
        if fortran_count + julia_count < 100:
            continue
        ratio = julia_count / fortran_count if fortran_count else float("inf")
        print(
            f"[{bins[index]:.3e}, {bins[index + 1]:.3e}]: "
            f"F={fortran_count:8d}  J={julia_count:8d}  J/F={ratio:.4f}",
            file=report,
        )


def main():
    with REPORT_PATH.open("w", encoding="utf-8") as report:
        for name, fortran_filename, julia_filename in DATASETS:
            compare(
                report,
                name,
                DATA_DIR / fortran_filename,
                DATA_DIR / julia_filename,
            )

    print(f"Relatorio salvo em: {REPORT_PATH}")


if __name__ == "__main__":
    main()
