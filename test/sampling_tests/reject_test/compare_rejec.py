from pathlib import Path

import numpy as np  # type: ignore
from scipy import stats  # type: ignore


DATA_DIR = Path(__file__).resolve().parent
REPORT_PATH = DATA_DIR / "comparison_rejection.txt"
QUANTILES = (0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)
PMAX_SOPHIA = 1300.0  # hardcoded em sample_s (ambos os lados)
DATASETS = (
    ("sample_s — degenerado (s_max≈s_min)", "fortran_rej_case1.txt", "julia_rej_case1.txt"),
    ("sample_s — s_max≈1.2", "fortran_rej_case2.txt", "julia_rej_case2.txt"),
    ("sample_s — s_max≈2", "fortran_rej_case3.txt", "julia_rej_case3.txt"),
    ("sample_s — s_max≈5", "fortran_rej_case4.txt", "julia_rej_case4.txt"),
    ("sample_s — s_max≈9", "fortran_rej_case5.txt", "julia_rej_case5.txt"),
    ("sample_s — s_max≈10", "fortran_rej_case6.txt", "julia_rej_case6.txt"),
)


def load_summary(path):
    """Le fortran_rej_summary.txt ou julia_rej_summary.txt.

    Formato: 8 colunas separadas por espaco.
        K eps_fixed smax_actual fmax_grid N out_of_bounds above_pmax max_f_sampled
    Linhas comecando com '#' sao ignoradas.
    """
    rows = []
    with open(path) as f:
        for ln in f:
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            p = s.split()
            if len(p) < 8:
                continue
            try:
                rows.append({
                    "k": int(p[0]),
                    "eps": float(p[1]),
                    "smax": float(p[2]),
                    "fmax": float(p[3]),
                    "n": int(p[4]),
                    "oob": int(p[5]),
                    "apmax": int(p[6]),
                    "mfs": float(p[7]),
                })
            except ValueError:
                continue
    return rows


def compare_summaries(report, fortran_path, julia_path, pmax=PMAX_SOPHIA):
    """Checks de pmax e bounds (partes 1 e 2 do Teste 1)."""
    print("\n" + "=" * 62, file=report)
    print("TESTE 1 — pmax e limites (sumarios)", file=report)
    print("=" * 62, file=report)

    if not fortran_path.exists() and not julia_path.exists():
        print(f"Aviso: {fortran_path.name} e {julia_path.name} ausentes.", file=report)
        print("       Rode os drivers de Teste 1 (Fortran + Julia) para gerar.", file=report)
        return False, "sumarios ausentes"

    F = load_summary(fortran_path) if fortran_path.exists() else []
    J = load_summary(julia_path) if julia_path.exists() else []
    if not F:
        print(f"Aviso: {fortran_path} vazio ou ilegivel.", file=report)
    if not J:
        print(f"Aviso: {julia_path} vazio ou ilegivel.", file=report)
    if not F or not J:
        return False, "sumario incompleto"

    print(f"\n{'K':>2} {'eps':>11} {'smax':>9} | "
          f"{'fmax F':>10} {'fmax J':>10} {'rel':>9} | "
          f"{'oob F':>5} {'oob J':>5} | "
          f"{'apm F':>5} {'apm J':>5} | "
          f"{'mfs F':>10} {'mfs J':>10}",
          file=report)
    print("-" * 130, file=report)

    ok = True
    issues = []
    for rf, rj in zip(F, J):
        if rf["k"] != rj["k"]:
            print(f"  AVISO: K diverge: F={rf['k']} J={rj['k']}", file=report)
            ok = False
            continue
        rel = abs(rf["fmax"] - rj["fmax"]) / max(abs(rf["fmax"]), 1e-30)
        print(f"{rf['k']:>2} {rf['eps']:>11.3e} {rf['smax']:>9.4f} | "
              f"{rf['fmax']:>10.3e} {rj['fmax']:>10.3e} {rel:>9.3e} | "
              f"{rf['oob']:>5} {rj['oob']:>5} | "
              f"{rf['apmax']:>5} {rj['apmax']:>5} | "
              f"{rf['mfs']:>10.3e} {rj['mfs']:>10.3e}",
              file=report)

    print("\n--- Verificacoes automaticas ---", file=report)
    for rf, rj in zip(F, J):
        k = rf["k"]
        if rf["oob"] != 0 or rj["oob"] != 0:
            msg = f"K={k}: amostras fora de [smin, smax]  F={rf['oob']}  J={rj['oob']}"
            print(f"  FALHA {msg}", file=report)
            issues.append(msg)
            ok = False
        if rf["apmax"] != 0 or rj["apmax"] != 0:
            msg = f"K={k}: amostras com FUNCTS > {pmax:.0f}  F={rf['apmax']}  J={rj['apmax']}"
            print(f"  FALHA {msg}", file=report)
            issues.append(msg)
            ok = False
        if rf["fmax"] > pmax or rj["fmax"] > pmax:
            msg = f"K={k}: max FUNCTS na grid > {pmax:.0f}  F={rf['fmax']:.1f}  J={rj['fmax']:.1f}"
            print(f"  FALHA {msg}", file=report)
            issues.append(msg)
            ok = False
        if rf["fmax"] > 1.0 and rel > 1e-4:
            msg = f"K={k}: fmax_grid diverge F vs J (rel={rel:.2e})"
            print(f"  AVISO {msg}", file=report)
            issues.append(msg)

    if ok:
        print(f"  OK: pmax={pmax:.0f} e limites validados nos 6 casos.", file=report)
    else:
        print(f"  FALHAS: {len(issues)} problema(s) detectado(s).", file=report)
    return ok, ("OK" if ok else "; ".join(issues))


# ---------- resto do arquivo inalterado: load_samples, merge_sparse_bins, compare ----------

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
            pf, pj = groups[-1]
            groups[-1] = (pf + current_fortran, pj + current_julia)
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
    print(f"min/max: F=[{fortran.min():.4e}, {fortran.max():.4e}]  "
          f"J=[{julia.min():.4e}, {julia.max():.4e}]", file=report)

    print("\n--- Quantis (q, F, J, diferenca relativa/absoluta) ---", file=report)
    for quantile in QUANTILES:
        q_fortran = np.quantile(fortran, quantile)
        q_julia = np.quantile(julia, quantile)
        difference = abs(q_julia - q_fortran)
        if q_fortran != 0.0:
            difference /= abs(q_fortran)
            label = "rel"
        else:
            label = "abs"
        print(f"q={quantile:.2f}: F={q_fortran:.8e}  J={q_julia:.8e}  "
              f"{label}_diff={difference:.4e}", file=report)

    ks = stats.ks_2samp(fortran, julia, alternative="two-sided", method="auto")
    verdict = ("nao rejeita H0 a 1% (isso nao prova equivalencia)"
               if ks.pvalue > 0.01 else "rejeita H0 a 1%")
    print("\n--- Kolmogorov-Smirnov (inclui zeros) ---", file=report)
    print(f"D={ks.statistic:.6e}  p={ks.pvalue:.4e}", file=report)
    print(f"veredito: {verdict}", file=report)

    fp = fortran[fortran > 0.0]
    jp = julia[julia > 0.0]
    if fp.size == 0 or jp.size == 0:
        print("\nHistograma omitido: falta amostra positiva.", file=report)
        return
    lower, upper = min(fp.min(), jp.min()), max(fp.max(), jp.max())
    if lower == upper:
        print("\nHistograma omitido: todas amostras positivas iguais.", file=report)
        return

    bins = np.geomspace(lower, upper, n_bins + 1)
    fc, _ = np.histogram(fp, bins=bins)
    jc, _ = np.histogram(jp, bins=bins)

    table = merge_sparse_bins(fc, jc)
    print("\n--- Histograma logaritmico (amostras positivas) ---", file=report)
    if table.shape[1] >= 2:
        chi2, pvalue, dof, _ = stats.chi2_contingency(table, correction=False)
        print(f"chi2={chi2:.2f}  dof={dof}  p={pvalue:.4e}", file=report)
    else:
        print("Qui-quadrado omitido: dados insuficientes.", file=report)

    print("\n--- Razao J/F por bin (bins >= 100 amostras) ---", file=report)
    for index, (fcount, jcount) in enumerate(zip(fc, jc)):
        if fcount + jcount < 100:
            continue
        ratio = jcount / fcount if fcount else float("inf")
        print(f"[{bins[index]:.3e}, {bins[index + 1]:.3e}]: "
              f"F={fcount:8d}  J={jcount:8d}  J/F={ratio:.4f}", file=report)


def main():
    with REPORT_PATH.open("w", encoding="utf-8") as report:
        # 1) pmax + limites (partes 1 e 2 do Teste 1) — NOVO
        summary_ok, summary_msg = compare_summaries(
            report,
            DATA_DIR / "fortran_rej_summary.txt",
            DATA_DIR / "julia_rej_summary.txt",
        )

        # 2) distribuicoes caso a caso (partes 3 e 4 do Teste 1) — existente
        for name, fortran_filename, julia_filename in DATASETS:
            compare(report, name,
                    DATA_DIR / fortran_filename,
                    DATA_DIR / julia_filename)

        # 3) veredito global
        print("\n" + "=" * 62, file=report)
        print("VEREDITO GLOBAL DO TESTE 1", file=report)
        print("=" * 62, file=report)
        print(f"  pmax/limites (sumarios): {'OK' if summary_ok else 'FALHA'}"
              f"  ->  {summary_msg}", file=report)
        print(f"  distribuicoes F vs J (KS/chi2): ver secao acima", file=report)

    print(f"Relatorio salvo em: {REPORT_PATH}")


if __name__ == "__main__":
    main()