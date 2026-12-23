from pathlib import Path

import numpy as np #type: ignore
from scipy import stats #type: ignore

DATA_DIR = Path(__file__).resolve().parent
REPORT   = DATA_DIR / "comparison_mix.txt"
S0       = 10.0
CASES    = 5
SMAX_LABELS = ["11", "20", "50", "100", "400"]
KS_FAMILY_ALPHA = 0.01
KS_TESTS = CASES * 2
KS_ALPHA = KS_FAMILY_ALPHA / KS_TESTS


def load_summary(path):
    rows = []
    with open(path) as f:
        for line_no, ln in enumerate(f, start=1):
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            p = s.split()
            if len(p) != 10:
                raise ValueError(f"{path.name}:{line_no}: esperadas 10 colunas, encontradas {len(p)}")
            rows.append(dict(
                k=int(p[0]), eps=float(p[1]), smax=float(p[2]),
                I1=float(p[3]), I2=float(p[4]), prej=float(p[5]),
                N=int(p[6]), n_rej=int(p[7]), freq=float(p[8]),
                z=float(p[9]),
            ))
    return rows


def compare_summaries(report):
    print("=" * 70, file=report)
    print("TESTE 2 — pesos e frequencias (sumarios)", file=report)
    print("=" * 70, file=report)

    try:
        F = load_summary(DATA_DIR / "fortran_mix_summary.txt")
        J = load_summary(DATA_DIR / "julia_mix_summary.txt")
    except FileNotFoundError as exc:
        print(f"ERRO: sumario ausente: {exc.filename}", file=report)
        return False
    except ValueError as exc:
        print(f"ERRO: sumario invalido: {exc}", file=report)
        return False

    if len(F) != CASES or len(J) != CASES:
        print(f"ERRO: esperados {CASES} casos em cada sumario; "
              f"Fortran={len(F)}, Julia={len(J)}.", file=report)
        return False
    expected_cases = list(range(1, CASES + 1))
    if [r["k"] for r in F] != expected_cases or [r["k"] for r in J] != expected_cases:
        print("ERRO: casos dos sumarios ausentes, duplicados ou fora de ordem.", file=report)
        return False

    print(f"\n{'K':>2} {'smax':>7} | {'P_rej F':>10} {'P_rej J':>10} {'rel':>9} | "
          f"{'I1 F':>11} {'I1 J':>11} {'rel':>9} | "
          f"{'I2 F':>11} {'I2 J':>11} {'rel':>9}",
          file=report)
    print("-" * 130, file=report)

    ok = True
    for rf, rj in zip(F, J):
        if rf["k"] != rj["k"]:
            print(f"ERRO: casos desalinhados: Fortran K={rf['k']}, Julia K={rj['k']}.",
                  file=report)
            ok = False
            continue

        def rel(a, b):
            return abs(a - b) / max(abs(a), 1e-30)

        if rf["N"] <= 0 or rj["N"] <= 0:
            print(f"ERRO K={rf['k']}: N deve ser positivo.", file=report)
            ok = False
            continue

        print(f"{rf['k']:>2} {rf['smax']:>7.1f} | "
              f"{rf['prej']:>10.6f} {rj['prej']:>10.6f} {rel(rf['prej'],rj['prej']):>9.2e} | "
              f"{rf['I1']:>11.3e} {rj['I1']:>11.3e} {rel(rf['I1'],rj['I1']):>9.2e} | "
              f"{rf['I2']:>11.3e} {rj['I2']:>11.3e} {rel(rf['I2'],rj['I2']):>9.2e}",
              file=report)
        if rel(rf["prej"], rj["prej"]) > 1e-3:
            print(f"  AVISO K={rf['k']}: P_rej F vs J diverge (rel > 1e-3)", file=report)
            ok = False
        if rel(rf["I1"], rj["I1"]) > 1e-3 or rel(rf["I2"], rj["I2"]) > 1e-3:
            print(f"  AVISO K={rf['k']}: I1/I2 F vs J divergem", file=report)
            ok = False

    print("\n--- Frequencia observada vs P_rej teorico (z-score) ---", file=report)
    print(f"{'K':>2} {'smax':>7} | {'freq F':>9} {'z F':>7} | "
          f"{'freq J':>9} {'z J':>7} | {'veredito':>10}",
          file=report)
    print("-" * 78, file=report)
    for rf, rj in zip(F, J):
        tag = "OK"
        if abs(rf["z"]) > 3.0 or abs(rj["z"]) > 3.0:
            tag = "FALHA"; ok = False
        elif abs(rf["z"]) > 2.0 or abs(rj["z"]) > 2.0:
            tag = "MARGINAL"
        print(f"{rf['k']:>2} {rf['smax']:>7.1f} | "
              f"{rf['freq']:>9.5f} {rf['z']:>+7.2f} | "
              f"{rj['freq']:>9.5f} {rj['z']:>+7.2f} | {tag:>10}",
              file=report)

    print("\n--- Validacao automatica dos sumarios ---", file=report)
    if ok:
        print("  OK: pesos, integrais e frequencias consistentes.", file=report)
    else:
        print("  FALHAS detectadas acima.", file=report)
    return ok


def compare_regions(report):
    print("\n" + "=" * 70, file=report)
    print("TESTE 2 — distribuicoes condicionais por regiao (KS)", file=report)
    print("=" * 70, file=report)
    print(f"Regiao A: s < {S0};  Regiao B: s >= {S0}", file=report)
    print(f"\n{'K':>2} {'smax':>7} | "
          f"{'nA F':>6} {'nA J':>6} {'KS p (A)':>10} | "
          f"{'nB F':>7} {'nB J':>7} {'KS p (B)':>10}",
          file=report)
    print("-" * 78, file=report)
    print(f"KS: alfa familiar={KS_FAMILY_ALPHA:.3g}; "
          f"alfa por teste (Bonferroni)={KS_ALPHA:.3g}.", file=report)

    MIN_N = 30  # KS com menos de 30 amostras tem pouco poder
    ok = True
    for k in range(1, CASES + 1):
        try:
            f = np.loadtxt(DATA_DIR / f"fortran_mix_case{k}.txt", ndmin=1)
            j = np.loadtxt(DATA_DIR / f"julia_mix_case{k}.txt", ndmin=1)
        except FileNotFoundError as exc:
            print(f"K={k}: arquivo ausente: {exc.filename}", file=report)
            ok = False
            continue
        except ValueError as exc:
            print(f"K={k}: arquivo de amostras invalido: {exc}", file=report)
            ok = False
            continue

        if f.ndim != 1 or j.ndim != 1 or f.size == 0 or j.size == 0:
            print(f"K={k}: amostras vazias ou em formato inesperado.", file=report)
            ok = False
            continue
        if not np.all(np.isfinite(f)) or not np.all(np.isfinite(j)):
            print(f"K={k}: amostras contêm valores nao finitos.", file=report)
            ok = False
            continue

        fA, fB = f[f < S0],  f[f >= S0]
        jA, jB = j[j < S0],  j[j >= S0]

        def ks_row(a, b):
            if len(a) < MIN_N or len(b) < MIN_N:
                return None
            r = stats.ks_2samp(a, b)
            return r.pvalue

        ksA = ks_row(fA, jA)
        ksB = ks_row(fB, jB)
        for region, pvalue in (("A", ksA), ("B", ksB)):
            if pvalue is None:
                print(f"  K={k}, regiao {region}: inconclusivo (menos de {MIN_N} "
                      "amostras em pelo menos uma implementacao).", file=report)
                ok = False
            elif pvalue < KS_ALPHA:
                ok = False

        smax = SMAX_LABELS[k - 1]
        ksA_text = "n<30" if ksA is None else f"{ksA:.4g}"
        ksB_text = "n<30" if ksB is None else f"{ksB:.4g}"
        print(f"{k:>2} {smax:>7} | "
              f"{len(fA):>6} {len(jA):>6} "
              f"{ksA_text:>10} | "
              f"{len(fB):>7} {len(jB):>7} "
              f"{ksB_text:>10}",
              file=report)

    print("\n--- Veredito condicional ---", file=report)
    if ok:
        print("  OK: condicionais F vs J compativeis em todas as regioes.", file=report)
    else:
        print("  FALHA: p abaixo do alfa ajustado ou comparacao inconclusiva.", file=report)
    return ok


def main():
    with REPORT.open("w") as report:
        ok1 = compare_summaries(report)
        ok2 = compare_regions(report)
        print("\n" + "=" * 70, file=report)
        print("VEREDITO GLOBAL DO TESTE 2", file=report)
        print("=" * 70, file=report)
        print(f"  pesos + frequencias:   {'OK' if ok1 else 'FALHA'}", file=report)
        print(f"  condicionais por regiao: {'OK' if ok2 else 'FALHA'}", file=report)
    print(f"Relatorio salvo em: {REPORT}")


if __name__ == "__main__":
    main()