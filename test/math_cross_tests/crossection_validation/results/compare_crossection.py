#!/usr/bin/env python3
"""Compara crossection(x, ndir, l0) do Fortran com o do Julia.

Uso:  python3 compare_cs.py cs_fortran_all.dat cs_julia_all.dat [ndir_para_overlay]
Formato dos arquivos (4 colunas):  l0  ndir  x[GeV]  sigma[ub]
(se tiver 3 colunas  l0 x sigma, assume ndir = 3)
"""
import sys
from pathlib import Path
import numpy as np # type: ignore
import matplotlib # type: ignore
matplotlib.use("Agg")           # remova esta linha para abrir janela interativa
import matplotlib.pyplot as plt # type: ignore

fort_file = sys.argv[1] if len(sys.argv) > 1 else "ref_crossection_fortran.dat"
jul_file  = sys.argv[2] if len(sys.argv) > 2 else "crossection_julia_all.dat"
NDIR_OVERLAY = int(sys.argv[3]) if len(sys.argv) > 3 else 3   # modo do gráfico σ(x)

def load(path):
    d = np.loadtxt(path)
    if d.shape[1] == 3:                                   # l0 x sigma -> l0 ndir x sigma
        d = np.column_stack([d[:, 0], np.full(len(d), 3.0), d[:, 1], d[:, 2]])
    return d

F, J = load(fort_file), load(jul_file)
assert F.shape == J.shape, f"tamanhos diferentes: {F.shape} vs {J.shape}"
assert np.array_equal(F[:, :2], J[:, :2]), "l0/ndir não coincidem linha a linha"
assert np.allclose(F[:, 2], J[:, 2], rtol=1e-9, atol=0), "grades de x diferentes"


# Fortran devolve valor indefinido para ndir>=11 com x>10 GeV (bloco só roda p/ x<=10)
#keep = ~((F[:, 1] >= 11) & (F[:, 2] > 10.0))
#F, J = F[keep], J[keep]


def rel_err(f, j):
    """|j-f|/|f|; onde f == 0 usa |j| (assim 0 == 0 dá erro nulo)."""
    r = np.abs(j).astype(float)
    m = f != 0
    r[m] = np.abs(j[m] - f[m]) / np.abs(f[m])
    return r

EPS_SINGLE, EPS_DOUBLE = 1.19e-7, 2.22e-16
nome = {13: "Próton (l0=13)", 14: "Nêutron (l0=14)"}
ndirs = sorted(set(F[:, 1].astype(int)))
l0s = sorted(set(F[:, 0].astype(int)))

report_path = Path(__file__).resolve().with_name("relatorio_crossection.txt")
report_file = report_path.open("w", encoding="utf-8")

def report_print(*args, **kwargs):
    print(*args, **kwargs)
    print(*args, file=report_file, **kwargs)
    report_file.flush()

# ---------------- tabela-resumo ----------------
report_print(f"{'l0':>3} {'ndir':>4} {'max rel':>10} {'x@max[GeV]':>11} {'mediana(f>0)':>13} {'zero≠':>6}")
worst = []
for l0 in l0s:
    for nd in ndirs:
        s = (F[:, 0] == l0) & (F[:, 1] == nd)
        x, f, j = F[s, 2], F[s, 3], J[s, 3]
        r = rel_err(f, j)
        zero_mismatch = int(np.sum((f == 0) != (j == 0)))   # limiar em lugares diferentes
        pos = f > 0
        med = np.median(r[pos]) if pos.any() else np.nan
        i = int(np.argmax(r))
        report_print(f"{l0:>3} {nd:>4} {r.max():>10.2e} {x[i]:>11.4g} {med:>13.2e} {zero_mismatch:>6}")
        worst += [(r[k], l0, nd, x[k], f[k], j[k]) for k in range(len(r))]
worst.sort(key=lambda t: -t[0])
report_print("\n10 piores pontos (rel, l0, ndir, x, Fortran, Julia):")
for t in worst[:10]:
    report_print(f"  {t[0]:.3e}  l0={t[1]}  ndir={t[2]:>2}  x={t[3]:.6g}  F={t[4]:.10g}  J={t[5]:.10g}")
report_print(f"\nmax global = {worst[0][0]:.3e}")

# ---------------- Fig. 1: resíduo de todos os modos ----------------
cmap = plt.get_cmap("tab20")
fig, axs = plt.subplots(1, len(l0s), figsize=(7 * len(l0s), 5.2), sharey=True, squeeze=False)
allr = np.array([t[0] for t in worst]); pos = allr[allr > 0]
ylo = max(pos.min() / 3, 1e-18) if pos.size else 1e-18
yhi = max(pos.max() * 3, 1e-14) if pos.size else 1e-6
for ax, l0 in zip(axs[0], l0s):
    for k, nd in enumerate(ndirs):
        s = (F[:, 0] == l0) & (F[:, 1] == nd)
        r = rel_err(F[s, 3], J[s, 3])
        ax.loglog(F[s, 2], np.where(r > 0, r, np.nan), "-", lw=1, color=cmap(k % 20), label=f"ndir={nd}")
    ax.set(title=nome.get(l0, f"l0={l0}"), xlabel="x [GeV]", ylim=(ylo, yhi)); ax.grid(alpha=.3, which="both")
    for eps, lab in ((EPS_SINGLE, "ε float32"), (EPS_DOUBLE, "ε float64")):
        if ylo < eps < yhi:                      # só desenha se estiver dentro do eixo
            ax.axhline(eps, c="gray", ls=":", lw=1)
            ax.text(0.99, eps * 1.3, lab, ha="right", fontsize=8, color="gray", transform=ax.get_yaxis_transform())
axs[0, 0].set_ylabel("|J − F| / |F|")
axs[0, -1].legend(ncol=2, fontsize=7, loc="center left", bbox_to_anchor=(1.01, 0.5))
fig.suptitle("Erro relativo Julia vs Fortran, todos os modos ndir", y=1.0)
fig.savefig("residuos_todos_ndir.png", dpi=140, bbox_inches="tight")

# ---------------- Fig. 2: σ(x) e resíduo para um modo ----------------
fig, axs = plt.subplots(2, len(l0s), figsize=(6.5 * len(l0s), 7.2), sharex="col", squeeze=False,
                        gridspec_kw={"height_ratios": [3, 1.4], "hspace": 0.08})
cores = {13: "#1f77b4", 14: "#d62728"}
for k, l0 in enumerate(l0s):
    s = (F[:, 0] == l0) & (F[:, 1] == NDIR_OVERLAY)
    x, f, j = F[s, 2], F[s, 3], J[s, 3]
    r = rel_err(f, j); c = cores.get(l0, "C0")
    a = axs[0, k]
    a.loglog(x, np.where(j > 0, j, np.nan), "-", c=c, lw=2.4, alpha=.9, label="Julia")
    a.loglog(x[::4], np.where(f[::4] > 0, f[::4], np.nan), "o", mfc="none", mec="k", ms=4.5, mew=.9,
             label="Fortran (a cada 4 pts)")
    a.set(title=nome.get(l0, f"l0={l0}"), ylabel=f"σ (ndir={NDIR_OVERLAY}) [μb]"); a.legend(); a.grid(alpha=.3, which="both")
    b = axs[1, k]
    b.loglog(x, np.where(r > 0, r, np.nan), ".-", c=c, ms=3, lw=.8)
    b.set(xlabel="x [GeV]", ylabel="|J − F| / |F|", ylim=(ylo, yhi)); b.grid(alpha=.3, which="both")
    for eps in (EPS_SINGLE, EPS_DOUBLE):
        if ylo < eps < yhi: b.axhline(eps, c="gray", ls=":", lw=1)
fig.suptitle(f"crossection(x, {NDIR_OVERLAY}, l0): Fortran vs Julia", y=.95)
fig.savefig(f"crossection_ndir{NDIR_OVERLAY}.png", dpi=140, bbox_inches="tight")
report_print("\nFiguras: residuos_todos_ndir.png, crossection_ndir%d.png" % NDIR_OVERLAY)
report_print(f"Relatório salvo em: {report_path.name}")
report_file.close()