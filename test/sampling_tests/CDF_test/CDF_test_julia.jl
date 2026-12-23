using SophiaJL, Random, Printf
using Base.Filesystem
using SophiaJL: functs

const DATA_DIR = length(ARGS) >= 1 ? ARGS[1] : "/home/barone/SophiaJL/test/sampling_tests/transition_test"
const DATA_OUT = length(ARGS) >= 2 ? ARGS[2] : "/home/barone/SophiaJL/test/sampling_tests/CDF_test"

const SMIN = 1.1646
const S0   = 10.0
const BETA = 2.04

l0  = 13
e0  = 1.0e8
tbb = 6000.0
cfg = SimulationConfig(l0, e0, BlackbodyField(tbb))
res = initial(cfg.l0)

xmp = SophiaJL.AM[cfg.l0]
pp  = sqrt(e0^2 - xmp^2)

smax_targets = [9.0, 9.9999, 10.0, 10.0001, 11.0, 20.0, 100.0, 400.0]

# ------------------------------------------------------------------
# CDF do ALGORITMO 
# ------------------------------------------------------------------
function cdf_algorithm(s, cfg, eps, res_prop)
    xmp  = SophiaJL.AM[cfg.l0]
    e0   = cfg.e0
    pp   = sqrt(e0^2 - xmp^2)
    smax = max(SMIN, xmp^2 + 2.0 * Float64(eps) * (e0 + pp))

    if (smax - SMIN) <= 1.0e-8
        return clamp((Float64(s) - SMIN) / 1.0e-6, 0.0, 1.0)
    end

    s <= SMIN && return 0.0
    s >= smax && return 1.0

    # Integral exata (composta) — necessária porque rejeição amostra functs exatamente
    function integ(a, b)
        n = 4
        h = (b - a) / n
        acc = 0.0
        for k in 0:n-1
            acc += gauss_legendre_16(x -> functs(x, cfg.l0, res_prop),
                                     a + k*h, a + (k+1)*h)
        end
        acc
    end

    # ---- Regime puro de rejeição (smax ≤ s0): distribuição = functs|[smin, smax] ----
    if smax <= S0
        return integ(SMIN, Float64(s)) / integ(SMIN, smax)
    end

    # ---- Regime misto ----
    # Pesos P1, P2: usar GL-16 SIMPLES (é o que sample_s faz para sortear a região)
    i1_alg = gauss_legendre_16(x -> functs(x, cfg.l0, res_prop), SMIN, S0)
    i2_alg = gauss_legendre_16(x -> functs(x, cfg.l0, res_prop), S0, smax)
    p1 = i1_alg / (i1_alg + i2_alg)
    p2 = 1.0 - p1

    if s <= S0
        # P1 * CDF condicional EXATA (composta) em [smin, s0]
        i1_exact = integ(SMIN, S0)
        return p1 * (integ(SMIN, Float64(s)) / i1_exact)
    else
        # P1 + P2 * CDF da lei de potência (β = 2.04) — não depende de quadratura
        return p1 + p2 * (Float64(s)^BETA - S0^BETA) / (smax^BETA - S0^BETA)
    end
end

# ------------------------------------------------------------------
# CDF FÍSICA (functs-proporcional), para comparação
# ------------------------------------------------------------------
function cdf_physics(s, cfg, eps, res_prop)
    xmp  = SophiaJL.AM[cfg.l0]
    e0   = cfg.e0
    pp   = sqrt(e0^2 - xmp^2)
    smax = max(SMIN, xmp^2 + 2.0 * Float64(eps) * (e0 + pp))

    if (smax - SMIN) <= 1.0e-8
        return clamp((Float64(s) - SMIN) / 1.0e-6, 0.0, 1.0)
    end

    s <= SMIN && return 0.0
    s >= smax && return 1.0

    # Integral alta precisão (composite: GL-16 em 4 subintervalos)
    function integ(a, b)
        n = 4
        h = (b - a) / n
        sum = 0.0
        for k in 0:n-1
            sum += gauss_legendre_16(x -> functs(x, cfg.l0, res_prop),
                                     a + k*h, a + (k+1)*h)
        end
        sum
    end

    tot = integ(SMIN, smax)
    num = integ(SMIN, Float64(s))
    num / tot
end

# ------------------------------------------------------------------
# Loop: 8 casos, grid de s, exporta duas CDFs
# ------------------------------------------------------------------
for (k, smax_t) in enumerate(smax_targets)
    eps = (smax_t - xmp^2) / (2.0 * (e0 + pp))
    smax_act = xmp^2 + 2.0 * eps * (e0 + pp)

    # Grid uniforme + refinado perto do Δ
    grid = collect(range(SMIN, smax_act, length=2000))
    if smax_act > 2.0
        append!(grid, collect(range(1.3, 2.0, length=300)))
        sort!(grid)
        unique!(grid)
    end

    outpath = joinpath(DATA_OUT, "julia_theo_cdf_case$(k).txt")
    open(outpath, "w") do io
        @printf(io, "# k=%d smax=%.6e eps=%.6e\n", k, smax_act, eps)
        @printf(io, "# s F_algorithm F_physics\n")
        for s in grid
            fa = cdf_algorithm(s, cfg, eps, res)
            fp = cdf_physics(s, cfg, eps, res)
            @printf(io, "%.16e %.16e %.16e\n", s, fa, fp)
        end
    end
    @printf(stderr, "case %d → %s (smax=%.4f)\n", k, outpath, smax_act)
end