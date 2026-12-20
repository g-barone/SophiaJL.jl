using SophiaJL, Random, Printf
using SophiaJL: functs, AM

# Variante "literal do Fortran": a proposta da rejeição é uniforme em [smin, smax]
function sample_s_fortranlike(rng, cfg, eps, res_prop)
    xmp = AM[cfg.l0]; e0 = cfg.e0; pp = sqrt(e0*e0 - xmp*xmp)
    smin = 1.1646
    smax = max(smin, xmp*xmp + 2.0*Float64(eps)*(e0 + pp))
    s0 = 10.0; s_hi = min(smax, s0)
    sint1 = gauss_legendre_16(s -> functs(s, cfg.l0, res_prop), smin, s_hi)
    use_rej = true
    if smax > s0
        sint2 = gauss_legendre_16(s -> functs(s, cfg.l0, res_prop), s0, smax)
        tot = sint1 + sint2
        tot > 0.0 && rand(rng) > sint1/tot && (use_rej = false)
    end
    if use_rej
        pmax = 1300.0
        while true
            s = smin + rand(rng)*(smax - smin)      # única diferença
            rand(rng)*pmax <= functs(s, cfg.l0, res_prop) && return s
        end
    else
        r4 = rand(rng); beta = 2.04
        return (r4*(smax^beta) - (r4 - 1.0)*(s0^beta))^(1.0/beta)
    end
end

cfg = SimulationConfig(13, 1.0e8, PowerLawField(1.5, 2.5, 20.0, 0.1, 1.0e4))
rp  = initial(13)
open(joinpath(@__DIR__, "julia_s_mix_fortranlike.txt"), "w") do io
    rng = MersenneTwister(4)
    for _ in 1:100_000
        @printf(io, "%.16e\n", sample_s_fortranlike(rng, cfg, 1.0e-6, rp))
    end
end