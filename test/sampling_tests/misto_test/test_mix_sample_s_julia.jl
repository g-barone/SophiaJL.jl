using SophiaJL, Random, Printf
using SophiaJL: sample_s, functs, AM

const N     = 100_000
const NGRID = 2000
const SMIN  = 1.1646
const S0    = 10.0

l0 = 13; e0 = 1.0e8; tbb = 6000.0
cfg = SimulationConfig(l0, e0, BlackbodyField(tbb))
res = initial(cfg.l0)

xmp = SophiaJL.AM[cfg.l0]
pp  = sqrt(e0^2 - xmp^2)
smax_targets = [11.0, 20.0, 50.0, 100.0, 400.0]

open("julia_mix_summary.txt", "w") do io
    println(io, "# K eps_fixed smax I1 I2 P_rej_theory N n_rej freq_rej z_score")
    println(io, "#---")

    for (k, smax_t) in enumerate(smax_targets)
        eps_fixed = (smax_t - xmp^2) / (2.0*(e0 + pp))
        smax_act  = xmp^2 + 2.0*eps_fixed*(e0 + pp)

        # I1 = ∫_{smin}^{s0} functs(s) ds  (midpoint, NGRID pontos)
        h1 = (S0 - SMIN) / NGRID
        i1 = sum(functs(SMIN + (j - 0.5)*h1, cfg.l0, res) for j in 1:NGRID) * h1

        # I2 = ∫_{s0}^{smax} functs(s) ds
        h2 = (smax_act - S0) / NGRID
        i2 = sum(functs(S0 + (j - 0.5)*h2, cfg.l0, res) for j in 1:NGRID) * h2

        p_rej = i1 / (i1 + i2)

        rng = MersenneTwister(300 + k)
        n_below = 0
        open("julia_mix_case$(k).txt", "w") do jio
            for _ in 1:N
                s = sample_s(rng, cfg, eps_fixed, res)
                @printf(jio, "%.16e\n", s)
                s < S0 && (n_below += 1)
            end
        end
        freq_rej = n_below / N
        z_score  = (freq_rej - p_rej) / sqrt(p_rej*(1 - p_rej)/N)

        @printf(io, "%3d %.6e %.6e %.6e %.6e %.5f %8d %8d %.5f %6.2f\n",
                k, eps_fixed, smax_act, i1, i2, p_rej, N,
                n_below, freq_rej, z_score)
    end
end