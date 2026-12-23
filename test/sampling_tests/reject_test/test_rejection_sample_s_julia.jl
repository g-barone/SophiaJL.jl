using SophiaJL
using Random, Printf
using SophiaJL: sample_s, functs

const N     = 100_000
const NGRID = 2000
const SMIN  = 1.1646
const PMAX  = 1300.0

l0 = 13; e0 = 1.0e8; tbb = 6000.0
bb_field = BlackbodyField(tbb)
cfg = SimulationConfig(l0, e0, bb_field)
res = initial(cfg.l0)

xmp  = SophiaJL.AM[cfg.l0]
pp   = sqrt(e0^2 - xmp^2)
eps_arr = [1.0e-11, 8.0e-10, 2.8e-9, 1.03e-8, 2.03e-8, 2.28e-8]

data_dir = @__DIR__
summary_path = joinpath(data_dir, "julia_rej_summary.txt")
open(summary_path, "w") do io
    println(io, "# K eps_fixed smax_actual fmax_grid N out_of_bounds above_pmax max_f_sampled")
    println(io, "#---")

    for (k, eps) in enumerate(eps_arr)
        smax_act = max(SMIN, xmp^2 + 2.0 * eps * (e0 + pp))

        fmax = 0.0
        for j in 1:NGRID
            sgrid = SMIN + (j-1)/(NGRID-1) * (smax_act - SMIN)
            v = functs(sgrid, cfg.l0, res)
            v > fmax && (fmax = v)
        end

        smin_chk, smax_chk = if smax_act - SMIN <= 1e-8
            (SMIN - 1e-9, SMIN + 1e-5)
        else
            (SMIN - 1e-9, smax_act + 1e-9)
        end

        rng = MersenneTwister(100 + k)
        out_of_bounds = 0
        above_pmax    = 0
        max_f_samp    = 0.0

        output_path = joinpath(data_dir, "julia_rej_case$(k).txt")
        open(output_path, "w") do jio
            for _ in 1:N
                s = sample_s(rng, cfg, eps, res)
                @printf(jio, "%.16e\n", s)
                (s < smin_chk || s > smax_chk) && (out_of_bounds += 1)
                v = functs(s, cfg.l0, res)
                v > PMAX && (above_pmax += 1)
                v > max_f_samp && (max_f_samp = v)
            end
        end

        @printf(io, "%3d %.6e %.6e %.6e %8d %6d %6d %.6e\n",
                k, eps, smax_act, fmax, N,
                out_of_bounds, above_pmax, max_f_samp)
    end
end