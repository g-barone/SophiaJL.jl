using SophiaJL
using Random, Printf
using SophiaJL: sample_s

const N = 100_000
const L0 = 13
const E0 = 1.0e8
const TBB = 6000.0
const S_MAX_TARGETS = (9.0, 9.9999, 10.0, 10.0001, 11.0, 20.0, 100.0, 400.0)

cfg = SimulationConfig(L0, E0, BlackbodyField(TBB))
res_prop = initial(L0)
xmp = SophiaJL.AM[L0]
pp = sqrt(E0^2 - xmp^2)

summary_path = joinpath(@__DIR__, "transition_summary_julia.txt")
open(summary_path, "w") do summary
    for (k, smax_target) in enumerate(S_MAX_TARGETS)
        eps_fixed = (smax_target - xmp^2) / (2.0 * (E0 + pp))
        smax_actual = max(1.1646, xmp^2 + 2.0 * eps_fixed * (E0 + pp))
        @printf(
            summary,
            "CASE %d target=%.6e actual=%.6e eps_fixed=%.6e\n",
            k,
            smax_target,
            smax_actual,
            eps_fixed,
        )

        rng = MersenneTwister(1000 + k)
        output_path = joinpath(@__DIR__, "julia_s_case$(k).txt")
        open(output_path, "w") do io
            for _ in 1:N
                s = sample_s(rng, cfg, eps_fixed, res_prop)
                @printf(io, "%.16e\n", s)
            end
        end
    end
end
