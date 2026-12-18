using SophiaJL
using Random, Printf
using SophiaJL: sample_eps, sample_s

const N = 100_000

l0 = 13
e0 = 1.0e8
tbb = 6000.0
epsmin = 0.1
epsmax = 1.0e4
epsb = 20.0
alpha1 = 1.5
alpha2 = 2.5

bb_field = BlackbodyField(tbb)
pl_field = PowerLawField(alpha1, alpha2, epsb, epsmin, epsmax)
cfg_bb = SimulationConfig(l0, e0, bb_field)
cfg_pl = SimulationConfig(l0, e0, pl_field)

res_prop = initial(l0)

function write_samples(filename, sampler, rng, args...)
    output_path = joinpath(@__DIR__, filename)
    open(output_path, "w") do io
        for _ in 1:N
            @printf(io, "%.16e\n", sampler(rng, args...))
        end
    end
    return output_path
end

outputs = (
    write_samples("julia_eps_bb.txt", sample_eps, MersenneTwister(1), cfg_bb, res_prop),
    write_samples("julia_eps_pl.txt", sample_eps, MersenneTwister(2), cfg_pl, res_prop),
    write_samples("julia_s_rej.txt", sample_s, MersenneTwister(3), cfg_pl, 2.0e-8, res_prop),
    write_samples("julia_s_mix.txt", sample_s, MersenneTwister(4), cfg_pl, 1.0e-6, res_prop),
)

println("Amostras salvas em:")
foreach(println, outputs)
