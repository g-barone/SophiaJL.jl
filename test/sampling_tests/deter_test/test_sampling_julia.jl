using SophiaJL
using Printf
using SophiaJL: photd, probint_pl, functs, prob_epskt, prob_epspl

# These values and grids match test/sampling_tests/deter_test/test_sampling.f.
l0 = 13
e0 = 1.0e8
tbb = 2.725
alpha1 = 2.0
alpha2 = 2.5
epsb = 20.0
epsmin = 1.0e-2
epsmax = 1.0e2

bb_field = BlackbodyField(tbb)
pl_field = PowerLawField(alpha1, alpha2, epsb, epsmin, epsmax)
cfg_bb = SimulationConfig(l0, e0, bb_field)
cfg_pl = SimulationConfig(l0, e0, pl_field)

res_prop = initial(l0)
n = 400

output_path = joinpath(@__DIR__, "julia_photon.txt")
open(output_path, "w") do io
    # PHOTD(eps, tbb), eps in eV.
    for i in 0:n
        eps = 1.0e-5 * (1.0 / 1.0e-5)^(i / n)
        @printf(io, "PHOTD % .16e % .16e % .16e\n", eps, tbb, photd(eps, tbb))
    end

    # PROBINT_PL(epsi, epsf, p), with epsi fixed at 1e-5 and p = 2.
    for i in 0:n
        epsf = 1.0e-5 * (1.0 / 1.0e-5)^(i / n)
        @printf(
            io,
            "PROBINT_PL % .16e % .16e\n",
            epsf,
            probint_pl(1.0e-5, epsf, 2.0),
        )
    end

    # FUNCTS(s), s in GeV^2.
    smin = 1.1646
    smax = 1.0e2
    for i in 0:n
        s = smin * (smax / smin)^(i / n)
        @printf(io, "FUNCTS % .16e % .16e\n", s, functs(s, l0, res_prop))
    end

    # PROB_EPSKT and PROB_EPSPL, eps in eV.
    for i in 0:n
        eps = 1.0e-4 * (1.0e4 / 1.0e-4)^(i / n)
        @printf(io, "PROB_EPSKT % .16e % .16e\n", eps, prob_epskt(eps, cfg_bb, res_prop))
        @printf(io, "PROB_EPSPL % .16e % .16e\n", eps, prob_epspl(eps, cfg_pl, res_prop))
    end

    for eps in (2.55e-4, 5.11e-4, 1.0, 10.0, 1.0e3)
        @printf(io, "PROB_EPSKT % .16e % .16e\n", eps, prob_epskt(eps, cfg_bb, res_prop))
        @printf(io, "PROB_EPSPL % .16e % .16e\n", eps, prob_epspl(eps, cfg_pl, res_prop))
    end
end

println("Resultados salvos em: ", output_path)
