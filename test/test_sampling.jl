# test/test_sampling.jl
using Test
using Random
using Statistics

using SophiaJL
for sym in names(SophiaJL; all = true)
    if Base.isidentifier(sym) && sym ∉ (:SophiaJL, :eval, :include) && !startswith(string(sym), "#")
        @eval using SophiaJL: $sym
    end
end



@testset "Validação de sampling.jl" begin
    @testset "1. Funções auxiliares (photd, probint_pl, functs, f_epspl)" begin
        @test photd(1.0e-3, 0.0) == 0.0
        @test photd(0.0, 2.725) == 0.0
        @test photd(1.0e-3, 2.725) > 0.0
        @test photd(1.0, 2.725) == 0.0  # ephkt > 80

        @test isapprox(probint_pl(1.0, exp(2.0), 1.0), 2.0; rtol = 1e-12)
        @test isapprox(probint_pl(1.0, 2.0, 2.0), 0.5; rtol = 1e-12)

        @test functs(1.10, 13) == 0.0
        @test functs(1.52, 13) > 0.0

        pl = PowerLawField(1.5, 2.5, 1.0, 1e-3, 1e2)
        @test isapprox(f_epspl(0.5, pl), 0.5^(-0.5); rtol = 1e-12)
        @test isapprox(f_epspl(2.0, pl), 2.0^(-1.5); rtol = 1e-12)
    end

    @testset "2. sample_eps para BlackbodyField (CMB 2.725 K)" begin
        bb = BlackbodyField(2.725)

        # Próton abaixo do limiar para CMB (~10^11 GeV): deve retornar 0.0
        cfg_low = SimulationConfig(13, 1.0e8, bb)
        @test sample_eps(MersenneTwister(1), cfg_low) == 0.0

        # Próton ultra-energético (10^11 GeV) acima do limiar GZK
        cfg_gzk = SimulationConfig(13, 1.0e11, bb)
        rng1 = MersenneTwister(123)
        rng2 = MersenneTwister(123)
        e1 = sample_eps(rng1, cfg_gzk)
        e2 = sample_eps(rng2, cfg_gzk)
        @test e1 == e2
        @test 0.0 < e1 <= 0.007 * bb.tbb
    end

    @testset "3. sample_eps para PowerLawField (simples e quebrada)" begin
        # Lei simples
        pl_simple = PowerLawField(2.0, 1.0e-2, 1.0e2)
        cfg_s = SimulationConfig(13, 1.0e8, pl_simple)
        rng = MersenneTwister(42)
        samples_s = [sample_eps(rng, cfg_s) for _ in 1:200]
        @test all(e -> 1.0e-2 <= e <= 1.0e2, samples_s)

        # Lei quebrada
        pl_broken = PowerLawField(1.0, 2.5, 1.0, 1.0e-2, 1.0e2)
        cfg_b = SimulationConfig(14, 1.0e8, pl_broken)
        samples_b = [sample_eps(rng, cfg_b) for _ in 1:200]
        @test all(e -> 1.0e-2 <= e <= 1.0e2, samples_b)

        # Abaixo do limiar: E0 = 100 GeV e epsmax = 1e-3 eV -> 0.0
        pl_below = PowerLawField(2.0, 1.0e-6, 1.0e-3)
        cfg_low = SimulationConfig(13, 100.0, pl_below)
        @test sample_eps(rng, cfg_low) == 0.0
    end

    @testset "4. sample_s (região de rejeição e inversão analítica)" begin
        cfg = SimulationConfig(13, 1.0e8, PowerLawField(2.0, 1.0e-2, 1.0e2))
        rng = MersenneTwister(77)

        # Caso de baixa energia (smax <= 10 -> apenas rejeição)
        eps_low  = 2.0e-9  # 2 eV em GeV
        smax_low = SophiaJL.AM[13]^2 + 2.0 * eps_low * (cfg.e0 + sqrt(cfg.e0^2 - SophiaJL.AM[13]^2))
        s_low    = sample_s(rng, cfg, eps_low)
        @test 1.1646 <= s_low <= smax_low

        # Caso de alta energia (smax > 10 -> rejeição + inversão analítica)
        eps_hi  = 1.0e-6   # 1 keV em GeV
        smax_hi = SophiaJL.AM[13]^2 + 2.0 * eps_hi * (cfg.e0 + sqrt(cfg.e0^2 - SophiaJL.AM[13]^2))
        s_vals  = [sample_s(rng, cfg, eps_hi) for _ in 1:200]
        @test all(s -> 1.1646 <= s <= smax_hi, s_vals)
        @test any(s -> s > 10.0, s_vals)
    end

    @testset "5. Ramo limite de sample_s (smax - smin <= 1e-8)" begin
        cfg  = SimulationConfig(13, 1.0e8, PowerLawField(2.0, 1.0e-2, 1.0e2))
        xmp  = SophiaJL.AM[13]
        pp   = sqrt(cfg.e0^2 - xmp^2)
        smin = 1.1646

        # Caso A: exatamente no limiar (smax == smin -> smax - smin == 0 <= 1e-8)
        eps_exact = (smin - xmp^2) / (2.0 * (cfg.e0 + pp))
        rng_a     = MersenneTwister(101)
        rng_ref   = MersenneTwister(101)
        s_a       = sample_s(rng_a, cfg, eps_exact)
        @test s_a == smin + rand(rng_ref) * 1.0e-6
        @test smin <= s_a < smin + 1.0e-6

        # Caso B: ligeiramente acima do limiar, mas ainda com smax - smin <= 1e-8
        eps_near  = (smin + 5.0e-9 - xmp^2) / (2.0 * (cfg.e0 + pp))
        rng_b     = MersenneTwister(202)
        vals_near = [sample_s(rng_b, cfg, eps_near) for _ in 1:1000]
        @test all(s -> smin <= s < smin + 1.0e-6, vals_near)

        # Média uniforme em [smin, smin + 1e-6] deve ficar próxima de smin + 0.5e-6
        @test isapprox(mean(vals_near) - smin, 0.5e-6; atol = 0.05e-6)
    end

    @testset "6. Validação estatística de sample_eps e sample_s" begin
        rng       = MersenneTwister(2026)
        n_samples = 20_000

        # 6a. PowerLawField simples: p(ε) ∝ ε^(-2) em [10, 100] eV
        # Com e0 = 1e8 GeV: epsth ≈ 1.42 eV < 10 eV e epsxx = 1260 eV > 100 eV
        pl_s    = PowerLawField(2.0, 10.0, 100.0)
        cfg_pls = SimulationConfig(13, 1.0e8, pl_s)
        eps_s   = [sample_eps(rng, cfg_pls) for _ in 1:n_samples]

        # Média teórica de ε^(-2) em [a, b]: (a*b / (b - a)) * ln(b / a)
        a, b      = 10.0, 100.0
        mean_theo = (a * b / (b - a)) * log(b / a)
        @test isapprox(mean(eps_s), mean_theo; rtol = 0.03)

        # Checagem por quartis (CDF: F(ε) = (ε^-1 - a^-1) / (b^-1 - a^-1))
        q_edges = [1.0 / (1.0 / a - q * (1.0 / a - 1.0 / b)) for q in (0.25, 0.5, 0.75)]
        @test isapprox(count(<(q_edges[1]), eps_s) / n_samples, 0.25; atol = 0.02)
        @test isapprox(count(<(q_edges[2]), eps_s) / n_samples, 0.50; atol = 0.02)
        @test isapprox(count(<(q_edges[3]), eps_s) / n_samples, 0.75; atol = 0.02)

        # 6b. PowerLawField quebrada: proporção abaixo vs. acima da quebra (epsb = 20 eV)
        pl_b    = PowerLawField(1.0, 2.5, 20.0, 5.0, 100.0)
        cfg_plb = SimulationConfig(13, 1.0e8, pl_b)
        eps_b   = [sample_eps(rng, cfg_plb) for _ in 1:n_samples]

        w1              = probint_pl(5.0, 20.0, 1.0)
        w2              = (20.0^(2.5 - 1.0)) * probint_pl(20.0, 100.0, 2.5)
        frac_below_theo = w1 / (w1 + w2)
        @test isapprox(count(<(20.0), eps_b) / n_samples, frac_below_theo; atol = 0.02)

        # 6c. sample_s na região de rejeição (smax <= 10): pico da Δ(1232) vs. cauda
        cfg_s   = SimulationConfig(13, 1.0e8, pl_s)
        eps_rej = 2.0e-8  # GeV -> smax ≈ 8.88 <= 10.0
        s_rej   = [sample_s(rng, cfg_s, eps_rej) for _ in 1:n_samples]

        # Compara fração em [1.3, 1.8] (Δ(1232)) vs. [5.0, 5.5] com a razão das integrais
        int_peak = gauss_legendre_16(s -> functs(s, 13), 1.3, 1.8)
        int_tail = gauss_legendre_16(s -> functs(s, 13), 5.0, 5.5)
        f_peak   = count(s -> 1.3 <= s <= 1.8, s_rej) / n_samples
        f_tail   = count(s -> 5.0 <= s <= 5.5, s_rej) / n_samples
        @test f_tail > 2.0 * f_peak
        @test isapprox(f_peak / f_tail, int_peak / int_tail; rtol = 0.15)

        # 6d. sample_s na região de inversão analítica (s > 10): CDF ∝ (s^β - s0^β)
        eps_inv  = 1.0e-6  # GeV -> smax ≈ 400.88
        xmp      = SophiaJL.AM[13]
        smax_inv = xmp^2 + 2.0 * eps_inv * (cfg_s.e0 + sqrt(cfg_s.e0^2 - xmp^2))
        s_all    = [sample_s(rng, cfg_s, eps_inv) for _ in 1:n_samples]
        s_gt10   = filter(>(10.0), s_all)
        @test length(s_gt10) > 1000

        beta          = 2.04
        s_median_theo = (0.5 * (10.0^beta + smax_inv^beta))^(1.0 / beta)
        @test isapprox(count(<(s_median_theo), s_gt10) / length(s_gt10), 0.5; atol = 0.03)
    end

end