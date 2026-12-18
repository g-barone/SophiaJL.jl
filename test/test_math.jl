# test/test_math.jl
using Test
using Random
using SophiaJL
using SophiaJL: gauss_legendre_16, po_altra, po_trans, po_xlam, po_rndgam, po_rndbet

@testset "Validação de math.jl" begin

    @testset "1. gauss_legendre_16" begin
        # Quadratura de 16 pontos é exata para polinômios até grau 31
        @test isapprox(gauss_legendre_16(x -> 1.0, 0.0, 3.0), 3.0; atol = 1e-8)
        @test isapprox(gauss_legendre_16(x -> x^5, 0.0, 2.0), 2.0^6 / 6.0; rtol = 1e-8)
        @test isapprox(gauss_legendre_16(x -> x^30, -1.0, 1.0), 2.0 / 31.0; rtol = 1e-8)
        @test isapprox(gauss_legendre_16(sin, 0.0, pi), 2.0; rtol = 1e-8)
    end

    @testset "2. po_altra (Transformação de Lorentz)" begin
        ga, bgz = 1.25, 0.75
        m = 0.93827

        p, px, py, pz, e = po_altra(ga, 0.0, 0.0, bgz, 0.0, 0.0, 0.0, m)
        @test isapprox(px, 0.0; atol = 1e-12)
        @test isapprox(py, 0.0; atol = 1e-12)
        @test isapprox(pz, bgz * m; rtol = 1e-12)
        @test isapprox(e, ga * m; rtol = 1e-12)
        @test isapprox(p, abs(pz); rtol = 1e-12)

        _, px0, py0, pz0, e0 = po_altra(ga, 0.0, 0.0, -bgz, px, py, pz, e)
        @test isapprox(e0^2 - (px0^2 + py0^2 + pz0^2), m^2; rtol = 1e-12)
        @test isapprox(pz0, 0.0; atol = 1e-12)
        @test isapprox(e0, m; rtol = 1e-12)
    end

    @testset "3. po_trans (Rotação 3D)" begin
        de, fe = 0.7, 1.1
        cde, sde = cos(de), sin(de)
        cfe, sfe = cos(fe), sin(fe)
        x, y, z = po_trans(1.2, -0.5, 0.8, cde, sde, cfe, sfe)

        @test isapprox(x^2 + y^2 + z^2, 1.2^2 + (-0.5)^2 + 0.8^2; rtol = 1e-12)
        @test po_trans(1.0, 2.0, 3.0, 1.0, 0.0, 1.0, 0.0) == (1.0, 2.0, 3.0)
    end

    @testset "4. po_xlam (Função de Källén)" begin
        s, m1_2, m2_2 = 4.0, 0.93827^2, 0.13957^2
        ref = sqrt((s - (sqrt(m1_2) + sqrt(m2_2))^2) * (s - (sqrt(m1_2) - sqrt(m2_2))^2))
        @test isapprox(po_xlam(s, m1_2, m2_2), ref; rtol = 1e-12)
        @test isapprox(po_xlam(s, m2_2, m1_2), ref; rtol = 1e-12)
    end

    @testset "5. po_rndgam e po_rndbet" begin
        rng1 = MersenneTwister(42)
        rng2 = MersenneTwister(42)
        @test po_rndgam(rng1, 1.5, 2.5) == po_rndgam(rng2, 1.5, 2.5)
        @test po_rndbet(rng1, 2.5, 0.5) == po_rndbet(rng2, 2.5, 0.5)

        # Média teórica de Beta(α, β) = α / (α + β) = 2.5 / 3.0
        n_samples = 20_000
        vals = [po_rndbet(rng1, 2.5, 0.5) for _ in 1:n_samples]
        @test all(0.0 .<= vals .<= 1.0)
        @test isapprox(sum(vals) / n_samples, 2.5 / 3.0; atol = 0.015)

        # Validação de parâmetros positivos
        @test_throws ArgumentError po_rndgam(rng1, 0.0, 1.0)
        @test_throws ArgumentError po_rndgam(rng1, -1.0, 1.0)
        @test_throws ArgumentError po_rndgam(rng1, 1.0, 0.0)
        @test_throws ArgumentError po_rndgam(rng1, 1.0, -0.5)
        @test_throws ArgumentError po_rndbet(rng1, 0.0, 1.0)
        @test_throws ArgumentError po_rndbet(rng1, -2.0, 1.0)
        @test_throws ArgumentError po_rndbet(rng1, 1.0, 0.0)
        @test_throws ArgumentError po_rndbet(rng1, 1.0, -0.5)
    end

end