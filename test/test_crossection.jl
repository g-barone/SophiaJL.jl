# test/test_crossection.jl
using Test
using SophiaJL
using SophiaJL: ResonanceProps, initial, breitwigner, pl, ef, singleback, twoback, crossection

@testset "Validação de crossection.jl" begin

    @testset "1. initial(l0)" begin
        rp = initial(13)
        rn = initial(14)
        @test rp isa ResonanceProps
        @test rn isa ResonanceProps
        @test rp.nampres[1] == "D+1232"
        @test rn.nampres[1] == "D01232"
        @test isapprox(rp.sig0[1], (4.893089117 / SophiaJL.AM2[13]) * 1.0 * 5.6; rtol = 1e-12)
        @test isapprox(rn.sig0[1], (4.893089117 / SophiaJL.AM2[14]) * 1.0 * 6.1; rtol = 1e-12)
        @test_throws ArgumentError initial(1)
    end

    @testset "2. Funções auxiliares (breitwigner, pl, ef, singleback, twoback)" begin
        @test breitwigner(100.0, 0.11, 1.231, 0.0) == 0.0
        @test breitwigner(100.0, 0.11, 1.231, 0.34) > 0.0
        @test pl(0.10, 0.152, 0.25, 2.0) == 0.0
        @test isapprox(pl(0.25, 0.152, 0.25, 2.0), 1.0; rtol = 1e-12)
        @test ef(0.15, 0.152, 0.17) == 0.0
        @test isapprox(ef(0.237, 0.152, 0.17), 0.5; rtol = 1e-12)
        @test ef(0.40, 0.152, 0.17) == 1.0
        @test_throws ArgumentError ef(0.2, 0.1, 0.0)
        @test singleback(0.10) == 0.0
        @test singleback(0.25) > 0.0
        @test twoback(0.30) == 0.0
        @test twoback(0.60) > 0.0
    end

    @testset "3. crossection (limiar, pico da Δ(1232), alta energia e consistência de ndir)" begin
        # Abaixo do limiar de fotoprodução (s < 1.1646)
        @test crossection(0.10, 3, 13) == 0.0
        @test crossection(0.10, 3, 14) == 0.0

        # Região da ressonância Δ(1232) (~0.34 GeV): soma das 9 ressonâncias bate com ndir=1
        x_res = 0.34
        sum_res = sum(crossection(x_res, 10 + i, 13) for i in 1:9)
        @test isapprox(crossection(x_res, 1, 13), sum_res; rtol = 1e-12)
        @test crossection(x_res, 11, 13) > 300.0 # pico característico da Δ(1232) em μb

        # Consistência entre modos (ndir = 3, 1, 4, 5, 10)
        x_mid = 1.5
        @test isapprox(
            crossection(x_mid, 3, 13),
            crossection(x_mid, 2, 13) + crossection(x_mid, 5, 13) + crossection(x_mid, 10, 13) +
            (crossection(x_mid, 0, 13) - crossection(x_mid, 9, 13));
            rtol = 1e-12,
        )

        # Alta energia (x > 10 GeV): ressonâncias e canal direto zeram
        @test crossection(50.0, 1, 13) == 0.0
        @test crossection(50.0, 4, 13) == 0.0
        @test crossection(50.0, 11, 13) == 0.0
        @test crossection(50.0, 3, 14) > 50.0

        # Entradas inválidas
        @test_throws ArgumentError crossection(1.0, 25, 13)
        @test_throws ArgumentError crossection(1.0, 3, 99)
        @test_throws ArgumentError crossection(-0.1, 3, 13)
        @test_throws ArgumentError crossection(Inf, 3, 13)
        @test_throws ArgumentError crossection(0.1, 20, 13)
    end

    @testset "4. Referências numéricas do Fortran" begin
        # Valores de eventgen.f, com INITIAL(nl0) chamado antes de cada núcleon.
        # As diferenças pequenas são comparadas com tolerância, não bit a bit.
        @test isapprox(crossection(0.34, 1, 13), 427.23630340654864; rtol = 1e-12, atol = 1e-10)
        @test isapprox(crossection(0.34, 11, 13), 408.62195883967757; rtol = 1e-12, atol = 1e-10)
        @test isapprox(crossection(1.5, 3, 13), 155.08735282237586; rtol = 1e-12, atol = 1e-10)
        @test isapprox(crossection(0.34, 4, 13), 79.993800791533374; rtol = 1e-12, atol = 1e-10)
        @test isapprox(crossection(1.5, 3, 14), 138.49865163370987; rtol = 1e-12, atol = 1e-10)
        @test isapprox(crossection(5.0, 11, 14), 0.022488574475566261; rtol = 1e-12, atol = 1e-10)
    end

    @testset "5. Modos de ressonância individual acima de 10 GeV" begin
        # O Fortran (eventgen.f) não define ndir >= 11 para x > 10 GeV: devolve o valor
        # retido da chamada anterior. Em processo limpo dá 0, e o Julia também.
        for nl0 in (13, 14), ndir in 11:19, x in (10.0001, 12.0, 20.0, 1e3, 1e4)
            @test crossection(x, ndir, nl0) == 0.0
        end
        # Em x = 10 o bloco ainda é avaliado: referência Fortran com
        # -fdefault-real-8 -fdefault-double-8 (idêntica bit a bit no Julia).
        @test isapprox(crossection(10.0, 11, 13), 4.4188543382399290e-3; rtol = 1e-12)
        @test crossection(10.0, 12, 13) > 0 && crossection(10.0, 11, 14) > 0
    end


    @testset "6. Grade completa Fortran" begin
        ref = joinpath(@__DIR__, "math_cross_tests", "crossection_validation",
                    "results", "ref_crossection_fortran.dat")
        maxrel = 0.0; nzero = 0; n = 0; nskip = 0
        for line in eachline(ref)
            isempty(strip(line)) && continue
            c = split(line)
            l0 = parse(Int, c[1]); ndir = parse(Int, c[2])
            x = parse(Float64, c[3]); σf = parse(Float64, c[4])
            if ndir >= 11 && x > 10.0      # Fortran: valor retido, indefinido
                nskip += 1; continue
            end
            σj = crossection(x, ndir, l0)
            n += 1
            (σf == 0) != (σj == 0) && (nzero += 1)
            σf != 0 && (maxrel = max(maxrel, abs(σj - σf) / abs(σf)))

        end

        @test n + nskip == 16040
        @test nzero == 0
        @test maxrel < 1e-12
        
        end

end