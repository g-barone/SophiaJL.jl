# test/test_data.jl
using SophiaJL
using Test

# Traz as constantes internas do SophiaJL para o escopo deste teste
using SophiaJL: NAMP, AM, AM2, ICHP, ISTR, IBAR, S_LIFE, FRES, XLIMRES, DEFAULT_IDB, LBARP,
                CBR, KDEC, DEFAULT_IDEB, NAMPRESp, NAMPRESn, AMRESp, AMRESn, BGAMMAp, BGAMMAn,
                RATIOJp, RATIOJn, WIDTHp, WIDTHn, ELIMITSp, ELIMITSn, IDBRES1p, IDBRES2p, IDBRES3p,
                IDBRES1n, IDBRES2n, IDBRES3n, RESLIMp, RESLIMn, CBRRES1p, CBRRES1n, CBRRES2p,
                CBRRES2n, CBRRES3p, CBRRES3n, KDECRES1p, KDECRES1n, KDECRES2p, KDECRES2n,
                KDECRES3p, KDECRES3n, PPT0, CCHIK, DEFAULT_PAR

@testset "Validação de data.jl (DATDEC + PARAM_INI)" begin

    @testset "1. Dimensões das 49 partículas" begin
        for arr in (NAMP, AM, AM2, ICHP, ISTR, IBAR, S_LIFE, FRES, XLIMRES, DEFAULT_IDB, LBARP)
            @test length(arr) == 49
        end
        @test length(CBR) == 102
        @test length(KDEC) == 612
        @test DEFAULT_IDEB == 0
    end

    @testset "2. Dimensões das 9 ressonâncias" begin
        for arr in (
            NAMPRESp, NAMPRESn, AMRESp, AMRESn, BGAMMAp, BGAMMAn,
            RATIOJp, RATIOJn, WIDTHp, WIDTHn, ELIMITSp, ELIMITSn,
            IDBRES1p, IDBRES2p, IDBRES3p, IDBRES1n, IDBRES2n, IDBRES3n,
        )
            @test length(arr) == 9
        end
        @test length(RESLIMp) == 36 && length(RESLIMn) == 36
        @test length(CBRRES1p) == 18 && length(CBRRES1n) == 18
        @test length(CBRRES2p) == 36 && length(CBRRES2n) == 36
        @test length(CBRRES3p) == 26 && length(CBRRES3n) == 22
        @test length(KDECRES1p) == 90 && length(KDECRES1n) == 90
        @test length(KDECRES2p) == 180 && length(KDECRES2n) == 180
        @test length(KDECRES3p) == 130 && length(KDECRES3n) == 110
    end

    @testset "3. Dimensões de PARAM_INI" begin
        @test length(PPT0) == 33
        @test size(CCHIK) == (3, 9)
        @test all(==(2.0), CCHIK[:, 1:7])
        @test all(==(3.0), CCHIK[:, 8:9])
        @test length(DEFAULT_PAR) == 8
    end

    @testset "4. Consistência de massas e antipartículas" begin
        for i in 1:49
            @test isapprox(AM2[i], AM[i]^2; atol = 1e-5)
        end

        expected_lbarp = (
    1, 3, 2, 5, 4, 6, 8, 7, 10, 9, 11, 12,
    -13, -14, 16, 15, 18, 17, 13, 14,
    22, 21, 23, 24, 26, 25, 27, 29, 28, 31, 30, 32, 33,
    -34, -35, -36, -37, -38, -39, -40, -41, -42, -43, -44, -45, -46, -47, -48, -49,
        )

        @test LBARP == expected_lbarp

    end

    @testset "5. Integridade dos ponteiros de decaimento SIBYLL" begin
        for i in 1:49
            idc = DEFAULT_IDB[i]
            idc == 0 && continue
            while true
                @test 1 <= idc <= length(CBR)
                kd = 6 * (idc - 1) + 1
                nd = KDEC[kd]
                @test 1 <= nd <= 4
                for j in 1:nd
                    daughter = KDEC[kd + 1 + j]
                    @test 1 <= daughter <= 49
                end
                CBR[idc] >= 1.0 && break
                idc += 1
            end
        end
    end

    @testset "6. Integridade dos ponteiros de ressonâncias" begin
        for (idbs, cbrs, kdecs) in (
            (IDBRES1p, CBRRES1p, KDECRES1p),
            (IDBRES2p, CBRRES2p, KDECRES2p),
            (IDBRES3p, CBRRES3p, KDECRES3p),
            (IDBRES1n, CBRRES1n, KDECRES1n),
            (IDBRES2n, CBRRES2n, KDECRES2n),
            (IDBRES3n, CBRRES3n, KDECRES3n),
        )
            for idx in idbs
                idx == 0 && continue
                j = idx
                while true
                    @test 1 <= j <= length(cbrs)
                    base = 5 * (j - 1)
                    @test kdecs[base + 1] == 2
                    @test 1 <= kdecs[base + 3] <= 49
                    @test 1 <= kdecs[base + 4] <= 49
                    cbrs[j] >= 1.0 && break
                    j += 1
                end
            end
        end
    end

end