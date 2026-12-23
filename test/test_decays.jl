using Test
using Random
using SophiaJL
using SophiaJL: decpar, decpar_phasespace, decsib!, initial, EventState, push_particle!


@testset "Validação de decays.jl" begin
    idb_all = collect(SophiaJL.DEFAULT_IDB)

    @testset "1. Conservação em decpar (2 corpos: pi0 -> gamma + gamma)" begin
        rng   = MersenneTwister(42)
        m_pi0 = SophiaJL.AM[6]
        p0    = (0.5, -0.3, 2.0, sqrt(0.5^2 + 0.3^2 + 2.0^2 + m_pi0^2), m_pi0)

        ll, moms = decpar(rng, 6, p0, idb_all)
        @test length(ll) == 2
        @test all(==(1), ll)  # dois fótons (para RBR <= 0.988, dominante)

        px = sum(m -> m[1], moms)
        py = sum(m -> m[2], moms)
        pz = sum(m -> m[3], moms)
        ee = sum(m -> m[4], moms)

        @test isapprox(px, p0[1]; atol = 1e-10)
        @test isapprox(py, p0[2]; atol = 1e-10)
        @test isapprox(pz, p0[3]; atol = 1e-10)
        @test isapprox(ee, p0[4]; atol = 1e-10)

        for (i, m) in enumerate(moms)
            @test isapprox(m[5], SophiaJL.AM[ll[i]]; atol = 1e-12)
            @test isapprox(m[4]^2 - (m[1]^2 + m[2]^2 + m[3]^2), m[5]^2; atol = 1e-8)
        end
    end

    @testset "2. Decaimento fraco de 3 corpos com boost (mu+ em alta energia -> MBST=1)" begin
        rng  = MersenneTwister(99)
        m_mu = SophiaJL.AM[4]
        # E >> 20 * m_mu para acionar MBST = 1 e MAT = 1
        p0   = (0.0, 0.0, 50.0, sqrt(50.0^2 + m_mu^2), m_mu)

        ll, moms = decpar(rng, 4, p0, idb_all)
        @test ll == [15, 2, 18] # nue, e+, numb

        @test isapprox(sum(m -> m[1], moms), p0[1]; atol = 1e-8)
        @test isapprox(sum(m -> m[2], moms), p0[2]; atol = 1e-8)
        @test isapprox(sum(m -> m[3], moms), p0[3]; atol = 1e-8)
        @test isapprox(sum(m -> m[4], moms), p0[4]; atol = 1e-8)
    end

    @testset "3. Antipartícula em decpar (LBARP)" begin
        rng   = MersenneTwister(7)
        # Delta++bar (-40) -> pbar (-13) + pi- (8) ou equivalente via LBARP
        m_del = SophiaJL.AM[40]
        p0    = (0.0, 0.0, 0.0, m_del, m_del)

        ll, moms = decpar(rng, -40, p0, idb_all)
        @test ll == [-13, 8] # LBARP(13) = -13, LBARP(7) = 8
        @test isapprox(sum(m -> m[4], moms), m_del; atol = 1e-10)
    end

    @testset "4. decpar_phasespace (equivalente a DECPAR com LA=0)" begin
        rng = MersenneTwister(123)
        ecm = 2.2
        p0  = (0.0, 0.0, 0.0, ecm, ecm)
        ll  = [13, 7, 8, 6] # p + pi+ + pi- + pi0

        moms = decpar_phasespace(rng, p0, ll)
        @test length(moms) == 4
        @test isapprox(sum(m -> m[1], moms), 0.0; atol = 1e-10)
        @test isapprox(sum(m -> m[2], moms), 0.0; atol = 1e-10)
        @test isapprox(sum(m -> m[3], moms), 0.0; atol = 1e-10)
        @test isapprox(sum(m -> m[4], moms), ecm; atol = 1e-10)

        # Massa insuficiente deve lançar ArgumentError
        @test_throws ArgumentError decpar_phasespace(rng, (0.0, 0.0, 0.0, 0.5, 0.5), ll)
    end

    @testset "5. decsib! (cascata completa e conservação de energia/carga/número bariônico)" begin
        rng    = MersenneTwister(2026)
        # stabilize_defaults = false permite que pi0/pi+/mu+ também decaiam em cascata
        st     = EventState(initial(13); stabilize_defaults = false)
        m_delp = SophiaJL.AM[41]
        p_init = (0.2, -0.1, 3.0, sqrt(0.2^2 + 0.1^2 + 3.0^2 + m_delp^2), m_delp)

        push_particle!(st.event, 41, p_init) # DELT+ -> p+pi0 ou n+pi+
        decsib!(rng, st)

        ev = st.event
        # Mãe marcada como decaída (> 10000) e filhas finais estáveis (< 10000)
        @test ev.ids[1] == 10041
        @test length(ev) >= 3

        final_idx = findall(id -> abs(id) < 10000, ev.ids)
        @test !isempty(final_idx)

        px_tot = sum(i -> ev.momenta[i][1], final_idx)
        py_tot = sum(i -> ev.momenta[i][2], final_idx)
        pz_tot = sum(i -> ev.momenta[i][3], final_idx)
        ee_tot = sum(i -> ev.momenta[i][4], final_idx)

        @test isapprox(px_tot, p_init[1]; atol = 1e-8)
        @test isapprox(py_tot, p_init[2]; atol = 1e-8)
        @test isapprox(pz_tot, p_init[3]; atol = 1e-8)
        @test isapprox(ee_tot, p_init[4]; atol = 1e-8)

        q_tot = sum(i -> sign(ev.ids[i]) * SophiaJL.ICHP[abs(ev.ids[i])], final_idx)
        b_tot = sum(i -> sign(ev.ids[i]) * SophiaJL.IBAR[abs(ev.ids[i])], final_idx)
        @test q_tot == SophiaJL.ICHP[41]
        @test b_tot == SophiaJL.IBAR[41]
    end
end