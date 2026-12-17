# test/test_types.jl
using SophiaJL
using Test

# Importa tipos, funções e constantes do módulo SophiaJL
using SophiaJL: PhotonField, BlackbodyField, PowerLawField,
                Event, push_particle!, reset!,
                ResonanceProps, EventState, SimulationConfig,
                AM, AMRESp, WIDTHp, NAMPRESp, DEFAULT_IDEB, DEFAULT_IDB, DEFAULT_PAR

@testset "Validação de types.jl" begin

    @testset "1. BlackbodyField" begin
        bb = BlackbodyField(2.725)
        @test bb isa PhotonField
        @test bb.tbb == 2.725
        @test_throws ArgumentError BlackbodyField(0.0)
        @test_throws ArgumentError BlackbodyField(-10.0)
    end

    @testset "2. PowerLawField" begin
        # Lei de potência simples (3 argumentos)
        pl_simple = PowerLawField(2.0, 1e-3, 1e2)
        @test pl_simple isa PhotonField
        @test pl_simple.alpha1 == 2.0
        @test pl_simple.alpha2 == 2.0
        @test pl_simple.epsb == 1e-3 / 100.0

        # Lei de potência quebrada (5 argumentos)
        pl_broken = PowerLawField(1.0, 2.5, 1.0, 1e-3, 1e2)
        @test pl_broken.alpha1 == 1.0
        @test pl_broken.alpha2 == 2.5
        @test pl_broken.epsb == 1.0

        # Limites inválidos de índices espectrais
        @test_throws ArgumentError PowerLawField(-0.1, 1e-3, 1e2)
        @test_throws ArgumentError PowerLawField(3.1, 1e-3, 1e2)
        @test_throws ArgumentError PowerLawField(1.0, 3.5, 1.0, 1e-3, 1e2)

        # Limites inválidos de energia
        @test_throws ArgumentError PowerLawField(2.0, 0.0, 1e2)
        @test_throws ArgumentError PowerLawField(2.0, 1e2, 1e-3)
        @test_throws ArgumentError PowerLawField(2.0, 1.0, 1.0)

        # Quebra fora do intervalo quando alpha1 != alpha2
        @test_throws ArgumentError PowerLawField(1.0, 2.0, 1e-4, 1e-3, 1e2)
        @test_throws ArgumentError PowerLawField(1.0, 2.0, 1e3, 1e-3, 1e2)
        @test_throws ArgumentError PowerLawField(1.0, 2.0, 1e-3, 1e-3, 1e2)
        @test_throws ArgumentError PowerLawField(1.0, 2.0, 0.0, 1e-3, 1e2)
    end

    @testset "3. Event dinâmico" begin
        ev = Event()
        @test length(ev) == 0
        p1 = (0.1, 0.2, 0.3, 0.5, AM[7])
        push_particle!(ev, 7, p1)
        @test length(ev) == 1
        @test ev.ids[1] == 7
        @test ev.parents[1] == 0
        @test ev.momenta[1] == p1

        # Cresce além do teto antigo de 2000 partículas sem erro
        for _ in 1:2050
            push_particle!(ev, 1, (0.0, 0.0, 0.1, 0.1, 0.0), 1)
        end
        @test length(ev) == 2051
        ev.nproc = 12
        reset!(ev)
        @test length(ev) == 0
        @test ev.nproc == 0
    end

    @testset "4. EventState e isolamento de estado" begin
        dummy_res = ResonanceProps(
            AMRESp,
            ntuple(_ -> 100.0, 9),
            WIDTHp,
            NAMPRESp,
        )
        st_def = EventState(dummy_res)
        @test st_def.ideb == DEFAULT_IDEB
        @test st_def.idb == collect(DEFAULT_IDB)

        st_stable = EventState(dummy_res; stabilize_defaults = true)
        @test st_stable.ideb == DEFAULT_IDEB
        
        for idx in (4, 5, 6, 7, 8, 9, 10, 27, 32)
            @test st_stable.idb[idx] == -abs(DEFAULT_IDB[idx])
        end

        st_raw = EventState(dummy_res; stabilize_defaults = false)
        @test st_raw.idb == collect(DEFAULT_IDB)

        # Mutação de par[2] não deve afetar DEFAULT_PAR nem outra instância
        st_def.par[2] = 0.18
        @test st_raw.par[2] == DEFAULT_PAR[2]
        @test DEFAULT_PAR[2] == 0.25

        push_particle!(st_def.event, 13, (0.0, 0.0, 10.0, 10.04, AM[13]))
        reset!(st_def)
        @test length(st_def.event) == 0
    end

    @testset "5. SimulationConfig" begin
        bb = BlackbodyField(2.725)
        cfg_p = SimulationConfig(13, 1.0e7, bb)
        cfg_n = SimulationConfig(14, AM[14], bb)
        @test cfg_p.l0 == 13
        @test cfg_n.e0 == AM[14]

        # Código de partícula inválido (ex.: fóton ou elétron)
        @test_throws ArgumentError SimulationConfig(1, 1.0e7, bb)
        # Energia abaixo da massa de repouso do próton
        @test_throws ArgumentError SimulationConfig(13, 0.5, bb)
    end

end