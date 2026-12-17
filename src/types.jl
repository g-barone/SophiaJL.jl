# src/types.jl
# Modelos de tipos da arquitetura Sophia.jl:
# - Hierarquia PhotonField (BlackbodyField, PowerLawField) para despacho múltiplo
# - Registro dinâmico Event (substitui /S_PLIST/ e /S_PLIST1/ de tamanho fixo 2000)
# - ResonanceProps (/RES_PROP/) e EventState (/S_RUN/, IDB, PAR)
# - SimulationConfig (substitui /input/)




# ==============================================================================
# 1. Campo de fótons (despacho múltiplo em sample_eps)
# ==============================================================================


abstract type PhotonField end


"""
    BlackbodyField(tbb)

Espectro térmico de corpo negro com temperatura `tbb` [K].
"""
struct BlackbodyField <: PhotonField
    tbb::Float64

    function BlackbodyField(tbb::Real)
        tbb > 0 || throw(ArgumentError("Temperatura tbb deve ser > 0 K (recebido $tbb)"))
        return new(Float64(tbb))
    end
end


"""
    PowerLawField(alpha1, alpha2, epsb, epsmin, epsmax)
    PowerLawField(alpha, epsmin, epsmax)

Espectro em lei de potência quebrada `n(ε) ∝ ε^(-alpha1)` para `ε < epsb` e
`ε^(-alpha2)` para `ε ≥ epsb`, no intervalo `[epsmin, epsmax]` [eV].
O construtor de 3 argumentos cria uma lei de potência simples (`alpha1 == alpha2`).
"""
struct PowerLawField <: PhotonField
    alpha1::Float64
    alpha2::Float64
    epsb::Float64
    epsmin::Float64
    epsmax::Float64

    function PowerLawField(
        alpha1::Real,
        alpha2::Real,
        epsb::Real,
        epsmin::Real,
        epsmax::Real,
    )
        (0.0 <= alpha1 <= 3.0 && 0.0 <= alpha2 <= 3.0) ||
            throw(ArgumentError("Índices espectrais alpha1 e alpha2 devem estar em [0, 3]"))
        0.0 < epsmin < epsmax ||
            throw(ArgumentError("Requer 0 < epsmin < epsmax (recebido epsmin=$epsmin, epsmax=$epsmax)"))
        epsb > 0.0 ||
            throw(ArgumentError("epsb deve ser > 0 (recebido $epsb)"))
        if alpha1 != alpha2 && !(epsmin < epsb < epsmax)
            throw(ArgumentError("Para lei de potência quebrada (alpha1 != alpha2), requer epsmin < epsb < epsmax"))
        end
        return new(
            Float64(alpha1),
            Float64(alpha2),
            Float64(epsb),
            Float64(epsmin),
            Float64(epsmax),
        )
    end
end


PowerLawField(alpha::Real, epsmin::Real, epsmax::Real) =
    PowerLawField(alpha, alpha, Float64(epsmin) / 100.0, epsmin, epsmax)




# ==============================================================================
# 2. Propriedades ativas das 9 ressonâncias (/RES_PROP/)
# ==============================================================================


"""
    ResonanceProps

Equivalente ao `COMMON /RES_PROP/` (`AMRES`, `SIG0`, `WIDTH`, `NAMPRES`).
Armazena as propriedades das 9 ressonâncias para o núcleon incidente ativo
(`L0 = 13` para próton ou `L0 = 14` para nêutron). O campo `sig0` é derivado de
`/RES_PROPp/` ou `/RES_PROPn/` (em `data.jl`) via `INITIAL(L0)`:
`sig0[i] = (4.893089117 / AM2[l0]) * ratioj[i] * bgamma[i]`.
"""
struct ResonanceProps
    amres::NTuple{9, Float64}
    sig0::NTuple{9, Float64}
    width::NTuple{9, Float64}
    nampres::NTuple{9, String}
end




# ==============================================================================
# 3. Registro dinâmico de evento (/S_PLIST/ e /S_PLIST1/)
# ==============================================================================


"""
    Event

Registro dinâmico de partículas produzidas em uma interação (substitui os
arrays fixos `P(2000, 5)`, `LLIST(2000)` e `LLIST1(2000)` do Fortran).
Cada entrada de `momenta` armazena `(px, py, pz, E, massa)` em GeV.
"""
mutable struct Event
    ids::Vector{Int}
    parents::Vector{Int}
    momenta::Vector{NTuple{5, Float64}}
    nproc::Int
end


function Event(; sizehint_n::Int = 32)
    ids = Int[]
    parents = Int[]
    momenta = NTuple{5, Float64}[]
    sizehint!(ids, sizehint_n)
    sizehint!(parents, sizehint_n)
    sizehint!(momenta, sizehint_n)
    return Event(ids, parents, momenta, 0)
end


Base.length(ev::Event) = length(ev.ids)


function reset!(ev::Event)
    empty!(ev.ids)
    empty!(ev.parents)
    empty!(ev.momenta)
    ev.nproc = 0
    return ev
end


function push_particle!(
    ev::Event,
    id::Int,
    p::NTuple{5, Float64},
    parent::Int = 0,
)
    push!(ev.ids, id)
    push!(ev.parents, parent)
    push!(ev.momenta, p)
    return ev
end




# ==============================================================================
# 4. Estado mutável de execução (/S_RUN/, IDB, PAR, Ideb)
# ==============================================================================


mutable struct EventState
    event::Event
    ideb::Int

    # /S_RUN/
    sqs::Float64
    s::Float64
    q2min::Float64
    xmin::Float64
    zmin::Float64
    kb::Int
    kt::Int
    a1::Float64
    a2::Float64

    # Cópias mutáveis de tabelas/parâmetros por instância (thread-safe)
    idb::Vector{Int}
    par::Vector{Float64}
    res_prop::ResonanceProps
    icount::Int
    ic::Int
end


function EventState(
    res_prop::ResonanceProps;
    ideb::Int = DEFAULT_IDEB,
    stabilize_defaults::Bool = false, #False para preservar comportamento padrão do Fortran (Nativamente comentado no Sophia 2.0)
)
    idb = collect(DEFAULT_IDB)
    if stabilize_defaults
        for idx in (4, 5, 6, 7, 8, 9, 10, 27, 32)
            idb[idx] = -abs(idb[idx])
        end
    end

    return EventState(
        Event(),
        ideb,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0,
        0,
        0.5,
        0.5,
        idb,
        collect(DEFAULT_PAR),
        res_prop,
        0,
        0,
    )
end


reset!(st::EventState) = (reset!(st.event); st)




# ==============================================================================
# 5. Configuração da simulação (/input/)
# ==============================================================================


struct SimulationConfig{F <: PhotonField}
    l0::Int          # 13 = próton, 14 = nêutron
    e0::Float64      # energia do núcleon incidente no lab [GeV]
    field::F

    function SimulationConfig(l0::Int, e0::Real, field::F) where {F <: PhotonField}
        l0 in (13, 14) ||
            throw(ArgumentError("l0 deve ser 13 (próton) ou 14 (nêutron)"))
        e0 >= AM[l0] ||
            throw(ArgumentError("Energia e0 ($e0 GeV) abaixo da massa do núcleon ($(AM[l0]) GeV)"))
        return new{F}(l0, Float64(e0), field)
    end
end