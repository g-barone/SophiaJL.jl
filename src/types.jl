# src/types.jl
# Modelos de tipos da arquitetura Sophia.jl:
# - Hierarquia PhotonField (BlackbodyField, PowerLawField) para despacho múltiplo
# - Registro dinâmico Event (substitui /S_PLIST/ e /S_PLIST1/ de tamanho fixo 2000)
# - ResonanceProps (/RES_PROP/) e EventState (/S_RUN/, IDB, PAR)
# - SimulationConfig (substitui /input/)




# ==============================================================================
# 1. Campo de fótons (despacho múltiplo em sample_eps)
# ==============================================================================


"""
    PhotonField

Tipo abstrato dos modelos de campo de fótons de fundo. Ele é o parâmetro de tipo
de [`SimulationConfig`](@ref), e é por ele que [`SophiaJL.sample_eps`](@ref) escolhe, por
despacho múltiplo, o algoritmo que amostra a energia do fóton.

Implementações disponíveis:

- [`BlackbodyField`](@ref): espectro térmico de corpo negro;
- [`PowerLawField`](@ref): espectro em lei de potência, simples ou quebrada.

No Fortran, o modelo é escolhido por variáveis de `/INPUT/`: `TBB > 0` seleciona o
corpo negro e `TBB <= 0` seleciona a lei de potência. Aqui a escolha é feita pelo
tipo. Para acrescentar um novo modelo, defina um subtipo de `PhotonField` e um
método de `sample_eps` para `SimulationConfig{MeuCampo}`.

# Exemplo

```jldoctest
julia> BlackbodyField(6000.0) isa PhotonField
true

julia> PowerLawField(2.0, 1.0e-2, 1.0e2) isa PhotonField
true
```
"""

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


"""
    reset!(ev::Event) -> Event
    reset!(st::EventState) -> EventState

Esvazia o registro de partículas e zera `nproc`. Para um `EventState`, apenas o
`event` interno é reiniciado: `ideb`, `idb`, `par`, `res_prop` e os demais campos
não são alterados. Retorna o próprio objeto, o que permite encadear chamadas.

# Exemplo

```jldoctest
julia> ev = Event();

julia> push_particle!(ev, 13, (0.0, 0.0, 10.0, 10.04, 0.93827));

julia> length(ev)
1

julia> reset!(ev);

julia> length(ev), ev.nproc
(0, 0)
```
"""

function reset!(ev::Event)
    empty!(ev.ids)
    empty!(ev.parents)
    empty!(ev.momenta)
    ev.nproc = 0
    return ev
end


"""
    push_particle!(ev::Event, id::Int, p::NTuple{5, Float64}, parent::Int = 0) -> Event

Acrescenta uma partícula ao final do registro `ev`.

# Argumentos
- `id`: código da partícula, no mesmo esquema de índices de `NAMP` (`1:49`);
- `p = (px, py, pz, E, massa)`, em GeV;
- `parent`: valor armazenado em `ev.parents`, correspondente a `LLIST1` no Fortran
  (padrão `0`).

A função não atualiza `ev.nproc`, que fica sob controle do chamador. Retorna `ev`.

# Exemplo

```jldoctest
julia> ev = Event();

julia> push_particle!(ev, 13, (0.0, 0.0, 10.0, 10.04, 0.93827));

julia> push_particle!(ev, 7, (0.0, 0.0, 1.0, 1.01, 0.13957), 1);

julia> ev.ids, ev.parents
([13, 7], [0, 1])
```
"""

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


"""
    EventState(res_prop::ResonanceProps; ideb = DEFAULT_IDEB, stabilize_defaults = false)

Estado mutável de uma execução. Reúne o que o Fortran mantinha em blocos `COMMON`
compartilhados (`/S_RUN/`, `IDB`, `PAR` e `Ideb`). Cada instância tem cópias
próprias dos dados que podem mudar, então execuções independentes, inclusive em
threads diferentes, não alteram as tabelas padrão nem umas às outras.

# Campos
- `event::Event`: registro de partículas do evento corrente;
- `ideb::Int`: nível de depuração (`Ideb`); o padrão é `DEFAULT_IDEB`;
- `sqs`, `s`, `q2min`, `xmin`, `zmin`, `kb`, `kt`, `a1`, `a2`: variáveis herdadas de
  `/S_RUN/`. Começam em `0.0` (reais), `0` (inteiros) e `0.5` (`a1` e `a2`). Nenhuma
  rotina portada até agora as lê ou as altera;
- `idb::Vector{Int}`: cópia mutável de `DEFAULT_IDB`, a tabela de ponteiros de
  decaimento;
- `par::Vector{Float64}`: cópia mutável de `DEFAULT_PAR`, os parâmetros do modelo;
- `res_prop::ResonanceProps`: propriedades das ressonâncias do núcleon incidente;
- `icount`, `ic`: campos auxiliares, inicializados em `0` e ainda sem uso.

# Palavras-chave
- `ideb`: valor inicial de `ideb`.
- `stabilize_defaults`: com `true`, torna negativos os ponteiros de `idb` dos índices
  `4:10`, `27` e `32` (μ⁺, μ⁻, π⁰, π⁺, π⁻, K⁺, K⁻, ρ⁰ e ω), o que marca essas partículas
  como estáveis. O padrão `false` preserva o comportamento do Fortran, em que essa
  alteração está comentada.

# Exemplo

```jldoctest
julia> st = EventState(initial(13));

julia> st.ideb, length(st.idb), length(st.par)
(0, 49, 8)

julia> EventState(initial(13); stabilize_defaults = true).idb[6] < 0
true

julia> st.idb[6] > 0   # a tabela padrão não é alterada
true
```
"""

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


"""
    SimulationConfig(l0::Int, e0::Real, field::PhotonField)

Configuração de entrada de uma simulação. Substitui, no que já foi portado, o
`COMMON /INPUT/` do Fortran (`L0`, `E0` e os parâmetros do campo de fótons).

# Campos
- `l0::Int`: núcleon incidente, `13` (próton) ou `14` (nêutron);
- `e0::Float64`: energia do núcleon no referencial do laboratório [GeV];
- `field`: campo de fótons de fundo, um [`BlackbodyField`](@ref) ou um
  [`PowerLawField`](@ref).

O tipo é paramétrico no tipo do campo, `SimulationConfig{F}`, e é essa informação
que [`SophiaJL.sample_eps`](@ref) usa no despacho. Lança `ArgumentError` se `l0` não for
`13` nem `14`, ou se `e0` for menor que a massa do núcleon (`AM[l0]`).

Cobre apenas os dados de entrada usados pelas rotinas já portadas.

# Exemplo

```jldoctest
julia> cfg = SimulationConfig(13, 1.0e8, BlackbodyField(6000.0));

julia> cfg.l0, cfg.e0
(13, 1.0e8)

julia> typeof(cfg.field)
BlackbodyField
```
"""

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