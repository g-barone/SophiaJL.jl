# src/decays.jl
# Cascata de decaimentos de partículas instáveis (DECSIB e DECPAR),
# adaptada do SIBYLL 1.7 em `eventgen.f` para o registro dinâmico `Event`.

using Random

const _FACN = (2.0, 5.0, 15.0, 60.0, 250.0, 1500.0, 12000.0, 120000.0) # ND = 3..10


"""
    _pawt(a::Float64, b::Float64, c::Float64) -> Float64

Momento no centro de massa para decaimento em dois corpos `a -> b + c`.
"""
@inline function _pawt(a::Float64, b::Float64, c::Float64)
    val = (a * a - (b + c)^2) * (a * a - (b - c)^2)
    return sqrt(max(0.0, val)) / (2.0 * a)
end


# Núcleo compartilhado de espaço de fase + elemento de matriz fraco (DECPAR)
function _decpar_core(
    rng::AbstractRNG,
    p0::NTuple{5, Float64},
    nd::Int,
    ll::Vector{Int},
    mat::Int,
    mbst::Int,
)
    p  = zeros(Float64, nd, 5)
    pv = zeros(Float64, nd, 5)
    ps = 0.0

    @inbounds for j in 1:nd
        mj       = AM[abs(ll[j])]
        p[j, 5]  = mj
        pv[j, 5] = mj
        ps      += mj
    end

    if mbst == 1
        pv[1, 4] = p0[5]
    else
        @inbounds for k in 1:4
            pv[1, k] = p0[k]
        end
    end
    pv[1, 5] = p0[5]

    if nd == 1
        @inbounds for k in 1:4
            p[1, k] = p0[k]
        end
        return [(p[1, 1], p[1, 2], p[1, 3], p[1, 4], p[1, 5])]
    end

    pv[1, 5] >= ps - 1.0e-9 ||
        throw(ArgumentError("Massa mãe ($(pv[1, 5]) GeV) menor que soma das massas filhas ($ps GeV)"))

    # Peso máximo para decaimento em ND >= 3 corpos
    wwtmax = 1.0
    if nd >= 3
        wwtmax = 1.0 / _FACN[nd - 2]
        pmax   = pv[1, 5] - ps + p[nd, 5]
        pmin   = 0.0

        @inbounds for il in (nd - 1):-1:1
            pmax   += p[il, 5]
            pmin   += p[il + 1, 5]
            wwtmax *= _pawt(pmax, pmin, p[il, 5])
        end
    end

    rord = zeros(Float64, nd)
    ue   = zeros(Float64, 3)
    be   = zeros(Float64, 3)

    while true
        # 1. Geração das massas intermediárias (ND >= 3)
        if nd >= 3
            rord[1] = 1.0
            @inbounds for il1 in 2:(nd - 1)
                rsav = rand(rng)
                pos  = il1
                for il2 in (il1 - 1):-1:1
                    if rsav <= rord[il2]
                        break
                    end
                    rord[il2 + 1] = rord[il2]
                    pos           = il2
                end
                rord[pos] = rsav
            end
            rord[nd] = 0.0

            wt     = 1.0
            excess = pv[1, 5] - ps
            @inbounds for il in (nd - 1):-1:1
                pv[il, 5] = pv[il + 1, 5] + p[il, 5] + (rord[il] - rord[il + 1]) * excess
                wt       *= _pawt(pv[il, 5], pv[il + 1, 5], p[il, 5])
            end

            if wt < rand(rng) * wwtmax
                continue
            end
        end

        # 2. Decaimentos sequenciais de dois corpos no respectivo CM
        @inbounds for il in 1:(nd - 1)
            pa    = _pawt(pv[il, 5], pv[il + 1, 5], p[il, 5])
            ue3   = 2.0 * rand(rng) - 1.0
            phi   = 2.0 * pi * rand(rng)
            ut    = sqrt(max(0.0, 1.0 - ue3 * ue3))
            ue[1] = ut * cos(phi)
            ue[2] = ut * sin(phi)
            ue[3] = ue3

            for j in 1:3
                p[il, j]      =  pa * ue[j]
                pv[il + 1, j] = -pa * ue[j]
            end

            p[il, 4]      = sqrt(pa * pa + p[il, 5]^2)
            pv[il + 1, 4] = sqrt(pa * pa + pv[il + 1, 5]^2)
        end

        # 3. Boosts de Lorentz para o referencial de PV[1]
        @inbounds for j in 1:4
            p[nd, j] = pv[nd, j]
        end

        @inbounds for il in (nd - 1):-1:1
            for j in 1:3
                be[j] = pv[il, j] / pv[il, 4]
            end
            ga = pv[il, 4] / pv[il, 5]

            for i in il:nd
                bep = be[1] * p[i, 1] + be[2] * p[i, 2] + be[3] * p[i, 3]
                fac = ga * (ga * bep / (1.0 + ga) + p[i, 4])
                for j in 1:3
                    p[i, j] += fac * be[j]
                end
                p[i, 4] = ga * (p[i, 4] + bep)
            end
        end

        # 4. Elemento de matriz para decaimentos fracos (MAT == 1)
        if mat == 1
            f1 = p[2, 4] * p[3, 4] - p[2, 1] * p[3, 1] - p[2, 2] * p[3, 2] - p[2, 3] * p[3, 3]
            if mbst == 1
                wt_weak = p0[5] * p[1, 4] * f1
            else
                wt_weak = f1 * (p[1, 4] * p0[4] - p[1, 1] * p0[1] - p[1, 2] * p0[2] - p[1, 3] * p0[3])
            end

            wtmax = (p0[5]^4) / 16.0
            if wt_weak < rand(rng) * wtmax
                continue
            end
        end

        break
    end

    # 5. Boost final para partícula mãe ultrarelativística (MBST == 1)
    if mbst == 1
        @inbounds for j in 1:3
            be[j] = p0[j] / p0[4]
        end
        ga = p0[4] / p0[5]

        @inbounds for i in 1:nd
            bep = be[1] * p[i, 1] + be[2] * p[i, 2] + be[3] * p[i, 3]
            fac = ga * (ga * bep / (1.0 + ga) + p[i, 4])
            for j in 1:3
                p[i, j] += fac * be[j]
            end
            p[i, 4] = ga * (p[i, 4] + bep)
        end
    end

    return [(p[i, 1], p[i, 2], p[i, 3], p[i, 4], p[i, 5]) for i in 1:nd]
end


"""
    decpar(rng::AbstractRNG, la::Int, p0::NTuple{5, Float64}, idb::AbstractVector{Int}) -> (ll::Vector{Int}, momenta::Vector{NTuple{5, Float64}})
    decpar(la::Int, p0::NTuple{5, Float64}, idb::AbstractVector{Int})

Gera um decaimento da partícula `la` (código SIBYLL ±1..49) com 5-momento `p0`.
Retorna os códigos das partículas filhas e seus 5-momentos; retorna vetores
vazios se `idb[abs(la)] <= 0`.
"""
function decpar(
    rng::AbstractRNG,
    la::Int,
    p0::NTuple{5, Float64},
    idb::AbstractVector{Int},
)
    l = abs(la)
    1 <= l <= 49 || throw(ArgumentError("Código de partícula inválido em decpar: $la"))

    idc = idb[l] - 1
    if idc + 1 <= 0
        return (Int[], NTuple{5, Float64}[])
    end

    rbr = rand(rng)
    while true
        idc += 1
        if rbr <= CBR[idc] || CBR[idc] >= 1.0
            break
        end
    end

    kd   = 6 * (idc - 1) + 1
    nd   = KDEC[kd]
    mat  = KDEC[kd + 1]
    mbst = (mat > 0 && p0[4] > 20.0 * p0[5]) ? 1 : 0
    ll   = Int[KDEC[kd + 1 + j] for j in 1:nd]

    momenta = _decpar_core(rng, p0, nd, ll, mat, mbst)

    # Mapeamento de antipartículas (conforme DECPAR em eventgen.f)
    if nd > 1 && la < 0 && l > 18
        @inbounds for j in 1:nd
            ll[j] = LBARP[ll[j]]
        end
    end

    return (ll, momenta)
end

decpar(la::Int, p0::NTuple{5, Float64}, idb::AbstractVector{Int}) =
    decpar(Random.default_rng(), la, p0, idb)


"""
    decpar_phasespace(rng::AbstractRNG, p0::NTuple{5, Float64}, ll::AbstractVector{Int}) -> Vector{NTuple{5, Float64}}
    decpar_phasespace(p0::NTuple{5, Float64}, ll::AbstractVector{Int})

Gera um decaimento isotrópico em espaço de fase do 5-momento `p0` nas partículas
listadas em `ll` (equivalente a `DECPAR(0, P0, ND, LL, P)` usado em `gamma_h`).
"""
function decpar_phasespace(
    rng::AbstractRNG,
    p0::NTuple{5, Float64},
    ll::AbstractVector{Int},
)
    nd = length(ll)
    1 <= nd <= 10 || throw(ArgumentError("Número de partículas deve estar em 1..10 (recebido $nd)"))
    return _decpar_core(rng, p0, nd, collect(Int, ll), 0, 0)
end

decpar_phasespace(p0::NTuple{5, Float64}, ll::AbstractVector{Int}) =
    decpar_phasespace(Random.default_rng(), p0, ll)


"""
    decsib!(rng::AbstractRNG, st::EventState) -> EventState
    decsib!(st::EventState) -> EventState

Executa a cascata de decaimentos de todas as partículas instáveis em `st.event`
segundo `st.idb` (equivalente a `DECSIB` em `eventgen.f`). Partículas decaídas
recebem código deslocado em `±10000` e suas filhas são anexadas com o índice da
partícula mãe em `st.event.parents`.
"""
function decsib!(rng::AbstractRNG, st::EventState)
    ev  = st.event
    idb = st.idb
    fill!(ev.parents, 0)

    nn = 1
    while nn <= length(ev.ids)
        l  = ev.ids[nn]
        al = abs(l)

        if 1 <= al <= 49 && idb[al] > 0
            ll, momenta = decpar(rng, l, ev.momenta[nn], idb)
            if !isempty(ll)
                ev.ids[nn] = l >= 0 ? l + 10000 : l - 10000
                @inbounds for j in eachindex(ll)
                    push_particle!(ev, ll[j], momenta[j], nn)
                end
            end
        end

        nn += 1
    end

    return st
end

decsib!(st::EventState) = decsib!(Random.default_rng(), st)