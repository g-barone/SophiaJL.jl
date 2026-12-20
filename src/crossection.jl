# Parametrizações de seções de choque N-γ e inicialização das ressonâncias
# portadas de `eventgen.f` (`INITIAL`, `breitwigner`, `Pl`, `Ef`,
# `singleback`, `twoback`, `crossection`).

const _RES_SIG0_FACTOR = 4.893089117
const _STH_PHOTOPION   = 1.1646


function _build_resonance_props(am2_nuc::Float64, amres, bgamma, width, ratioj, nampres)
    sig0 = ntuple(i -> (_RES_SIG0_FACTOR / am2_nuc) * ratioj[i] * bgamma[i], 9)
    return ResonanceProps(amres, sig0, width, nampres)
end

const RES_PROP_P = _build_resonance_props(AM2[13], AMRESp, BGAMMAp, WIDTHp, RATIOJp, NAMPRESp)
const RES_PROP_N = _build_resonance_props(AM2[14], AMRESn, BGAMMAn, WIDTHn, RATIOJn, NAMPRESn)


"""
    initial(l0::Int) -> ResonanceProps

Equivalente à sub-rotina `INITIAL(L0)` de `eventgen.f`.
Retorna as propriedades pré-computadas das 9 ressonâncias para próton
(`l0 = 13`) ou nêutron (`l0 = 14`).
"""
function initial(l0::Int)
    if l0 == 13
        return RES_PROP_P
    elseif l0 == 14
        return RES_PROP_N
    else
        throw(ArgumentError("l0 inválido em initial: $l0 (esperado 13 para próton ou 14 para nêutron)"))
    end
end




# ==============================================================================
# Funções auxiliares de seção de choque
# ==============================================================================


"""
    breitwigner(sigma_0, gamma, dmm, eps_prime) -> Float64

Seção de choque de Breit-Wigner [μb] de uma ressonância com largura `gamma`
[GeV], massa `dmm` [GeV], seção de choque de pico `sigma_0` [μb] e energia do
fóton `eps_prime` [GeV] no referencial de repouso do núcleon.
"""
function breitwigner(sigma_0::Real, gamma::Real, dmm::Real, eps_prime::Real)
    eps_prime <= 0.0 && return 0.0

    pm    = 0.93827
    s     = pm * pm + 2.0 * pm * Float64(eps_prime)
    gam2s = Float64(gamma)^2 * s

    return Float64(sigma_0) * (s / Float64(eps_prime)^2) * gam2s / ((s - Float64(dmm)^2)^2 + gam2s)
end


"""
    pl(x, xth, xmax, alpha) -> Float64

Função de parametrização em lei de potência com limiar (`Pl` em `eventgen.f`).
"""
function pl(x::Real, xth::Real, xmax::Real, alpha::Real)
    x < xth && return 0.0

    a     = Float64(alpha) * Float64(xmax) / Float64(xth)
    prod1 = ((Float64(x) - Float64(xth)) / (Float64(xmax) - Float64(xth)))^(a - Float64(alpha))
    prod2 = (Float64(x) / Float64(xmax))^(-a)

    return prod1 * prod2
end


"""
    ef(x, th, w) -> Float64

Função rampa linear de limiar (`Ef` em `eventgen.f`): `0` para `x <= th`,
`(x - th)/w` em `(th, th + w)` e `1` para `x >= th + w`.
"""
function ef(x::Real, th::Real, w::Real)
    w > 0.0 || throw(ArgumentError("Largura w deve ser > 0 em ef (recebido $w)"))
    isnan(x) && throw(ArgumentError("Valor NaN passado para ef"))

    wth = Float64(w) + Float64(th)

    if x <= th
        return 0.0
    elseif x < wth
        return (Float64(x) - Float64(th)) / Float64(w)
    else
        return 1.0
    end
end


"""
    singleback(x) -> Float64

Contribuição do canal direto de produção de 1 píon (`singleback`).
"""
singleback(x::Real) = 92.7 * pl(x, 0.152, 0.25, 2.0)


"""
    twoback(x) -> Float64

Contribuição do canal direto de produção de 2 píons (`twoback`).
"""
twoback(x::Real) = 37.7 * pl(x, 0.4, 0.6, 2.0)




# ==============================================================================
# Seção de choque total e parcial N-γ
# ==============================================================================


"""
    crossection(x::Real, ndir::Int, nl0::Int, res_prop::ResonanceProps = initial(nl0)) -> Float64

Calcula a seção de choque da interação N-γ [μb] para energia do fóton
`x = eps_prime` [GeV] no referencial de repouso do núcleon (`nl0 = 13` para
próton, `nl0 = 14` para nêutron).

Valores de `ndir`:
- `3`: total (`res + dir + multidiff + frag2`)
- `0`: `res + dir + diffr + frag2`
- `1`: apenas ressonâncias (`res`)
- `2`: `res + dir`
- `4`: apenas canal direto (`dir`)
- `5`: apenas multipíon (`cs_multi`)
- `6`: `res + dir2`
- `7`: `res + dir1`
- `8`: `res + dir + diffr1`
- `9`: `res + dir + diffr`
- `10`: apenas difrativo (`diffr`)
- `11..19`: seção de choque individual da ressonância `ndir - 10`

Requer `x` finito e não negativo, `nl0` igual a `13` (próton) ou `14`
(nêutron), e `ndir` no intervalo `0:19`. Caso contrário, lança
`ArgumentError`.


# Limites de energia

Para `x > 10 GeV`, os termos de ressonância e canal direto são zero:

- `ndir ≥ 11` (seção de choque individual de ressonância) retorna
  `0.0` quando `x > 10 GeV`;
- os canais `res` (ressonâncias) e `dir` (canal direto) só contribuem
  para `x ≤ 10 GeV`.
"""
function crossection(
    x::Real,
    ndir::Int,
    nl0::Int,
    res_prop::ResonanceProps = initial(nl0),
)
    nl0 in (13, 14) ||
        throw(ArgumentError("nl0 inválido em crossection: $nl0 (esperado 13 ou 14)"))

    fx = Float64(x)
    isfinite(fx) && fx >= 0 || throw(ArgumentError("Energia do fóton x deve ser >= 0 em crossection (recebido $x)"))
    0 <= ndir <= 19 || throw(ArgumentError("ndir inválido em crossection: $ndir (deve estar entre 0 e 19)"))
    pm = AM[nl0]
    s  = pm * pm + 2.0 * pm * fx

    s < _STH_PHOTOPION && return 0.0

    cross_res  = 0.0
    cross_dir  = 0.0
    cross_dir1 = 0.0
    cross_dir2 = 0.0
    sig_n      = 0.0

    if fx <= 10.0
        sig1 = breitwigner(res_prop.sig0[1], res_prop.width[1], res_prop.amres[1], fx) * ef(fx, 0.152, 0.17)
        cross_res = sig1
        if ndir == 11
            sig_n = sig1
        end

        @inbounds for n in 2:9
            sn = breitwigner(res_prop.sig0[n], res_prop.width[n], res_prop.amres[n], fx) * ef(fx, 0.15, 0.38)
            cross_res += sn
            if ndir == 10 + n
                sig_n = sn
            end
        end

        if 0.1 < fx < 0.6
            cross_dir1 = singleback(fx) + 40.0 * exp(-(fx - 0.29)^2 / 0.002) - 15.0 * exp(-(fx - 0.37)^2 / 0.002)
        else
            cross_dir1 = singleback(fx)
        end

        cross_dir2 = twoback(fx)
        cross_dir  = cross_dir1 + cross_dir2
    end

    # Fragmentação 2
    if nl0 == 13
        cross_frag2 = 80.3 * ef(fx, 0.5, 0.1) * (s^(-0.34))
    else
        cross_frag2 = 60.2 * ef(fx, 0.5, 0.1) * (s^(-0.34))
    end

    # Produção de multipíons / Fragmentação 1 / Espalhamento difrativo
    if fx > 0.85
        ss1 = (fx - 0.85) / 0.69
        if nl0 == 13
            ss2 = 29.3 * (s^(-0.34)) + 59.3 * (s^0.095)
        else
            ss2 = 26.4 * (s^(-0.34)) + 59.3 * (s^0.095)
        end

        cs_multidiff = (1.0 - exp(-ss1)) * ss2
        cs_multi     = 0.89 * cs_multidiff
        cross_diffr  = 0.11 * cs_multidiff

        ss1    = ((fx - 0.85)^0.75) / 0.64
        ss2    = 74.1 * (fx^(-0.44)) + 62.0 * (s^0.08)
        cs_tmp = 0.96 * (1.0 - exp(-ss1)) * ss2

        cross_diffr1 = 0.14 * cs_tmp
        cross_diffr2 = 0.013 * cs_tmp

        cs_delta = cross_frag2 - (cross_diffr1 + cross_diffr2 - cross_diffr)
        if cs_delta < 0.0
            cross_frag2 = 0.0
            cs_multi   += cs_delta
        else
            cross_frag2 = cs_delta
        end

        cross_diffr  = cross_diffr1 + cross_diffr2
        cs_multidiff = cs_multi + cross_diffr
    else
        cross_diffr  = 0.0
        cross_diffr1 = 0.0
        cross_diffr2 = 0.0
        cs_multidiff = 0.0
        cs_multi     = 0.0
    end

    if ndir == 3
        return cross_res + cross_dir + cs_multidiff + cross_frag2
    elseif ndir == 0
        return cross_res + cross_dir + cross_diffr + cross_frag2
    elseif ndir == 2
        return cross_res + cross_dir
    elseif ndir == 1
        return cross_res
    elseif ndir == 4
        return cross_dir
    elseif ndir == 5
        return cs_multi
    elseif ndir == 6
        return cross_res + cross_dir2
    elseif ndir == 7
        return cross_res + cross_dir1
    elseif ndir == 8
        return cross_res + cross_dir + cross_diffr1
    elseif ndir == 9
        return cross_res + cross_dir + cross_diffr
    elseif ndir == 10
        return cross_diffr
    elseif 11 <= ndir <= 19
        return sig_n
    else
        throw(ArgumentError("ndir inválido em crossection: $ndir (esperado 0..19)"))
    end
end