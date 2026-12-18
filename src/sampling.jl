# Amostragem da energia do fóton (sample_eps) e da energia no CMF s (sample_s)
# portadas de `sampling.f`
using Random

const _STH_SAMPLING = 1.1646
const _KB_EV_K      = 8.619e-5


# ==============================================================================
# 1. Densidade espectral e funções auxiliares
# ==============================================================================


"""
    photd(eps::Real, tbb::Real) -> Float64

Densidade de fótons de corpo negro à temperatura `tbb` [K] para energia
`eps` [eV], em `# / (cm³ ⋅ eV)` (`PHOTD` de `sampling.f`).
"""
function photd(eps::Real, tbb::Real)
    tbb > 0.0 || return 0.0
    eph = Float64(eps)
    eph <= 0.0 && return 0.0

    ekt   = _KB_EV_K * Float64(tbb)
    ephkt = eph / ekt

    if ephkt > 80.0
        return 0.0
    elseif ephkt < 1.0e-4
        return 1.318e13 * eph * eph / ephkt
    else
        return 1.318e13 * eph * eph / (exp(ephkt) - 1.0)
    end
end


"""
    probint_pl(epsi::Real, epsf::Real, p::Real) -> Float64

Integral analítica ∫_{epsi}^{epsf} eps^(-p) deps (`probint_pl` em `sampling.f`).
"""
function probint_pl(epsi::Real, epsf::Real, p::Real)
    fe1 = Float64(epsi)
    fe2 = Float64(epsf)
    fp  = Float64(p)

    if fp == 1.0
        return log(fe2 / fe1)
    else
        p1 = 1.0 - fp
        return (fe2^p1 - fe1^p1) / p1
    end
end


"""
    functs(s::Real, l0::Int, res_prop::ResonanceProps = initial(l0)) -> Float64

Calcula (s - m_N²) * sig_{Ngamma}(eps_prime) para integração em `sample_s` e `prob_eps*`.
"""
function functs(s::Real, l0::Int, res_prop::ResonanceProps = initial(l0))
    pm     = AM[l0]
    factor = Float64(s) - pm * pm
    factor <= 0.0 && return 0.0

    epsprime = factor / (2.0 * pm)
    sigma_pg = crossection(epsprime, 3, l0, res_prop)

    return factor * sigma_pg
end


"""
    f_epspl(eps::Real, field::PowerLawField) -> Float64

Lei de densidade de energia eps ⋅ n(eps) para campo em lei de potência.
"""
function f_epspl(eps::Real, field::PowerLawField)
    fe   = Float64(eps)
    ampl = field.epsb^(field.alpha2 - field.alpha1)

    return fe < field.epsb ? fe * (fe^(-field.alpha1)) : fe * ampl * (fe^(-field.alpha2))
end


"""
    prob_epskt(eps::Real, cfg::SimulationConfig{BlackbodyField}, res_prop = initial(cfg.l0)) -> Float64

Distribuição de probabilidade (não normalizada) para fóton térmico de energia `eps` [eV].
"""
function prob_epskt(
    eps::Real,
    cfg::SimulationConfig{BlackbodyField},
    res_prop::ResonanceProps = initial(cfg.l0),
)
    feps = Float64(eps)
    deps = photd(feps, cfg.field.tbb)
    deps == 0.0 && return 0.0

    xmp    = AM[cfg.l0]
    e0     = cfg.e0
    gammap = e0 / xmp
    betap  = sqrt(1.0 - 1.0 / (gammap * gammap))

    smin    = _STH_SAMPLING
    smax    = max(smin, xmp * xmp + 2.0 * (feps / 1.0e9) * e0 * (1.0 + betap))
    sintegr = gauss_legendre_16(s -> functs(s, cfg.l0, res_prop), smin, smax)

    return (deps / (feps * feps)) * sintegr / (8.0 * betap * e0 * e0) * 1.0e24
end


"""
    prob_epspl(eps::Real, cfg::SimulationConfig{PowerLawField}, res_prop = initial(cfg.l0)) -> Float64

Distribuição de probabilidade (não normalizada) para fóton em lei de potência de energia `eps` [eV].
"""
function prob_epspl(
    eps::Real,
    cfg::SimulationConfig{PowerLawField},
    res_prop::ResonanceProps = initial(cfg.l0),
)
    feps   = Float64(eps)
    field  = cfg.field
    xmp    = AM[cfg.l0]
    e0     = cfg.e0
    pp     = sqrt(e0 * e0 - xmp * xmp)
    gammap = e0 / xmp
    betap  = sqrt(1.0 - 1.0 / (gammap * gammap))

    ampl = field.epsb^(field.alpha2 - field.alpha1)
    deps = feps < field.epsb ? feps^(-field.alpha1) : ampl * (feps^(-field.alpha2))

    smin    = _STH_SAMPLING
    smax    = max(smin, xmp * xmp + 2.0 * (feps / 1.0e9) * (e0 + pp))
    sintegr = gauss_legendre_16(s -> functs(s, cfg.l0, res_prop), smin, smax)

    return (deps / (feps * feps)) * sintegr / (8.0 * betap * e0 * e0) * 1.0e24
end




# ==============================================================================
# 2. Amostragem de energia do fóton: sample_eps (despacho múltiplo)
# ==============================================================================


"""
    sample_eps(rng::AbstractRNG, cfg::SimulationConfig, res_prop = initial(cfg.l0)) -> Float64
    sample_eps(cfg::SimulationConfig, res_prop = initial(cfg.l0)) -> Float64

Amostra a energia `eps` [eV] do fóton no referencial do laboratório.
Retorna `0.0` caso a energia máxima do campo esteja abaixo do limiar de fotoprodução.
"""
function sample_eps(
    rng::AbstractRNG,
    cfg::SimulationConfig{BlackbodyField},
    res_prop::ResonanceProps = initial(cfg.l0),
)
    xmp = AM[cfg.l0]
    e0  = cfg.e0
    tbb = cfg.field.tbb
    pp  = sqrt(e0 * e0 - xmp * xmp)

    em1 = ((_STH_SAMPLING - xmp * xmp) / (2.0 * (e0 + pp))) * 1.0e9
    em2 = 0.007 * tbb
    em1 >= em2 && return 0.0

    epskt   = _KB_EV_K * tbb
    epspmax = (3.0e-3 * ((e0 * epskt * 1.0e-9)^(-0.97)) + 0.047) / 3.9e2 * tbb
    epspmax = clamp(epspmax, em1, em2)

    cnorm = gauss_legendre_16(e -> prob_epskt(e, cfg, res_prop), em1, em2)
    cnorm <= 0.0 && return 0.0

    facpmax = 1.6
    pmaxc   = prob_epskt(epspmax, cfg, res_prop) / cnorm
    pmax    = max(facpmax * pmaxc, 1.0e-30)

    while true
        eps  = em1 + rand(rng) * (em2 - em1)
        peps = prob_epskt(eps, cfg, res_prop) / cnorm

        if rand(rng) * pmax <= peps
            if pmax < peps
                facpmax += 0.1
                pmax     = facpmax * peps
                continue
            end
            return eps
        end
    end
end


function _invert_powerlaw(r::Float64, lo::Float64, hi::Float64, alpha::Float64)
    if alpha == 1.0
        return lo * exp(r * log(hi / lo))
    else
        beta = 1.0 - alpha
        return (r * (hi^beta) - (r - 1.0) * (lo^beta))^(1.0 / beta)
    end
end


function sample_eps(
    rng::AbstractRNG,
    cfg::SimulationConfig{PowerLawField},
    res_prop::ResonanceProps = initial(cfg.l0),
)
    field = cfg.field
    xmp   = AM[cfg.l0]
    e0    = cfg.e0
    pp    = sqrt(e0 * e0 - xmp * xmp)

    epsth = ((_STH_SAMPLING - xmp * xmp) / (2.0 * (e0 + pp))) * 1.0e9
    em1   = max(field.epsmin, epsth)
    em2   = field.epsmax
    em1 >= em2 && return 0.0

    eb      = field.epsb
    alpha1  = field.alpha1
    alpha2  = field.alpha2
    alpha12 = alpha2 - alpha1
    epsxx   = (126.0 / e0) * 1.0e9

    r1 = rand(rng)
    rn = rand(rng)

    # Constrói os subintervalos contínuos (lo, hi, alpha, ampl) e escolhe por peso analítico
    if alpha12 == 0.0 || em1 >= eb
        if epsxx >= em2
            return _invert_powerlaw(r1, em1, em2, alpha2)
        elseif epsxx <= em1
            return _invert_powerlaw(r1, em1, em2, alpha2 + 2.0)
        else
            p1 = probint_pl(em1, epsxx, alpha2)
            p2 = (epsxx * epsxx) * probint_pl(epsxx, em2, alpha2 + 2.0)
            if rn < p1 / (p1 + p2)
                return _invert_powerlaw(r1, em1, epsxx, alpha2)
            else
                return _invert_powerlaw(r1, epsxx, em2, alpha2 + 2.0)
            end
        end
    else
        # Lei de potência quebrada com em1 < eb < em2
        a_eb = eb^alpha12
        if em1 < epsxx < eb
            a2, a3 = epsxx * epsxx, (epsxx * epsxx) * a_eb
            segs   = ((em1, epsxx, alpha1, 1.0), (epsxx, eb, alpha1 + 2.0, a2), (eb, em2, alpha2 + 2.0, a3))
        elseif eb <= epsxx < em2
            a3   = a_eb * epsxx * epsxx
            segs = ((em1, eb, alpha1, 1.0), (eb, epsxx, alpha2, a_eb), (epsxx, em2, alpha2 + 2.0, a3))
        elseif epsxx >= em2
            segs = ((em1, eb, alpha1, 1.0), (eb, em2, alpha2, a_eb))
        else # epsxx <= em1
            segs = ((em1, eb, alpha1 + 2.0, 1.0), (eb, em2, alpha2 + 2.0, a_eb))
        end

        weights = map(s -> s[4] * probint_pl(s[1], s[2], s[3]), segs)
        target  = rn * sum(weights)
        acc     = 0.0

        for i in eachindex(segs)
            acc += weights[i]
            if target <= acc || i == length(segs)
                lo, hi, ax, _ = segs[i]
                return _invert_powerlaw(r1, lo, hi, ax)
            end
        end
    end
end

sample_eps(cfg::SimulationConfig, res_prop::ResonanceProps = initial(cfg.l0)) =
    sample_eps(Random.default_rng(), cfg, res_prop)




# ==============================================================================
# 3. Amostragem de s no centro de momento: sample_s
# ==============================================================================


"""
    sample_s(rng::AbstractRNG, cfg::SimulationConfig, eps::Real, res_prop = initial(cfg.l0)) -> Float64
    sample_s(cfg::SimulationConfig, eps::Real, res_prop = initial(cfg.l0)) -> Float64

Amostra `s` [GeV²] segundo `p(s) ∝ (s - m_N²) * sig_{Ngamma}(s)`, dado o fóton de
energia `eps` [GeV] no referencial do laboratório (`sample_s` em `sampling.f`).
"""
function sample_s(
    rng::AbstractRNG,
    cfg::SimulationConfig,
    eps::Real,
    res_prop::ResonanceProps = initial(cfg.l0),
)
    xmp = AM[cfg.l0]
    e0  = cfg.e0
    pp  = sqrt(e0 * e0 - xmp * xmp)

    smin = _STH_SAMPLING
    smax = max(smin, xmp * xmp + 2.0 * Float64(eps) * (e0 + pp))

    if (smax - smin) <= 1.0e-8
        return smin + rand(rng) * 1.0e-6
    end

    s0       = 10.0
    s_hi     = min(smax, s0)
    sintegr1 = gauss_legendre_16(s -> functs(s, cfg.l0, res_prop), smin, s_hi)

    use_rejection = true
    if smax > s0
        sintegr2 = gauss_legendre_16(s -> functs(s, cfg.l0, res_prop), s0, smax)
        tot      = sintegr1 + sintegr2
        if tot > 0.0 && rand(rng) > (sintegr1 / tot)
            use_rejection = false
        end
    end

    if use_rejection
        pmax = 1300.0
        while true
            s  = smin + rand(rng) * (s_hi - smin)
            ps = functs(s, cfg.l0, res_prop)
            if rand(rng) * pmax <= ps
                return s
            end
        end
    else
        r4    = rand(rng)
        beta  = 2.04
        betai = 1.0 / beta
        term1 = r4 * (smax^beta)
        term2 = (r4 - 1.0) * (s0^beta)
        return (term1 - term2)^betai
    end
end

sample_s(cfg::SimulationConfig, eps::Real, res_prop::ResonanceProps = initial(cfg.l0)) =
    sample_s(Random.default_rng(), cfg, eps, res_prop)