# Rotinas matemáticas, cinemáticas (PHOJET v1.12) e amostradores aleatórios
# portados de `eventgen.f` (`GAUSS`, `PO_ALTRA`, `PO_TRANS`, `PO_XLAM`,
# `PO_RNDGAM`, `PO_RNDBET`).

using Random


# ==============================================================================
# 1. Quadratura de Gauss-Legendre de 16 pontos (GAUSS em eventgen.f)
# ==============================================================================


const _GAUSS_X = (
    0.0950125098, 0.2816035507, 0.4580167776, 0.6178762444,
    0.7554044083, 0.8656312023, 0.9445750230, 0.9894009349,
)

const _GAUSS_W = (
    0.1894506104, 0.1826034150, 0.1691565193, 0.1495959888,
    0.1246289712, 0.0951585116, 0.0622535239, 0.0271524594,
)


"""
    gauss_legendre_16(fun, a::Real, b::Real) -> Float64

Calcula a integral de `fun(x)` em `[a, b]` usando quadratura de
Gauss-Legendre de 16 pontos (8 nós positivos simétricos avaliados em `xm ± dx`,
equivalente à função `GAUSS(FUN, A, B)` de `eventgen.f`).
"""
function gauss_legendre_16(fun, a::Real, b::Real)
    fa = Float64(a)
    fb = Float64(b)
    xm = 0.5 * (fb + fa)
    xr = 0.5 * (fb - fa)
    ss = 0.0

    @inbounds for j in 1:8
        dx = xr * _GAUSS_X[j]
        ss += _GAUSS_W[j] * (fun(xm + dx) + fun(xm - dx))
    end

    return xr * ss
end




# ==============================================================================
# 2. Cinemática relativística e rotações (PO_ALTRA, PO_TRANS, PO_XLAM)
# ==============================================================================


"""
    po_altra(ga, bgx, bgy, bgz, pcx, pcy, pcz, ec) -> (p, px, py, pz, e)

Transformação de Lorentz arbitrária (PHOJET v1.12, `PO_ALTRA`).
`ga` é γ e `(bgx, bgy, bgz)` é γβ; retorna `(p, px, py, pz, e)`.
"""
function po_altra(
    ga::Real,
    bgx::Real,
    bgy::Real,
    bgz::Real,
    pcx::Real,
    pcy::Real,
    pcz::Real,
    ec::Real,
)
    ep = pcx * bgx + pcy * bgy + pcz * bgz
    pe = ep / (ga + 1.0) + ec
    px = pcx + bgx * pe
    py = pcy + bgy * pe
    pz = pcz + bgz * pe
    p  = sqrt(px * px + py * py + pz * pz)
    e  = ga * ec + ep

    return (Float64(p), Float64(px), Float64(py), Float64(pz), Float64(e))
end


"""
    po_trans(xo, yo, zo, cde, sde, cfe, sfe) -> (x, y, z)

Rotação de referencial: (1) ângulo `de` em torno do eixo y, (2) ângulo `fe`
em torno do eixo z (PHOJET v1.12, `PO_TRANS`).
"""
function po_trans(
    xo::Real,
    yo::Real,
    zo::Real,
    cde::Real,
    sde::Real,
    cfe::Real,
    sfe::Real,
)
    x = cde * cfe * xo - sfe * yo + sde * cfe * zo
    y = cde * sfe * xo + cfe * yo + sde * sfe * zo
    z = -sde * xo + cde * zo

    return (Float64(x), Float64(y), Float64(z))
end


"""
    po_xlam(x, y, z) -> Float64

Função auxiliar √|λ(x, y, z)| (função de Källén) para cinemática de
decaimentos de dois e três corpos (PHOJET v1.12, `PO_XLAM`).
"""
function po_xlam(x::Real, y::Real, z::Real)
    yz   = y - z
    xlam = x * x - 2.0 * x * (y + z) + yz * yz

    return sqrt(abs(Float64(xlam)))
end




# ==============================================================================
# 3. Amostradores Gama e Beta (PO_RNDGAM, PO_RNDBET)
# ==============================================================================


"""
    po_rndgam(rng::AbstractRNG, alam::Real, eta::Real) -> Float64
    po_rndgam(alam::Real, eta::Real) -> Float64

Amostra um número aleatório da distribuição Gama
`f(x) ∝ x^(eta - 1) * exp(-alam * x)` (PHOJET v1.12, `PO_RNDGAM`).
Requer `alam > 0` e `eta > 0`.
"""
function po_rndgam(rng::AbstractRNG, alam::Real, eta::Real)
    alam > 0 || throw(ArgumentError("alam deve ser > 0 (recebido $alam)"))
    eta  > 0 || throw(ArgumentError("eta deve ser > 0 (recebido $eta)"))

    f_alam = Float64(alam)
    f_eta  = Float64(eta)
    ncou   = 0
    n      = trunc(Int, f_eta)
    f      = f_eta - n
    y      = 0.0

    if f != 0.0
        while true
            r = rand(rng)
            ncou += 1

            if ncou >= 11
                y = 0.0
                break
            end

            if r < f / (f + 2.71828)
                y = 1.0 - log(rand(rng) + 1.0e-7)
                if rand(rng) <= y^(f - 1.0)
                    break
                end
            else
                yyy = log(rand(rng) + 1.0e-7) / f
                if abs(yyy) > 50.0
                    y = 0.0
                    break
                end
                y = exp(yyy)
                if log(rand(rng) + 1.0e-7) <= -y
                    break
                end
            end
        end
    end

    if n != 0
        z = 1.0
        for _ in 1:n
            z *= rand(rng)
        end
        y -= log(z + 1.0e-7)
    end

    return y / f_alam
end

po_rndgam(alam::Real, eta::Real) = po_rndgam(Random.default_rng(), alam, eta)


"""
    po_rndbet(rng::AbstractRNG, gam::Real, eta::Real) -> Float64
    po_rndbet(gam::Real, eta::Real) -> Float64

Amostra um número aleatório da distribuição Beta em `(0, 1)`
(PHOJET v1.12, `PO_RNDBET`).
Requer `gam > 0` e `eta > 0`.
"""
function po_rndbet(rng::AbstractRNG, gam::Real, eta::Real)
    gam > 0 || throw(ArgumentError("gam deve ser > 0 (recebido $gam)"))
    eta > 0 || throw(ArgumentError("eta deve ser > 0 (recebido $eta)"))

    y = po_rndgam(rng, 1.0, gam)
    z = po_rndgam(rng, 1.0, eta)

    return y / (y + z)
end

po_rndbet(gam::Real, eta::Real) = po_rndbet(Random.default_rng(), gam, eta)