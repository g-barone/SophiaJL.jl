# Conversão de BLOCK DATA DATDEC para constantes
# Nota: índices 0-based do Fortran (NAMP(0:49), NAMPRES*(0:9)) foram ajustados
# para 1:49 e 1:9 (o índice 0 original era apenas uma string em branco).


# Flag padrão de verbosidade/debug do /S\_PLIST/ 
const DEFAULT_IDEB = 0

# ==============================================================================
# 1. Propriedades das 49 partículas (/S_MASS1/, /S_CHP/, /S_CNAM/, /RES_FLAG/)
# ==============================================================================


# Label de cada partícula
const NAMP = (
    "gam", "e+", "e-", "mu+", "mu-", "pi0", "pi+", "pi-", "k+", "k-",
    "k0l", "k0s", "p", "n", "nue", "nueb", "num", "numb", "pbar", "nbar",
    "k0", "k0b", "eta", "etap", "rho+", "rho-", "rho0", "k*+", "k*-", "k*0",
    "k*0b", "omeg", "phi", "SIG+", "SIG0", "SIG-", "XI0", "XI-", "LAM", "DELT++",
    "DELT+", "DELT0", "DELT-", "SIG*+", "SIG*0", "SIG*-", "XI*0", "XI*-", "OME*-",
)


# Massa de cada partícula (em GeV)
const AM = (
    0.0, 0.511e-3, 0.511e-3, 0.10566, 0.10566, 0.13497, 0.13957, 0.13957, 0.49365, 0.49365,
    0.49767, 0.49767, 0.93827, 0.93957, 0.0, 0.0, 0.0, 0.0, 0.93827, 0.93957,
    0.49767, 0.49767, 0.54880, 0.95750, 0.76830, 0.76830, 0.76860, 0.89183, 0.89183, 0.89610,
    0.89610, 0.78195, 1.01941, 1.18937, 1.19255, 1.19743, 1.31490, 1.32132, 1.11563, 1.23100,
    1.23500, 1.23400, 1.23300, 1.38280, 1.38370, 1.38720, 1.53180, 1.53500, 1.67243,
)


# Massa ao quadrado de cada partícula (em GeV²)
const AM2 = (
    0.0, 2.61121e-07, 2.61121e-07, 0.011164, 0.011164, 0.018217, 0.019480, 0.019480, 0.243690, 0.243690,
    0.247675, 0.247675, 0.880351, 0.882792, 0.0, 0.0, 0.0, 0.0, 0.880351, 0.882792,
    0.247675, 0.247675, 0.301181, 0.916806, 0.590285, 0.590285, 0.590746, 0.795361, 0.795361, 0.802995,
    0.802995, 0.611446, 1.039197, 1.414601, 1.422176, 1.433839, 1.728962, 1.745887, 1.244630, 1.515361,
    1.525225, 1.522765, 1.520289, 1.912136, 1.914626, 1.924324, 2.346411, 2.356225, 2.797022,
)


# Carga elétrica de cada partícula (em unidades da carga elementar e = -1, 0, +1, +2 no caso do DELT++)
const ICHP = (
    0, 1, -1, 1, -1, 0, 1, -1, 1, -1,
    0, 0, 1, 0, 0, 0, 0, 0, -1, 0,
    0, 0, 0, 0, 1, -1, 0, 1, -1, 0,
    0, 0, 0, 1, 0, -1, 0, -1, 0, 2,
    1, 0, -1, 1, 0, -1, 0, -1, -1,
)


# Número de estranheza (strangeness) de cada partícula (= -1, +1, +2, +3, ou 10 no caso de estados misturados de K0 e K0b)
const ISTR = (
    0, 0, 0, 0, 0, 0, 0, 0, -1, 1,
    10, 10, 0, 0, 0, 0, 0, 0, 0, 0,
    -1, 1, 0, 0, 0, 0, 0, -1, 1, -1,
    1, 0, 0, 1, 1, 1, 2, 2, 1, 0,
    0, 0, 0, 1, 1, 1, 2, 2, 3,
)


# Número bariônico (baryon number) de cada partícula (= -1, 0, +1)
const IBAR = (
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 1, 1, 0, 0, 0, 0, -1, -1,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1, 1, 1, 1, 1,
)


# Tempo de vida médio de cada partícula (em segundos) (preenchido apenas para partículas instáveis mu+-, pi0, pi+- e K+-; partículas estáveis têm tempo de vida = 0)
const S_LIFE = Tuple(vcat(
    collect(Float64, (0.0, 0.0, 0.0, 2.197e-6, 2.197e-6, 8.4e-17, 2.6033e-8, 2.6033e-8, 1.2371e-8, 1.2371e-8)),
    zeros(Float64, 39),
))


# Flag booleana que indica ressonâncias (true para partículas largas/ressonância como rho, delta, phi, e omega)
const FRES = Tuple(vcat(
    fill(false, 24),
    fill(true, 3),
    fill(false, 4),
    fill(true, 2),
    fill(false, 6),
    fill(true, 4),
    fill(false, 5),
    fill(true, 1),
))


# Massa limiar (mínima, em GeV) aceita para as partículas marcadas em FRES quando PROC_TWOPART reduz a massa da ressonância
const XLIMRES = Tuple(vcat(
    zeros(Float64, 24),
    collect(Float64, (0.275, 0.275, 0.28)),
    zeros(Float64, 4),
    collect(Float64, (0.41, 0.9954)),
    zeros(Float64, 6),
    collect(Float64, (1.078, 1.08, 1.078, 1.08)),
    zeros(Float64, 5),
    ones(Float64, 1),
))




# ==============================================================================
# 2. Tabelas de decaimento SIBYLL (/S_CSYDEC/)
# ==============================================================================
# Controlam como partículas instáveis decaem em cascata na rotina DECSIB/DECPAR


# Índice inicial na tabela de decaimentos para cada partícula (1-based)
const DEFAULT_IDB = (
    0, 0, 0, 1, 2, 3, 5, 6, 7, 13,
    19, 25, 0, 0, 0, 0, 0, 0, 0, 0,
    30, 32, 34, 40, 46, 47, 48, 49, 60, 62,
    64, 66, 69, 73, 75, 76, 77, 78, 79, 81,
    82, 84, 86, 87, 90, 93, 96, 98, 100,
)


# Mapeamento de par partícula/antipartícula (Conjugado de carga)
const LBARP = (
    1, 3, 2, 5, 4, 6, 8, 7, 10, 9,
    11, 12, -13, -14, 16, 15, 18, 17, 13, 14,
    22, 21, 23, 24, 26, 25, 27, 29, 28, 31,
    30, 32, 33, -34, -35, -36, -37, -38, -39, -40,
    -41, -42, -43, -44, -45, -46, -47, -48, -49,
)


# Razões de ramificação acumuladas (cumulative branching ratios) (sempre terminando em 1.0 no último canal de cada partícula)
const CBR = Tuple(vcat(
    collect(Float64, (1.0, 1.0, 1.0, 0.0, 1.0, 1.0)),
    collect(Float64, (0.6351, 0.8468, 0.9027, 0.9200, 0.9518, 1.0)),
    collect(Float64, (0.6351, 0.8468, 0.9027, 0.9200, 0.9518, 1.0)),
    collect(Float64, (0.2160, 0.3398, 0.4748, 0.6098, 0.8049, 1.0)),
    collect(Float64, (0.6861, 1.0, 0.0, 0.0, 0.0, 0.5, 1.0, 0.5, 1.0)),
    collect(Float64, (0.3890, 0.7080, 0.9440, 0.9930, 1.0, 0.0)),
    collect(Float64, (0.4420, 0.6470, 0.9470, 0.9770, 0.9990)),
    ones(Float64, 4),
    collect(Float64, (0.6670, 1.0)),
    zeros(Float64, 9),
    collect(Float64, (0.6670, 1.0, 0.6670, 1.0, 0.6670, 1.0)),
    collect(Float64, (0.8880, 0.9730, 1.0, 0.4950, 0.8390, 0.9870, 1.0, 0.5160)),
    ones(Float64, 5),
    collect(Float64, (0.6410, 1.0, 1.0, 0.67, 1.0, 0.33, 1.0, 1.0)),
    collect(Float64, (0.88, 0.94, 1.0, 0.88, 0.94, 1.0, 0.88, 0.94, 1.0)),
    collect(Float64, (0.33, 1.0, 0.67, 1.0, 0.678, 0.914, 1.0)),
))


# Lista dos canais de decaimento (decay channels) (Armazenada em blocos de 6 inteiros por canal)
const KDEC = Tuple(vcat(
    collect(Int, (3,1,15,2,18,0, 3,1,16,3,17,0, 2,0,1,1,0,0)),
    zeros(Int, 6),
    collect(Int, (
        2,0,4,17,0,0,  2,0,5,18,0,0,  2,0,4,17,0,0,  2,0,7,6,0,0,
        3,0,7,7,8,0,   3,0,7,6,6,0,   3,1,17,4,6,0,  3,1,15,2,6,0,
        2,0,5,18,0,0,  2,0,8,6,0,0,   3,0,8,8,7,0,   3,0,8,6,6,0,
        3,1,18,5,6,0,  3,1,16,3,6,0,  3,0,6,6,6,0,   3,0,7,8,6,0,
        3,1,18,5,7,0,  3,1,17,4,8,0,  3,1,16,3,7,0,  3,1,15,2,8,0,
        2,0,7,8,0,0,   2,0,6,6,0,0,
    )),
    zeros(Int, 18),
    collect(Int, (1,0,11,0,0,0)),
    collect(Int, (
        1,0,12,0,0,0, 1,0,11,0,0,0, 1,0,12,0,0,0, 2,0,1,1,0,0,
        3,0,6,6,6,0,  3,0,7,8,6,0,  3,0,1,7,8,0,  3,0,1,3,2,0,
    )),
    zeros(Int, 6),
    collect(Int, (
        3,0,7,8,23,0, 3,0,6,6,23,0, 2,0,1,27,0,0, 2,0,1,32,0,0,
        2,0,1,1,0,0,  3,0,6,6,6,0,  2,0,7,6,0,0,  2,0,8,6,0,0,
        2,0,7,8,0,0,  2,0,21,7,0,0, 2,0,9,6,0,0,
    )),
    zeros(Int, 54),
    collect(Int, (
        2,0,22,8,0,0,  2,0,10,6,0,0,  2,0,9,8,0,0,   2,0,21,6,0,0,
        2,0,10,7,0,0,  2,0,22,6,0,0,  3,0,7,8,6,0,   2,0,1,6,0,0,
        2,0,7,8,0,0,   2,0,9,10,0,0,  2,0,11,12,0,0, 3,0,7,8,6,0,
        2,0,1,23,0,0,  2,0,13,6,0,0,  2,0,14,7,0,0,  2,0,39,1,0,0,
        2,0,14,8,0,0,  2,0,39,6,0,0,  2,0,39,8,0,0,  2,0,13,8,0,0,
        2,0,14,6,0,0,  2,0,13,7,0,0,  2,0,13,6,0,0,  2,0,14,7,0,0,
        2,0,13,8,0,0,  2,0,14,6,0,0,  2,0,14,8,0,0,  2,0,39,7,0,0,
        2,0,34,6,0,0,  2,0,35,7,0,0,  2,0,39,6,0,0,  2,0,34,8,0,0,
        2,0,36,7,0,0,  2,0,39,8,0,0,  2,0,35,8,0,0,  2,0,36,6,0,0,
        2,0,37,6,0,0,  2,0,38,7,0,0,  2,0,37,8,0,0,  2,0,38,6,0,0,
        2,0,39,10,0,0, 2,0,37,8,0,0,  2,0,38,6,0,0,
    )),
))




# ==============================================================================
# 3. Parâmetros e decaimentos das 9 ressonâncias (/RES_PROPp/n/, /S_RESp/n/)
# ==============================================================================
# As 9 ressonâncias consideradas na fotoprodução: Delta(1232), N(1440), N(1520), etc
# O sufixo p vale para próton incidente L0=13, e o sufixo n para nêutron incidente L0=14


# Nome das ressonâncias
const NAMPRESp = ("D+1232", "N+1440", "N+1520", "N+1535", "N+1650", "N+1680", "D+1700", "D+1905", "D+1950")
const NAMPRESn = ("D01232", "N01440", "N01520", "N01535", "N01650", "N01675", "D01700", "D01905", "D01950")


# Massa nominal das ressonâncias em GeV
const AMRESp = (1.231, 1.440, 1.515, 1.525, 1.675, 1.680, 1.690, 1.895, 1.950)
const AMRESn = (1.231, 1.440, 1.515, 1.525, 1.675, 1.675, 1.690, 1.895, 1.950)


# Razão de ramificação radiativa (em porcentagem ou fator multiplicativo empírico) da ressonância para o canal Ngamma
const BGAMMAp = (5.6, 0.5, 4.6, 2.5, 1.0, 2.1, 2.0, 0.2, 1.0)
const BGAMMAn = (6.1, 0.3, 4.0, 2.5, 0.0, 0.2, 2.0, 0.2, 1.0)


# Fator de spin da ressonância (2J+1)/( (2s_N + 1)(2s_gamma + 1) )
const RATIOJp = (1.0, 0.5, 1.0, 0.5, 0.5, 1.5, 1.0, 1.5, 2.0)
const RATIOJn = (1.0, 0.5, 1.0, 0.5, 0.5, 1.5, 1.0, 1.5, 2.0)


# Largura total da ressonância (em GeV)
const WIDTHp = (0.11, 0.35, 0.11, 0.10, 0.16, 0.125, 0.29, 0.35, 0.30)
const WIDTHn = (0.11, 0.35, 0.11, 0.10, 0.16, 0.150, 0.29, 0.35, 0.30)


# Faixas de energia "epsilon_prime" (em GeV) para cada ressonância (4 valores por ressonância)
const RESLIMp = (
    0.0, 0.0, 0.0, 0.0,
    0.0, 0.54, 10.0,
    0.0, 0.0, 0.54, 1.09, 10.0,
    0.0, 0.71, 10.0,
    0.0, 0.0, 0.54, 0.918, 10.0,
    0.0, 0.54, 1.09, 10.0,
    0.0, 0.54, 1.09, 10.0,
    0.0, 0.54, 1.09, 10.0,
    0.0, 0.54, 1.09, 10.0,
)

const RESLIMn = (
    0.0, 0.0, 0.0, 0.0,
    0.0, 0.54, 10.0,
    0.0, 0.0, 0.54, 1.09, 10.0,
    0.0, 0.71, 10.0,
    0.0, 0.0, 0.54, 0.918, 10.0,
    0.0, 0.54, 10.0,
    0.0, 0.0, 0.54, 1.09, 10.0,
    0.0, 0.54, 1.09, 10.0,
    0.0, 0.54, 1.09, 10.0,
)


# Quantidade de limites de energia (definidos em RESLIM) para cada ressonância (define quantas faixas de energia de decaimento existem para aquela ressonância; 0 no \Delta(1232) significa apenas 1 faixa fixa)
const ELIMITSp = (0, 3, 4, 3, 4, 4, 4, 4, 4)
const ELIMITSn = (0, 3, 4, 3, 4, 3, 4, 4, 4)


# Ponteiros iniciais (análogos ao IDB) que indicam onde começam os canais da ressonância IRES dentro de CBRRES1/2/3 para cada faixa de energia (IRANGE = 1, 2 ou 3)
const IDBRES1p = (1, 3, 5, 7, 9, 11, 13, 15, 17)
const IDBRES2p = (0, 1, 6, 11, 14, 19, 24, 27, 32)
const IDBRES3p = (0, 0, 1, 0, 3, 9, 16, 21, 26)

const IDBRES1n = (1, 3, 5, 7, 9, 11, 13, 15, 17)
const IDBRES2n = (0, 1, 6, 11, 14, 19, 24, 27, 32)
const IDBRES3n = (0, 0, 1, 0, 3, 0, 9, 14, 19)


# Razões de ramificação acumuladas dos canais de decaimento das ressonâncias nas faixas de energia 1, 2 e 3
const CBRRES1p = Tuple(repeat(collect(Float64, (0.667, 1.0)), 9))
const CBRRES1n = CBRRES1p

const CBRRES2p = (
    0.333, 0.5, 0.750, 0.917, 1.0,
    0.333, 0.5, 0.75, 0.917, 1.0,
    0.167, 0.25, 1.0,
    0.567, 0.85, 0.925, 0.975, 1.0,
    0.433, 0.65, 0.825, 0.942, 1.0,
    0.4, 0.467, 1.0,
    0.267, 0.4, 0.64, 0.68, 1.0,
    0.4, 0.6, 0.76, 0.787, 1.0,
)

const CBRRES2n = (
    0.333, 0.5, 0.750, 0.917, 1.0,
    0.333, 0.5, 0.75, 0.917, 1.0,
    0.167, 0.25, 1.0,
    0.567, 0.85, 0.925, 0.975, 1.0,
    0.267, 0.4, 0.7, 0.9, 1.0,
    0.4, 0.467, 1.0,
    0.267, 0.4, 0.64, 0.68, 1.0,
    0.4, 0.6, 0.76, 0.787, 1.0,
)

const CBRRES3p = (
    0.333, 1.0,
    0.467, 0.7, 0.775, 0.825, 0.85, 1.0,
    0.367, 0.55, 0.7, 1.0,
    0.08, 0.093, 0.2, 0.733, 1.0,
    0.667, 1.0,
    0.2, 0.3, 0.46, 0.487, 0.7, 0.9, 1.0,
)

const CBRRES3n = (
    0.333, 1.0,
    0.467, 0.7, 0.775, 0.825, 0.85, 1.0,
    0.08, 0.093, 0.2, 0.733, 1.0,
    0.667, 1.0,
    0.2, 0.3, 0.46, 0.487, 0.7, 0.9, 1.0,
)


# Blocos auxiliares dos canais de 2 corpos das ressonâncias (5 inteiros por canal: 2, 0, id1, id2, 0)
# OBS.: Esses blocos NÃO existiam no código FORTRAN original, mas foram criados aqui para facilitar a leitura e manutenção do código Julia
const _P_PI0  = collect(Int, (2, 0, 13, 6, 0))
const _N_PIP  = collect(Int, (2, 0, 14, 7, 0))
const _N_PI0  = collect(Int, (2, 0, 14, 6, 0))
const _P_PIM  = collect(Int, (2, 0, 13, 8, 0))
const _P_ETA  = collect(Int, (2, 0, 13, 23, 0))
const _N_ETA  = collect(Int, (2, 0, 14, 23, 0))
const _DEL_P  = collect(Int, (2, 0, 40, 8, 0, 2, 0, 41, 6, 0, 2, 0, 42, 7, 0))
const _DEL_N  = collect(Int, (2, 0, 43, 7, 0, 2, 0, 42, 6, 0, 2, 0, 41, 8, 0))
const _RHO_P  = collect(Int, (2, 0, 13, 27, 0, 2, 0, 14, 25, 0))
const _RHO_N  = collect(Int, (2, 0, 14, 27, 0, 2, 0, 13, 26, 0))
const _LAM_KP = collect(Int, (2, 0, 39, 9, 0))
const _LAM_K0 = collect(Int, (2, 0, 39, 21, 0))


# Canais de decaimento das ressonâncias, em blocos de 5 inteiros por canal (ex.: 2, 0, id1, id2, 0, onde id1 e id2 são os IDs das partículas envolvidas)
const KDECRES1p = Tuple(vcat(
    _P_PI0, _N_PIP,
    repeat(vcat(_N_PIP, _P_PI0), 5),
    repeat(vcat(_P_PI0, _N_PIP), 3),
))

const KDECRES2p = Tuple(vcat(
    _N_PIP, _P_PI0, _DEL_P,
    _N_PIP, _P_PI0, _DEL_P,
    _N_PIP, _P_PI0, _P_ETA,
    _N_PIP, _P_PI0, _DEL_P,
    _N_PIP, _P_PI0, _DEL_P,
    _DEL_P,
    _P_PI0, _N_PIP, _DEL_P,
    _P_PI0, _N_PIP, _DEL_P,
))

const KDECRES3p = Tuple(vcat(
    _RHO_P,
    _N_PIP, _P_PI0, _DEL_P, _LAM_KP,
    _N_PIP, _P_PI0, _RHO_P, _DEL_P,
    _RHO_P,
    _RHO_P, _P_PI0, _N_PIP, _DEL_P, _RHO_P,
))

const KDECRES1n = Tuple(vcat(
    _N_PI0, _P_PIM,
    repeat(vcat(_P_PIM, _N_PI0), 5),
    repeat(vcat(_N_PI0, _P_PIM), 3),
))

const KDECRES2n = Tuple(vcat(
    _P_PIM, _N_PI0, _DEL_N,
    _P_PIM, _N_PI0, _DEL_N,
    _P_PIM, _N_PI0, _N_ETA,
    _P_PIM, _N_PI0, _DEL_N,
    _P_PIM, _N_PI0, _DEL_N,
    _DEL_N,
    _N_PI0, _P_PIM, _DEL_N,
    _N_PI0, _P_PIM, _DEL_N,
))

const KDECRES3n = Tuple(vcat(
    _RHO_N,
    _P_PIM, _N_PI0, _DEL_N, _LAM_K0,
    _DEL_N,
    _RHO_N,
    _RHO_N, _N_PI0, _P_PIM, _DEL_N, _RHO_N,
))





# Conversão de BLOCK DATA PARAM_INI para constantes


# ==============================================================================
# 1. Função de fragmentação longitudinal (/S_CZDIS/, /S_CZDISs/, /S_CZLEAD/)
# ==============================================================================


# Parâmetros da função de fragmentação longitudinal padrão
const FA    = 0.5
const FB0   = 0.8
const FAs1  = 3.0
const FAs2  = 3.0
const CLEAD = 0.0
const FLEAD = 0.6




# ==============================================================================
# 2. Momento transverso (pT) dos pártons do mar (/S_CQDIS/)
# ==============================================================================


# Flag de controle da distribuição de momento transverso (pT)
const PTFLAG = 1.0


# Valores (escala) de pT0 (em GeV) dos pártons do mar
const PPT0 = (
    0.30, 0.30, 0.450, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60,
    0.60, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60,
    0.60, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60, 0.60,
    0.60, 0.60, 0.60,
)




# ==============================================================================
# 3. Parâmetros de splitting (/S_CPSPL/)
# ==============================================================================


# No Fortran: CCHIK(3, 6:14) com 21*2.0 e 6*3.0 (ordem column-major)
# Aqui (1-based): matriz 3×9; a coluna k do Fortran corresponde a k - 5
const CCHIK = hcat(
    fill(2.0, 3, 7),
    fill(3.0, 3, 2),
)




# ==============================================================================
# 4. Formação de sabor (/S_CFLAFR/)
# ==============================================================================


#: Vetor de 8 parâmetros de formação de sabor (flavor formation) como supressão de estranheza
# Nota: gamma_h sobrescreve PAR[2] para 0.18 durante a execução;
# por isso vale usar "par = collect(DEFAULT_PAR)" no estado mutável da simulação
const DEFAULT_PAR = (0.04, 0.25, 0.25, 0.14, 0.3, 0.3, 0.15, 0.0)
