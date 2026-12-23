<!--
# SophiaJL

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://g-barone.github.io/SophiaJL.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://g-barone.github.io/SophiaJL.jl/dev/)
[![Build Status](https://github.com/g-barone/SophiaJL.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/g-barone/SophiaJL.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/g-barone/SophiaJL.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/g-barone/SophiaJL.jl)
-->

# SophiaJL

<!-- O badge "stable" abaixo só passa a funcionar depois da primeira tag (vX.Y.Z).
[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://g-barone.github.io/SophiaJL.jl/stable/)
-->
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://g-barone.github.io/SophiaJL.jl/dev/)
[![Build Status](https://github.com/g-barone/SophiaJL.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/g-barone/SophiaJL.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/g-barone/SophiaJL.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/g-barone/SophiaJL.jl)

Porte para Julia do **SOPHIA** (*Simulations Of Photo-Hadronic Interactions in
Astrophysics*), um gerador de eventos Monte Carlo para processos fotohadrônicos em
astrofísica, i.e., a fotoprodução de píons em colisões de núcleons (próton ou
nêutron) com fótons. O código original é um programa em Fortran 77 (veja a
[referência](#referência-e-licença)).

O porte não é uma tradução literal: os blocos `COMMON` do Fortran viram tipos
e estado explícito (`SimulationConfig`, `EventState`, `Event`), a escolha do campo de
fótons é feita por despacho múltiplo, e cada parte portada é validada contra o
Fortran original.

## Estado do projeto

Em desenvolvimento (versão `1.0.0-DEV`): ainda não há release, o pacote não está no
registro General e a API pode mudar. A simulação completa de eventos ainda não foi
portada. O que já existe:

| Componente | Arquivo | Conteúdo |
| :-- | :-- | :-- |
| Tabelas de dados | `src/data.jl` | partículas, decaimentos, ressonâncias e parâmetros do modelo |
| Tipos | `src/types.jl` | `Event`, `EventState`, `SimulationConfig`, `PhotonField` (`BlackbodyField`, `PowerLawField`) e `ResonanceProps` |
| Matemática | `src/math.jl` | quadratura de Gauss-Legendre de 16 pontos, cinemática de Lorentz e amostradores Gama e Beta |
| Seções de choque | `src/crossection.jl` | `initial` e `crossection` (seção de choque total e por canal) |
| Amostragem | `src/sampling.jl` | `sample_eps`, `sample_s` e as densidades auxiliares |

## Instalação

Requer Julia 1.10 ou mais recente. Como o pacote ainda não está registrado, instale-o
direto do repositório:

```julia
using Pkg
Pkg.add(url = "https://github.com/g-barone/SophiaJL.jl")
```

## Exemplo

```julia
using SophiaJL, Random

# Seção de choque fóton-próton total (ndir = 3) em x = 0,34 GeV, em μb
crossection(0.34, 3, 13)                        # ≈ 507.23

# Próton de 1e8 GeV em um campo de corpo negro de 6000 K
cfg = SimulationConfig(13, 1.0e8, BlackbodyField(6000.0))
rng = MersenneTwister(1)

eps = SophiaJL.sample_eps(rng, cfg)             # energia do fóton, em eV
s   = SophiaJL.sample_s(rng, cfg, eps * 1e-9)   # s da colisão, em GeV²; eps em GeV
```

As funções de amostragem aceitam também um `ResonanceProps` explícito (o resultado de
`initial(l0)`), o que evita recalculá-lo a cada chamada.

### Unidades

| Grandeza | Unidade |
| :-- | :-- |
| `x` em `crossection` (energia do fóton no referencial do núcleon) | GeV |
| valor de `crossection` | μb |
| `e0` em `SimulationConfig` (energia do núcleon) | GeV |
| `tbb` em `BlackbodyField` | K |
| retorno de `sample_eps` | eV |
| argumento `eps` de `sample_s` | GeV |
| retorno de `sample_s` | GeV² |

Atenção: `sample_eps` devolve a energia em **eV**, enquanto `sample_s` espera `eps` em
**GeV**. Por isso a conversão `eps * 1e-9` no exemplo acima.

## Validação

Cada parte portada é comparada com o SOPHIA 2.0 original, compilado com `gfortran` em
dupla precisão:

- **`crossection`:** 16 040 pontos (2 núcleons, 20 modos `ndir`, 401 energias entre
  1e-2 e 1e4 GeV). Nos modos 0 a 10 o erro relativo é da ordem de 1e-15 e os limiares
  coincidem. Nos modos 11 a 19 o resultado coincide para x ≤ 10 GeV; acima disso o
  Fortran devolve o valor retido da chamada anterior, o que o porte não reproduz
  (detalhes no guia).
- **Densidades** (`photd`, `probint_pl`, `functs`, `prob_epskt` e `prob_epspl`): 2009
  pontos, com erro relativo máximo de cerca de 3e-15.
- **Amostradores** (`sample_eps` e `sample_s`): comparação estatística (KS e χ²) de
  100 000 amostras de cada implementação, em quatro cenários. Com o Fortran original,
  o cenário misto de `sample_s` diverge (χ², `p` ≈ 2e-8) por uma inconsistência no
  intervalo de proposta da rejeição no `sampling.f`; com essa linha corrigida
  (`s_hi = min(s_max, s0)`), os quatro cenários concordam (`p > 0,01`). O guia traz o
  diagnóstico completo.

A suíte de testes do pacote roda com:

```julia
using Pkg
Pkg.test("SophiaJL")
```

As comparações com o Fortran dependem do código original e de Python (NumPy e SciPy),
e por isso são manuais. O procedimento está no guia de migração.

## Documentação

A documentação (guia de migração do Fortran para Julia, convenções e referência da API)
está em <https://g-barone.github.io/SophiaJL.jl/dev/>.

## Referência e licença

Este repositório é um porte independente: os algoritmos, parâmetros e tabelas vêm do
SOPHIA. Se você usar este pacote, cite o artigo do SOPHIA:

> A. Mücke, R. Engel, J. P. Rachen, R. J. Protheroe e T. Stanev,
> *Monte Carlo simulations of photohadronic processes in astrophysics*,
> Computer Physics Communications **124** (2000) 290–314,
> [arXiv:astro-ph/9903478](https://arxiv.org/abs/astro-ph/9903478),
> [doi:10.1016/S0010-4655(99)00446-4](https://doi.org/10.1016/S0010-4655(99)00446-4).

O código deste repositório está sob a licença MIT (veja [`LICENSE`](LICENSE)). Para o
que for derivado do código original do SOPHIA, consulte os termos de distribuição do
autor.