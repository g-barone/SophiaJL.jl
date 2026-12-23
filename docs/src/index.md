```@meta
CurrentModule = SophiaJL
```

# SophiaJL

SophiaJL é um porte para Julia do **SOPHIA** (*Simulations Of Photo-Hadronic
Interactions in Astrophysics*), um gerador de eventos Monte Carlo para processos
fotohadrônicos em astrofísica: a fotoprodução de píons em colisões de núcleons
(próton ou nêutron) com fótons. O código original é um programa em Fortran 77
(Mücke et al., 2000, veja [Referência](@ref referencia)).

O porte não é uma tradução linha a linha. Os blocos `COMMON` do Fortran viram tipos e
estado explícito, a escolha do campo de fótons é feita por despacho múltiplo, e cada
parte portada é validada contra o Fortran original.

!!! note "Estado do projeto"
    Versão `1.0.0-DEV`: ainda não há release, o pacote não está no registro General e a
    API pode mudar. A simulação completa de eventos ainda não foi portada.

## Instalação

Requer Julia 1.10 ou mais recente. Como o pacote ainda não está registrado, instale-o
direto do repositório:

```julia
using Pkg
Pkg.add(url = "https://github.com/g-barone/SophiaJL.jl")
```

## Início rápido

A seção de choque fóton-núcleon total (`ndir = 3`), em μb, para um fóton de
0,34 GeV no referencial do próton (`l0 = 13`), perto do pico da Δ(1232):

```jldoctest
julia> using SophiaJL

julia> round(crossection(0.34, 3, 13); digits = 2)
507.23
```

Para amostrar a energia de um fóton de fundo e o `s` da colisão, descreva a simulação
com um [`SimulationConfig`](@ref). Aqui, um próton de ``10^8`` GeV em um campo de corpo negro
de 6000 K:

```jldoctest
julia> using SophiaJL, Random

julia> cfg = SimulationConfig(13, 1.0e8, BlackbodyField(6000.0));

julia> rng = MersenneTwister(1);

julia> eps = SophiaJL.sample_eps(rng, cfg);   # energia do fóton, em eV

julia> 0.7 < eps < 42.0                       # intervalo do corpo negro neste caso
true

julia> s = SophiaJL.sample_s(rng, cfg, eps * 1e-9);   # eps em GeV; s em GeV²

julia> 1.1646 <= s <= 0.93827^2 + 2 * eps * 1e-9 * 2e8
true
```

As funções de amostragem aceitam também um [`ResonanceProps`](@ref) explícito, o
resultado de [`initial`](@ref)`(l0)`, o que evita recalculá-lo a cada chamada.

## Convenções de unidades

| Grandeza | Unidade |
| :-- | :-- |
| `x` em [`crossection`](@ref) (energia do fóton no referencial do núcleon) | GeV |
| valor de [`crossection`](@ref) | μb |
| `e0` em `SimulationConfig` (energia do núcleon) | GeV |
| `tbb` em [`BlackbodyField`](@ref) | K |
| retorno de `sample_eps` | eV |
| argumento `eps` de `sample_s` | GeV |
| retorno de `sample_s` | GeV² |

!!! warning "eV contra GeV"
    `sample_eps` devolve a energia em **eV**, enquanto `sample_s` espera `eps` em
    **GeV**. Converta com `eps * 1e-9`, como no exemplo acima.

## Conteúdo da documentação

- [Migração do Fortran para Julia](migracao-fortran-julia.md): como cada bloco `COMMON`
  e cada rotina foi portado, e como a validação contra o Fortran foi feita.
- A [referência da API](@ref referencia-da-api), no fim desta página.

## [Referência](@id referencia)

Este repositório é um porte independente: os algoritmos, parâmetros e tabelas vêm do
SOPHIA. Se você usar este pacote, cite o artigo do SOPHIA:

> A. Mücke, R. Engel, J. P. Rachen, R. J. Protheroe e T. Stanev,
> *Monte Carlo simulations of photohadronic processes in astrophysics*,
> Computer Physics Communications **124** (2000) 290–314,
> [arXiv:astro-ph/9903478](https://arxiv.org/abs/astro-ph/9903478),
> [doi:10.1016/S0010-4655(99)00446-4](https://doi.org/10.1016/S0010-4655(99)00446-4).

O código deste repositório está sob a licença MIT. Para o que for derivado do código
original do SOPHIA, consulte os termos de distribuição do autor.

## [Referência da API](@id referencia-da-api)

```@index
```

```@autodocs
Modules = [SophiaJL]
```