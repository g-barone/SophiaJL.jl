# Migração do Fortran para Julia

Este guia registra o estado atual da migração de SOPHIA Fortran 77 para o pacote
`SophiaJL`. Ele descreve as representações já iniciadas; não significa que a
simulação completa ou todos os algoritmos Fortran já foram portados.

## Mudança de modelo

No Fortran, blocos `COMMON` compartilham memória entre várias rotinas. Em Julia,
o projeto está separando esses papéis:

- tabelas e parâmetros fixos ficam em `src/data.jl`;
- dados de uma execução ficam em `EventState`;
- partículas de um evento ficam em `Event`;
- opções de entrada ficam em `SimulationConfig`.

Isso evita depender de estado global compartilhado entre simulações. As tabelas
estáticas são principalmente tuplas; o estado que precisa mudar é armazenado em
estruturas mutáveis ou em vetores próprios de cada instância.

> Em Julia, `const` impede que uma variável global seja reassociada, mas não torna imutável o conteúdo de um vetor ou matriz. Use cópias mutáveis para dados que uma execução precisa alterar.

## Dados de inicialização

| Fortran | Representação atual em Julia |
| --- | --- |
| `BLOCK DATA DATDEC` | Tabelas em `src/data.jl`, como `AM`, `AM2`, `S_LIFE`, `ICHP`, `ISTR`, `IBAR`, `NAMP`, `FRES` e `XLIMRES`. |
| `/S_CSYDEC/` (`CBR`, `IDB`, `KDEC`, `LBARP`) | `CBR`, `DEFAULT_IDB`, `KDEC` e `LBARP`. `DEFAULT_IDB` é a tabela de ponteiros inicial; cada execução pode usar uma cópia mutável. |
| `/RES_PROPp/`, `/RES_PROPn/` e `/S_RESp/`, `/S_RESn/` | Tabelas separadas para próton e nêutron, como `AMRESp/n`, `BGAMMAp/n`, `RATIOJp/n`, `WIDTHp/n`, `RESLIMp/n` e os vetores de canais de ressonância. |
| `/RES_PROP/` e `INITIAL(L0)` | `ResonanceProps` representa as propriedades ativas para um núcleon incidente. `SIG0` é calculado a partir das tabelas de próton ou nêutron, conforme `L0`. |
| `BLOCK DATA PARAM_INI` | Parâmetros como `FA`, `FB0`, `FAs1`, `FAs2`, `CLEAD`, `FLEAD`, `PTFLAG`, `PPT0`, `CCHIK` e `DEFAULT_PAR`. |
| `DATA Ideb /0/` | `DEFAULT_IDEB` fornece o valor inicial usado por `EventState`. |

`CCHIK(3,6:14)` vira uma matriz Julia de tamanho `3 × 9`: as colunas Fortran
`6:14` correspondem às colunas Julia `1:9`. A inicialização respeita a ordem
column-major usada pelo Fortran.

## Estado e eventos

| Fortran | Representação atual em Julia |
| --- | --- |
| `/S_PLIST/`: `P(2000,5)`, `LLIST(2000)`, `NP` | `Event`, com vetores dinâmicos `momenta`, `ids` e `parents`, além de `nproc`. O limite fixo de 2000 entradas não é mantido. |
| `/S_PLIST1/`: `LLIST1(2000)` | Representado no modelo atual pelo vetor `parents` de `Event`. |
| `/S_RUN/`, `IDB`, `PAR` e `Ideb` | `EventState` reúne o estado de execução e cópias mutáveis de `DEFAULT_IDB` e `DEFAULT_PAR`. |
| `/input/` | `SimulationConfig` já representa `l0`, `e0` e o campo de fótons; não é ainda uma conversão de todos os dados de entrada Fortran. |

`Event` guarda cada momento como `(px, py, pz, E, massa)`, em GeV, conforme a
documentação do tipo. `EventState` recebe um `ResonanceProps` e mantém estado
separado por instância, o que permite que execuções independentes não alterem
as tabelas padrão umas das outras.

## Tipos de campo de fótons

`PhotonField` é uma abstração Julia para permitir diferentes modelos de campo
de fótons por despacho múltiplo. `BlackbodyField` e `PowerLawField` são
implementações dessa interface; não são traduções diretas de um bloco
`COMMON`.

## Rotinas matemáticas e cinemáticas

As rotinas abaixo foram portadas de `eventgen.f`:

| Fortran | Julia | Uso |
| --- | --- | --- |
| `GAUSS` | `gauss_legendre_16` | Integração por quadratura de Gauss-Legendre de 16 pontos, usando oito nós positivos e suas imagens simétricas. |
| `PO_ALTRA` | `po_altra` | Transformação de Lorentz parametrizada por `γ` e `γβ`. |
| `PO_TRANS` | `po_trans` | Rotação de vetores em torno dos eixos y e z. |
| `PO_XLAM` | `po_xlam` | Raiz do valor absoluto da função de Källén, usada em cálculos cinemáticos. |
| `PO_RNDGAM` | `po_rndgam` | Amostragem da distribuição Gama; aceita um `AbstractRNG` explícito ou usa o gerador padrão. |
| `PO_RNDBET` | `po_rndbet` | Amostragem da distribuição Beta; aceita um `AbstractRNG` explícito ou usa o gerador padrão. |

As funções e seus argumentos estão documentados por docstrings na API Julia.
Quando testes aleatórios precisarem ser reproduzíveis, passe um gerador explícito
às funções de amostragem.

## Seções de choque N-γ

`initial(13)` e `initial(14)` selecionam as propriedades das ressonâncias para
próton e nêutron, respectivamente, a partir das tabelas portadas. `crossection`
combina as contribuições de ressonâncias, canais diretos, produção de píons e
espalhamento difrativo. As funções auxiliares `breitwigner`, `pl`, `ef`,
`singleback` e `twoback` implementam as parametrizações usadas nessa soma.

`crossection(x, ndir, nl0)` recebe `x` em GeV, no referencial de repouso do
núcleon, e retorna a seção de choque em μb. `nl0` deve ser `13` (próton) ou
`14` (nêutron); `ndir` seleciona a contribuição a calcular, conforme a lista
completa na docstring da função. A implementação Julia rejeita energias
negativas ou não finitas e valores de `ndir` fora de `0:19`.

## Índices e convenções preservadas

- `NAMP(0:49)` e `NAMPRES*(0:9)` têm uma string em branco no índice Fortran zero.
  Essa entrada foi omitida nas tuplas Julia. Assim, os índices de partícula
  `1:49` continuam correspondendo diretamente; qualquer uso do ID `0` precisa
  ser tratado separadamente.
- `LBARP` contém valores com sinal. O sinal faz parte da convenção do Fortran;
  não se deve presumir que a tabela seja uma permutação reversível de índices.
- As instruções Fortran que negariam algumas entradas de `IDB` para tornar
  partículas estáveis estão comentadas. Por isso, `EventState` preserva os
  valores padrão por default; `stabilize_defaults=true` aplica essa alteração
  explicitamente.

## Validação atual

Os testes em `test/test_data.jl` verificam dimensões e integridade de tabelas e
ponteiros; `test/test_types.jl` cobre construtores e isolamento do estado;
`test/test_math.jl` cobre as rotinas matemáticas; e `test/test_crossection.jl`
cobre as funções auxiliares, limiares, modos de `ndir`, entradas inválidas e
casos numéricos selecionados comparados com o Fortran.

### Comparação numérica de `crossection`

Os valores de referência foram gerados por um driver Fortran que chama
`INITIAL(L0)` antes de `crossection(x, ndir, L0)`. Os testes comparam os
resultados em μb usando `rtol = 1e-12` e `atol = 1e-10`. A comparação usa valores
fixos no teste; `Pkg.test()` não precisa compilar nem executar o programa
Fortran.

| `L0` | `x` [GeV] | `ndir` | Referência Fortran [μb] |
| ---: | ---: | ---: | ---: |
| 13 (próton) | 0.34 | 1 | 427.23630340654864 |
| 13 (próton) | 0.34 | 11 | 408.62195883967757 |
| 13 (próton) | 1.50 | 3 | 155.08735282237586 |
| 14 (nêutron) | 1.50 | 3 | 138.49865163370987 |

Os resultados Julia e Fortran não são idênticos bit a bit, mas os casos
selecionados concordam dentro da tolerância indicada. Isso valida apenas esses
pontos e modos; não demonstra equivalência completa da simulação nem substitui
comparações adicionais em outras energias.

### Modos de ressonância acima de 10 GeV

!!! warning "Modos `ndir ≥ 11` acima de 10 GeV"
    No Fortran original, `CROSSECTION(x, ndir, nl0)` com `ndir ≥ 11` e `x > 10`
    GeV não tem um resultado definido pelo cálculo: a rotina retorna o valor de
    `sig_res` retido da última chamada com `x ≤ 10`. Em um processo recém-iniciado,
    o driver testado retornou 0 para `CROSSECTION(20, 11, 13)`; depois de uma
    chamada em `x = 10`, retornou `4.4188543382399290E-03`. A implementação Julia
    não depende do histórico de chamadas e retorna 0 acima de 10 GeV. Para
    comparações de equivalência numérica, exclua esses pontos para `ndir ≥ 11`.

Os três experimentos em `test/math_cross_tests/crossection_validation/`
investigam esse comportamento:

1. `ref_crossection.f`, comparado com a grade produzida por
   `ref_crossection.jl`, percorre `x` em ordem crescente para cada `ndir`.
   O relatório `results/relatorio_crossection.txt` mostra concordância até a
   precisão de máquina para `ndir = 0:10`. Para `ndir ≥ 11`, registra 200
   divergências zero/não zero em cada combinação de núcleon e modo afetada,
   todas nas energias acima de 10 GeV. São pontos de diagnóstico do estado
   retido, não diferenças físicas válidas. A grade inclui esses pontos para
   tornar o problema visível; eles devem ser excluídos da comparação numérica.
2. `ref_crossection_x_gt_10.f` chama `INITIAL(13)` e, sem uma chamada anterior
   em `x ≤ 10`, calcula `CROSSECTION(20, 11, 13)`. O resultado registrado em
   `results/sigma_x_gt_10.txt` é zero.
3. `ref_crossection_inicialized.f` faz, no mesmo processo, as chamadas em
   `x = 20`, `x = 10` e novamente `x = 20`. Em
   `results/sigma_initialized.txt`, os resultados são, respectivamente, zero,
   `4.4188543382399290E-03` e `4.4188543382399290E-03`. Isso mostra diretamente
   que o valor não nulo observado na grade depende do histórico e da ordem das
   chamadas, não de uma seção de choque física acima do limite.

Em `eventgen.f`, `sig_res` é preservado por `SAVE` e preenchido durante o
cálculo das ressonâncias para `x ≤ 10`. Para `x > 10`, o fluxo pula esse cálculo,
mas os modos `ndir = 11:19` ainda retornam `sig_res(ndir - 10)`. Assim, uma
chamada anterior pode deixar um valor antigo disponível. O conjunto
`5. Modos de ressonância individual acima de 10 GeV` em
`test/test_crossection.jl` verifica que Julia retorna zero acima do limite e
confere valores de referência no próprio limite `x = 10`.

### Gerar a grade de referência

O driver `SOPHIA_F77/ref_crossection.f` chama `INITIAL(NL0)` para cada núcleon e
calcula a seção de choque total (`ndir = 3`) para próton (`NL0 = 13`) e nêutron
(`NL0 = 14`). Ele percorre 201 energias, de `0` a `10 GeV`, em passos de
`0.05 GeV`, produzindo 402 linhas com as colunas `NL0`, `x` e seção de choque
em μb.

No Ubuntu/WSL, compile o driver a partir da pasta `SOPHIA_F77`:

```bash
cd ~/SOPHIA_F77
gfortran -ffixed-line-length-none -O0 \
  ref_crossection.f \
  eventgen.f sampling.f inpoutput.f jetset74dp.f rndm.f \
  -o /tmp/ref_crossection
```

`SOPHIA20.f` não é incluído porque contém o programa principal do SOPHIA; o
driver de referência já tem seu próprio `PROGRAM`. Avisos do `gfortran` sobre
`PAUSE` e comandos `DO` antigos indicam construções legadas, mas não impedem a
compilação.

Gere o arquivo de resultados Fortran:

```bash
/tmp/ref_crossection > /tmp/crossection_fortran.dat
```

Para produzir a mesma grade com Julia:

```bash
cd ~/SophiaJL
julia --project=. -e 'using SophiaJL; for nl0 in (13,14), j in 0:200; x = j * 0.05; println(nl0, " ", x, " ", SophiaJL.crossection(x, 3, nl0)); end' > /tmp/crossection_julia.dat
```

Os arquivos em `/tmp` ficam no sistema de arquivos do WSL e são temporários.
Para abri-los no VS Code conectado ao WSL, use `code /tmp/crossection_fortran.dat`
ou copie-os para a pasta do projeto; os arquivos gerados não precisam ser
versionados.

![Comparação da seção de choque total entre Fortran e Julia para próton e nêutron](assets/crossection_total_0_10GeV.png)

A figura mostra `ndir = 3` nas 201 energias da grade. Nos painéis superiores,
as linhas são os resultados Julia e os marcadores mostram os valores Fortran
(um marcador a cada dois pontos). Os painéis inferiores mostram a diferença
relativa `|Julia - Fortran| / |Fortran|`. Essa quantidade não é definida quando
a referência Fortran é zero, como abaixo do limiar; esses pontos não devem ser
interpretados como erro relativo. A linha tracejada `ε(single)` indicada na
figura é uma referência visual, não a tolerância dos testes (`rtol = 1e-6`).

O gráfico complementa a validação, mas não substitui os testes numéricos. Para
reproduzir a figura, mantenha também o script que lê as grades e gera o gráfico.
Os arquivos de dados temporários em `/tmp` e a imagem exportada não substituem
esse script.

## Próximas etapas da migração

O próximo passo é versionar o script que gera a figura e investigar as pequenas
diferenças restantes entre as curvas. Depois, a migração pode avançar para
outras rotinas de cálculo e geração de eventos, identificando as variáveis
`COMMON` que cada rotina lê ou altera e passando os dados necessários por
`SimulationConfig`, `EventState` ou argumentos explícitos.
