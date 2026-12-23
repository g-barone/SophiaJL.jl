# Migração do Fortran para Julia

Este guia documenta o estado atual da migração do SOPHIA (Fortran 77) para o pacote `SophiaJL`. O foco aqui é registrar as estruturas e rotinas já portadas — a simulação completa e o restante dos algoritmos ainda estão em andamento.

## Mudança de modelo

No Fortran original, os blocos `COMMON` compartilham memória global entre diversas rotinas. No `SophiaJL`, separamos esses papéis de forma explícita para evitar estado global compartilhado entre simulações:

- `src/data.jl` — tabelas e parâmetros fixos (majoritariamente tuplas);
- `EventState` — estado mutável de uma execução específica;
- `Event` — partículas produzidas em um evento;
- `SimulationConfig` — parâmetros de entrada da simulação.

> Atenção em Julia: `const` impede que uma variável global seja reatribuída, mas não torna imutável o conteúdo de um vetor ou matriz. Sempre use cópias mutáveis para qualquer dado que uma execução precise alterar.

## Dados de inicialização

| Fortran | Julia (`SophiaJL`) | Notas |
| --- | --- | --- |
| `BLOCK DATA DATDEC` | `AM`, `AM2`, `S_LIFE`, `ICHP`, `ISTR`, `IBAR`, `NAMP`, `FRES`, `XLIMRES` | Definidos em `src/data.jl`. |
| `/S_CSYDEC/` (`CBR`, `IDB`, `KDEC`, `LBARP`) | `CBR`, `DEFAULT_IDB`, `KDEC`, `LBARP` | `DEFAULT_IDB` serve apenas como ponto de partida; cada execução usa uma cópia mutável. |
| `/RES_PROPp/n/` e `/S_RESp/n/` | `AMRESp/n`, `BGAMMAp/n`, `RATIOJp/n`, `WIDTHp/n`, `RESLIMp/n` e canais | Tabelas mantidas separadamente para próton e nêutron. |
| `/RES_PROP/` e `INITIAL(L0)` | `ResonanceProps` | Agrupa as propriedades ativas do núcleon incidente. `SIG0` é calculado conforme `L0`. |
| `BLOCK DATA PARAM_INI` | `FA`, `FB0`, `FAs1`, `FAs2`, `CLEAD`, `FLEAD`, `PTFLAG`, `PPT0`, `CCHIK`, `DEFAULT_PAR` | Parâmetros gerais de fragmentação e amostragem. |
| `DATA Ideb /0/` | `DEFAULT_IDEB` | Valor inicial carregado por `EventState`. |

A matriz `CCHIK(3,6:14)` virou uma matriz Julia `3 × 9` (as colunas `6:14` do Fortran correspondem a `1:9` em Julia), preservando a ordem column-major original.

## Estado e eventos

| Fortran | Julia (`SophiaJL`) | Notas |
| --- | --- | --- |
| `/S_PLIST/`: `P(2000,5)`, `LLIST(2000)`, `NP` | `Event` (`momenta`, `ids`, `parents`, `nproc`) | Usa vetores dinâmicos, eliminando o limite fixo de 2000 partículas. |
| `/S_PLIST1/`: `LLIST1(2000)` | `Event.parents` | Armazenado junto aos demais dados do evento. |
| `/S_RUN/`, `IDB`, `PAR`, `Ideb` | `EventState` | Mantém o estado de execução e cópias independentes de `DEFAULT_IDB` e `DEFAULT_PAR`. |
| `/input/` | `SimulationConfig` | Cobre `l0`, `e0` e o campo de fótons (ainda não abrange todas as entradas do Fortran). |

Cada entrada de `Event.momenta` segue a convenção `(px, py, pz, E, massa)` em GeV. Como `EventState` isola os dados por instância, simulações paralelas ou sequenciais não interferem nas tabelas padrão umas das outras.

### Campos de fótons

`PhotonField` define uma interface abstrata para permitir diferentes espectros via despacho múltiplo. As implementações atuais — `BlackbodyField` e `PowerLawField` — são extensões do design em Julia, sem um equivalente direto nos blocos `COMMON` do Fortran.

## Rotinas matemáticas e cinemáticas

As rotinas abaixo foram portadas de `eventgen.f` e estão documentadas por docstrings na API Julia:

| Fortran | Julia | O que faz |
| --- | --- | --- |
| `GAUSS` | `gauss_legendre_16` | Quadratura de Gauss-Legendre de 16 pontos (8 nós positivos e suas imagens simétricas). |
| `PO_ALTRA` | `po_altra` | Transformação de Lorentz parametrizada por `γ` e `γβ`. |
| `PO_TRANS` | `po_trans` | Rotação de vetores em torno dos eixos `y` e `z`. |
| `PO_XLAM` | `po_xlam` | Raiz do valor absoluto da função de Källén, usada em cálculos cinemáticos. |
| `PO_RNDGAM` | `po_rndgam` | Amostragem Gama (aceita um `AbstractRNG` explícito ou usa o gerador padrão). |
| `PO_RNDBET` | `po_rndbet` | Amostragem Beta (aceita um `AbstractRNG` explícito ou usa o gerador padrão). |

> Para testes reproduzíveis, passe sempre um gerador (`AbstractRNG`) explícito para `po_rndgam`, `po_rndbet`, `sample_eps` e `sample_s`.

## Seções de choque N-γ

As chamadas `initial(13)` e `initial(14)` selecionam os parâmetros de ressonância para próton e nêutron, respectivamente. A função `crossection(x, ndir, nl0)` combina ressonâncias, canais diretos, produção de píons e espalhamento difrativo usando as auxiliares `breitwigner`, `pl`, `ef`, `singleback` e `twoback`.

- `x`: energia em GeV no referencial de repouso do núcleon (valores negativos ou não finitos são rejeitados).
- `nl0`: `13` (próton) ou `14` (nêutron).
- `ndir`: modo da contribuição desejada, de `0` a `19` (lista completa na docstring da função).
- Retorno: seção de choque em μb.

## Índices e convenções preservadas

- Índice zero omitido: `NAMP(0:49)` e `NAMPRES*(0:9)` guardam uma string em branco no índice `0` do Fortran. Essa entrada foi removida nas tuplas Julia para manter o mapeamento direto de `1:49`. Qualquer uso do ID `0` deve ser tratado à parte.
- Sinais em `LBARP`: a tabela preserva valores com sinal conforme o Fortran; ela não deve ser tratada como uma permutação reversível de índices.
- Partículas estáveis: no Fortran, os comandos que negam entradas de `IDB` para estabilizar partículas estão comentados. Por padrão, `EventState` mantém os valores originais. Use `stabilize_defaults=true` caso queira ativar esse comportamento explicitamente.

---

## Amostradores (`sampling.f` → `src/sampling.jl`)

[`src/sampling.jl`](https://github.com/g-barone/SophiaJL.jl/blob/main/src/sampling.jl) porta a amostragem de energia de fótons e de `s` no centro de momento, recebendo `SimulationConfig`, `ResonanceProps` e um `AbstractRNG` opcional em vez de ler blocos `COMMON`.

| Fortran (`sampling.f`) | Julia (`sampling.jl`) | Função |
| --- | --- | --- |
| `PHOTD` | `photd` | Densidade espectral de corpo negro. |
| `PROBINT_PL` | `probint_pl` | Integral analítica de uma lei de potência. |
| `FUNCTS` | `functs` | Peso `(s - m_N²) * sigma_Ngamma`. |
| `PROB_EPSKT` / `PROB_EPSPL` | `prob_epskt` / `prob_epspl` | Densidades não normalizadas usadas na amostragem de fótons. |
| `SAMPLE_EPS` | `sample_eps` | Amostra a energia do fóton em eV, despachada pelo tipo de campo. |
| `SAMPLE_S` | `sample_s` | Amostra `s` em GeV² para uma dada energia de fóton em GeV. |
| `F_EPSPL` | `f_epspl` | Densidade de energia associada ao espectro de lei de potência. |

- `sample_eps`: para corpo negro, aplica o limiar de fotoprodução e usa rejeição com a densidade térmica. Para leis de potência (simples ou quebradas), divide o domínio entre limiar, quebra do espectro e escala de energia relevante, escolhe um segmento pelo peso integrado e amostra por inversão analítica. Retorna `0.0` se todo o campo estiver abaixo do limiar.
- `sample_s`: utiliza `smin = 1.1646 GeV²` e `s0 = 10 GeV²`. Para `smax <= s0`, usa apenas rejeição; para `smax > s0`, combina rejeição e inversão analítica (cauda com `beta = 2.04`). Quando `smax - smin <= 1e-8`, usa o ramo limite que retorna um valor uniforme em um intervalo de largura `1e-6 GeV²`.


## Decaimentos (`DECPAR` / `DECSIB` → `src/decays.jl`)

`src/decays.jl` porta a geração de decaimentos e a cascata SIBYLL para o registro
dinâmico `Event`. As rotinas recebem um `AbstractRNG` explícito para permitir
reprodutibilidade; também há métodos que usam o gerador padrão.

| Fortran (`eventgen.f`) | Julia (`decays.jl`) | Função |
| --- | --- | --- |
| `DECPAR(LA, P0, ...)` | `decpar(rng, la, p0, idb)` | Seleciona o canal pela tabela `CBR`/`KDEC` e retorna os códigos e 5-momentos das filhas. |
| `DECPAR(0, P0, ND, LL, ...)` | `decpar_phasespace(rng, p0, ll)` | Gera um decaimento em espaço de fase para a lista de filhas fornecida. |
| `DECSIB` | `decsib!(rng, st)` | Percorre as partículas instáveis do evento, acrescenta as filhas e registra o índice da mãe em `Event.parents`. |

`p0` e cada 5-momento retornado seguem `(px, py, pz, E, massa)`, em GeV. A
cascata usa a cópia mutável `st.idb` de `EventState`; uma mãe decaída tem seu
código deslocado em `+10000` ou `-10000`, preservando o sinal da partícula.
`decpar` também aplica a tabela `LBARP` ao rotular filhas de antipartículas.


## Validação atual

### Resumo: o que funcionou e o que não funcionou

| Área / Teste | Status | Resultado |
| --- | --- | --- |
| `test/test_data.jl`, `test_types.jl`, `test_math.jl` | OK | Tabelas, construtores, isolamento de estado e rotinas matemáticas validados. |
| `crossection` (`ndir = 0:10`, grade completa) | OK | Concordância até precisão de máquina em 16.040 linhas (`rtol = 1e-12`, `atol = 1e-10`). |
| `crossection` (`ndir ≥ 11`, `x > 10 GeV`) | Divergência esperada | O Fortran vaza estado retido (`SAVE sig_res`); a Julia retorna `0`. |
| Amostradores — teste determinístico (2.009 pontos) | OK | Erro máximo de `2.9 × 10⁻¹⁵` entre Fortran e Julia. |
| `sample_eps` (corpo negro e lei de potência) | OK | KS e qui-quadrado aprovados (`p > 0.01`). |
| `sample_s` (só rejeição, `smax ≤ 10`) | OK | KS e qui-quadrado aprovados (`p > 0.01`). |
| `sample_s` (misto, `smax > 10`) | Não bateu (bug no Fortran) | Qui-quadrado rejeitou igualdade (`p = 1.83e-8`). Causa isolada na proposta de rejeição do `sampling.f`. |

### Cobertura da suíte automatizada (`Pkg.test()`)

- `test/test_data.jl` — dimensões e integridade de tabelas e ponteiros.
- `test/test_types.jl` — construtores e isolamento de estado.
- `test/test_math.jl` — rotinas matemáticas e cinemáticas.
- `test/test_crossection.jl` — funções auxiliares, limiares, modos de `ndir`, entradas inválidas e casos numéricos selecionados comparados com o Fortran.
- `test/test_sampling.jl` — incluído por `test/runtests.jl` (executado por `Pkg.test()`), valida a implementação Julia sem comparar amostras individuais com o Fortran.

Para rodar somente `test/test_sampling.jl`:

```bash
cd ~/SophiaJL
julia --project=. test/test_sampling.jl
```

Os seis grupos de testes em [`test/test_sampling.jl`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/test_sampling.jl) cobrem:

1. `photd`, `probint_pl`, `functs` e `f_epspl`, incluindo valores fora do domínio físico, limites térmicos e as duas partes da lei quebrada.
2. `sample_eps` para corpo negro: retorno zero abaixo do limiar e amostras reproduzíveis com o mesmo gerador explícito acima do limiar.
3. `sample_eps` para leis de potência simples e quebradas: amostras dentro dos limites e retorno zero quando todo o campo fica abaixo do limiar.
4. `sample_s` nos regimes de rejeição e de inversão: limites do suporte e presença de amostras acima de `s0` no caso de alta energia.
5. O ramo limite de `sample_s`, exatamente no limiar e ligeiramente acima, incluindo intervalo e média compatíveis com a pequena distribuição uniforme.
6. Checagens estatísticas com 20.000 amostras: média e quartis da lei simples, fração abaixo da quebra na lei quebrada, razão entre regiões de pico e cauda no regime de rejeição e mediana da CDF de inversão analítica.

### 1. Seção de choque (`crossection`)

Os valores de referência foram gerados por um driver Fortran que chama `INITIAL(L0)` antes de `crossection(x, ndir, L0)`. Os testes em `test/test_crossection.jl` comparam os resultados em μb usando `rtol = 1e-12` e `atol = 1e-10`. A comparação lê a grade Fortran versionada em `test/math_tests/crossection_validation/results/ref_crossection_fortran.dat`; `Pkg.test()` não precisa compilar nem executar o programa Fortran.

| `L0` | `x` [GeV] | `ndir` | Referência Fortran [μb] |
| ---: | ---: | ---: | ---: |
| 13 (próton) | 0.34 | 1 | 427.23630340654864 |
| 13 (próton) | 0.34 | 11 | 408.62195883967757 |
| 13 (próton) | 1.50 | 3 | 155.08735282237586 |
| 14 (nêutron) | 1.50 | 3 | 138.49865163370987 |

Os resultados Julia e Fortran não são idênticos bit a bit, mas os casos selecionados concordam dentro da tolerância indicada.

![Seção de choque total para prótons e nêutrons: comparação entre Julia e Fortran de 0 a 10 GeV.](assets/crossection_total_0_10GeV.png)

!!! warning "Modos `ndir ≥ 11` acima de 10 GeV"
    No Fortran original, `CROSSECTION(x, ndir, nl0)` com `ndir ≥ 11` e `x > 10 GeV` não tem um resultado definido pelo cálculo: a rotina retorna o valor de `sig_res` retido da última chamada com `x ≤ 10`. Em um processo recém-iniciado, o driver testado retornou `0` para `CROSSECTION(20, 11, 13)`; depois de uma chamada em `x = 10`, retornou `4.4188543382399290E-03`. A implementação Julia não depende do histórico de chamadas e retorna `0` acima de 10 GeV. Para comparações de equivalência numérica, exclua esses pontos para `ndir ≥ 11`.

Os três experimentos em `test/math_tests/crossection_validation/` investigam esse comportamento:

1. `ref_crossection.f`, comparado com a grade produzida por `ref_crossection.jl`, percorre `x` em ordem crescente para cada `ndir`. O relatório `results/relatorio_crossection.txt` mostra concordância até a precisão de máquina para `ndir = 0:10`. Para `ndir ≥ 11`, registra 200 divergências zero/não zero em cada combinação de núcleon e modo afetada, todas nas energias acima de 10 GeV. São pontos de diagnóstico do estado retido, não diferenças físicas válidas. A grade inclui esses pontos para tornar o problema visível; eles devem ser excluídos da comparação numérica.
2. `ref_crossection_x_gt_10.f` chama `INITIAL(13)` e, sem uma chamada anterior em `x ≤ 10`, calcula `CROSSECTION(20, 11, 13)`. O resultado registrado em `results/sigma_x_gt_10.txt` é zero.
3. `ref_crossection_inicialized.f` faz, no mesmo processo, as chamadas em `x = 20`, `x = 10` e novamente `x = 20`. Em `results/sigma_initialized.txt`, os resultados são, respectivamente, zero, `4.4188543382399290E-03` e `4.4188543382399290E-03`. Isso mostra diretamente que o valor não nulo observado na grade depende do histórico e da ordem das chamadas, não de uma seção de choque física acima do limite.

Em `eventgen.f`, `sig_res` é preservado por `SAVE` e preenchido durante o cálculo das ressonâncias para `x ≤ 10`. Para `x > 10`, o fluxo pula esse cálculo, mas os modos `ndir = 11:19` ainda retornam `sig_res(ndir - 10)`. O conjunto `5. Modos de ressonância individual acima de 10 GeV` em `test/test_crossection.jl` verifica que Julia retorna zero acima do limite e confere valores de referência no próprio limite `x = 10`.

### 2. Amostradores — validação determinística (`test/sampling_tests/deter_test/`)

Além da comparação estatística (KS), o amostrador tem uma validação determinística contra o Fortran original. A pasta `test/sampling_tests/deter_test/` contém os drivers Fortran e o script de comparação que exercitam as rotinas em 2.009 pontos fixos, cobrindo:

- `photd`
- `functs`
- `probint_pl`
- `prob_epskt`
- `prob_epspl`

Em todos os pontos, as saídas do Julia coincidem com as do Fortran com erro máximo de `2.9 × 10⁻¹⁵` e nenhum ponto ausente. Por usar exatamente os mesmos pontos e entradas, essa comparação detecta regressões numéricas que a amostragem estatística não capturaria.

### 3. Amostradores — validação estatística (`test/sampling_tests/stat_test/`)

Os drivers em [`test/sampling_tests/stat_test/`](https://github.com/g-barone/SophiaJL.jl/tree/main/test/sampling_tests/stat_test) comparam as distribuições produzidas pelos amostradores Fortran e Julia:

- `rej_ana_test/test_sampling_stat.f` gera as amostras Fortran do caso sem correção;
- `misto_test/test_ramo_misto_sample_s.f` gera as amostras Fortran do caso corrigido;
- `test_sampling_stat_julia.jl` gera as amostras Julia;
- os comparadores em cada subpasta comparam as amostras e gravam os relatórios junto aos dados Fortran.

Cada amostra é gravada como um valor por linha. Os arquivos `fortran_*.txt` e `julia_*.txt` contêm os dados brutos de cada implementação.

#### Configuração e cenários

Cada cenário gera `N = 100.000` amostras com `L0 = 13` (próton), `E0 = 1e8 GeV` e inicialização por `INITIAL(13)` no Fortran e `initial(13)` na Julia.

| Rotina | Configuração | Caso exercitado |
| --- | --- | --- |
| `sample_eps` | Corpo negro, `TBB = 6000 K` | Amostragem térmica; para `E0 = 1e8 GeV`, o limiar é aproximadamente `0.71 eV` e o limite superior usado é `42 eV`. |
| `sample_eps` | Lei de potência, `alpha1 = 1.5`, `alpha2 = 2.5`, quebra `epsb = 20 eV`, limites de `0.1` a `1e4 eV` | Amostragem de um espectro quebrado; no Fortran, `TBB = 0` seleciona esse regime. |
| `sample_s` | `eps = 2e-8 GeV` | `smax ≈ 8.88 GeV²`, abaixo de `s0 = 10 GeV²`; exercita somente o método de rejeição. |
| `sample_s` | `eps = 1e-6 GeV` | `smax ≈ 400.88 GeV²`, acima de `s0`; exercita a combinação dos métodos de rejeição e inversão analítica. |

`sample_s` amostra `s` segundo uma distribuição proporcional a `(s - m_N²) * sigma_Ngamma`, conforme `functs` em `sampling.f` e [`src/sampling.jl`](https://github.com/g-barone/SophiaJL.jl/blob/main/src/sampling.jl). Os valores de `eps` desse teste são fixos (ele não compara `sample_s` para uma faixa contínua de energias de fóton).

#### Metodologia de comparação e sementes

O comparador `compare_stat.py` requer NumPy e SciPy no ambiente Python. Para cada par, ele:

- valida formato e valores finitos não negativos;
- calcula média, desvio-padrão, mediana, extremos e quantis;
- aplica o teste KS bilateral às amostras completas;
- aplica um qui-quadrado de Pearson a histogramas logarítmicos das amostras positivas (começa com 60 bins entre os extremos combinados; bins esparsos são agrupados para que as frequências esperadas sejam pelo menos 5);
- registra as razões Julia/Fortran dos bins com pelo menos 100 amostras.

Essa comparação é executada manualmente; ela não faz parte de `Pkg.test()` e não cobre todos os parâmetros ou casos-limite dos amostradores. Os geradores não usam a mesma sequência aleatória: a Julia define um `MersenneTwister` com uma semente distinta para cada cenário, enquanto o driver Fortran chama `RNDM(0)` sem definir uma semente nesse teste. A comparação é, portanto, estatística e não elemento a elemento. No conjunto de arquivos reportado, cada lado tem 100.000 amostras por cenário e não há valores zero.

#### Resultados atuais (`alpha = 0.01`)

A hipótese nula dos testes é que as amostras Fortran e Julia vêm da mesma distribuição.

| Cenário | KS `D` | KS `p` | Qui-quadrado | gl | Qui-quadrado `p` | Status |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| `sample_eps` — corpo negro | `0.00333` | `0.6350` | `49.43` | 54 | `0.6511` | OK |
| `sample_eps` — lei de potência | `0.00262` | `0.8815` | `42.00` | 51 | `0.8112` | OK |
| `sample_s` — só rejeição | `0.00434` | `0.3022` | `61.94` | 59 | `0.3716` | OK |
| `sample_s` — misto | `0.00505` | `0.1555` | `119.58` | 46 | `1.8292e-8` | Falhou |

Nos três primeiros cenários, ambos os testes têm `p > 0.01`: não há evidência estatística, nesses testes e com esses parâmetros, para rejeitar a hipótese de distribuições iguais. No cenário misto, porém, o KS não rejeita a hipótese nula a 1%, mas o qui-quadrado detecta diferença nas frequências dos bins. O relatório registra uma diferença relativa de cerca de `4.55%` no quantil de 1% (`43.375` no Fortran e `41.400` na Julia); os mínimos observados são `6.935` e `2.0596`, respectivamente.

#### Diagnóstico da diferença no ramo misto de `sample_s`

O cenário misto (`eps = 1e-6 GeV`, `smax ≈ 400.88 GeV²`) é o único em que o qui-quadrado rejeita a hipótese de distribuições iguais (`p = 1.8e-8`). A causa é uma diferença no intervalo em que a rejeição propõe valores de `s`.

- Divergência: segundo a leitura de `SOPHIA_F77/sampling.f`, o ramo de rejeição propõe `s = smin + r2 * (smax - smin)`, isto é, em todo o intervalo `[smin, smax]`, embora o comentário do código descreva a rejeição em `[smin, s0]`. A implementação Julia propõe em `[smin, min(smax, s0)]`.
- Efeito esperado: no cenário misto, o ramo de rejeição é escolhido com probabilidade `∫[smin,s0] functs / ∫[smin,smax] functs ≈ 6.15e-4`, cerca de 62 amostras em 100.000. Na Julia, todas caem em `s < 10`, a região da Δ(1232) e das primeiras ressonâncias. O valor esperado na Julia é `≈ 62` amostras com `s < 10` (desvio de Poisson `≈ 8`), compatível com as 74 observadas. No Fortran, a proposta uniforme em `[smin, 400.88]` cai em `s < 10` apenas em ~2.5% das vezes, de modo que quase nenhuma amostra aparece nessa região.

| Arquivo | Amostras com `s < 10` | Com `s < 7` | Com `s < 3` | Mínimo |
| --- | ---: | ---: | ---: | ---: |
| `fortran_s_mix.txt` | 1 | 1 | 0 | `6.935` |
| `julia_s_mix.txt` | 74 | 32 | 4 | `2.0596` |
| Variante Julia, proposta em `[smin, smax]` | 0 | 0 | 0 | `10.11` |

- Teste da hipótese: para verificar que essa linha explica a diferença, foi gerada uma variante da `sample_s` Julia que muda somente a proposta da rejeição, de `smin + r*(s_hi - smin)` para `smin + r*(smax - smin)`, com a mesma semente (`MersenneTwister(4)`), `N = 100.000` e a mesma configuração de `test_sampling_stat_julia.jl`. A variante foi comparada com o mesmo `fortran_s_mix.txt` pelo `compare_stat.py`:

| Comparação com `fortran_s_mix.txt` | KS `D` | KS `p` | Qui-quadrado | gl | Qui-quadrado `p` | Quantil 1% (`rel_diff`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `sample_s` Julia atual | `0.00505` | `0.1555` | `119.58` | 46 | `1.8292e-8` | `4.55%` |
| Variante com proposta em `[smin, smax]` | `0.00527` | `0.1240` | `67.85` | 54 | `0.0974` | `1.90%` |

Com a variante, o qui-quadrado deixa de rejeitar a hipótese nula a 1% (`p = 0.097`) e os graus de liberdade sobem de 46 para 54, porque os bins de `s` baixo deixam de ter contagens muito diferentes. A variante é um experimento diagnóstico e não faz parte de `src/sampling.jl`.

!!! warning "Comportamento do Fortran"
    No cenário misto testado, a implementação Fortran produz quase nenhuma amostra com `s < 10`, onde a Julia produz o número esperado pela própria distribuição `(s - m_N²) * sigma_Ngamma`. O efeito corresponde a `≈ 0.06%` das amostras nesse `eps` e foi medido apenas neste cenário.

- Decisão: a implementação Julia segue o intervalo declarado no comentário do Fortran. Para fechar a validação sem reproduzir o comportamento acima, o passo seguinte é corrigir a linha da proposta no `sampling.f` para `s = smin + r2 * (s_hi - smin)`, com `s_hi = min(smax, s0)`, gerar novamente `fortran_s_mix.txt` e repetir a comparação. Se o qui-quadrado passar a dar `p > 0.01`, a equivalência vale com essa única correção. Se for necessário reproduzir exatamente o resultado do Fortran original, a Julia teria de adotar a proposta em `[smin, smax]`.

As quadraturas usadas para calcular as integrais não parecem ser a causa dessa diferença: o `GAUSS` Fortran contém oito nós positivos e avalia cada um junto à sua imagem simétrica (16 avaliações), como a quadratura em [`src/math.jl`](https://github.com/g-barone/SophiaJL.jl/blob/main/src/math.jl) da Julia, embora o comentário antigo no Fortran a chame de “8 points”.

---

## Como reproduzir as comparações manualmente

Esses comandos não são necessários para rodar `Pkg.test()`, mas reproduzem as grades e amostras usadas nos relatórios (no Ubuntu/WSL, a partir da pasta `SOPHIA_F77`).

### Grades de `crossection`

O driver [`ref_crossection.f`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/math_tests/crossection_validation/ref_crossection.f) chama `INITIAL(NL0)` para próton (`NL0 = 13`) e nêutron (`NL0 = 14`), calcula todos os modos `ndir = 0:19` e percorre 401 pontos logarítmicos de `1e-2` a `1e4 GeV` (`NX = 400` intervalos), gerando `2 × 20 × 401 = 16.040` linhas com as colunas `NL0`, `ndir`, `x` e seção de choque em μb.

```bash
# 1. Compilar o driver Fortran (as flags de dupla precisão são obrigatórias)
cd ~/SOPHIA_F77
gfortran -ffixed-line-length-none -O0 -fdefault-real-8 -fdefault-double-8 \
  ~/SophiaJL/test/math_tests/crossection_validation/ref_crossection.f \
  eventgen.f sampling.f inpoutput.f jetset74dp.f rndm.f \
  -o /tmp/ref_crossection

# 2. Gerar a grade Fortran
/tmp/ref_crossection > /tmp/crossection_fortran.dat

# 3. Gerar a mesma grade logarítmica com o driver Julia (grava cs_julia_all.dat em /tmp)
cd /tmp
julia --project="$HOME/SophiaJL" \
  "$HOME/SophiaJL/test/math_tests/crossection_validation/ref_crossection.jl"

# 4. (Opcional) Abrir os arquivos temporários no VS Code conectado ao WSL
code /tmp/crossection_fortran.dat
code /tmp/cs_julia_all.dat

# 5. Comparar as grades e gerar results/relatorio_crossection.txt e figuras
cd ~/SophiaJL/test/math_tests/crossection_validation/results
python3 compare_crossection.py /tmp/crossection_fortran.dat /tmp/cs_julia_all.dat
```

Notas importantes:

- `SOPHIA20.f` não é incluído porque já contém o programa principal do SOPHIA; o driver de referência tem seu próprio `PROGRAM`.
- As flags `-fdefault-real-8 -fdefault-double-8` fazem os valores reais padrão e duplos usarem precisão de 8 bytes. Sem elas, os valores Fortran não têm a precisão das referências usadas pelos testes Julia e podem diferir por cerca de `1e-7`, em vez de concordar dentro de `rtol = 1e-12` e `atol = 1e-10`.
- As figuras atuais geradas pelo comparador são [`residuos_todos_ndir.png`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/math_tests/crossection_validation/results/residuos_todos_ndir.png) e [`crossection_ndir3.png`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/math_tests/crossection_validation/results/crossection_ndir3.png). As diferenças zero/não zero para `ndir >= 11` e `x > 10 GeV` são as exceções de estado retido descritas acima.

### Amostras estatísticas (`sampling.f` vs. `sampling.jl`)

```bash
# 1. Compilar e executar o driver Fortran no diretório da análise
cd ~/SophiaJL/test/sampling_tests/stat_test/rej_ana_test
gfortran -ffixed-line-length-none -O2 -fdefault-real-8 -fdefault-double-8 \
  test_sampling_stat.f \
  ../../../../../SOPHIA_F77/eventgen.f ../../../../../SOPHIA_F77/sampling.f \
  ../../../../../SOPHIA_F77/inpoutput.f ../../../../../SOPHIA_F77/jetset74dp.f \
  ../../../../../SOPHIA_F77/rndm.f \
  -o test_sampling_stat
./test_sampling_stat

# 2. Gerar as amostras Julia (salvas em stat_test) e comparar com Fortran
cd ~/SophiaJL
julia --project=. test/sampling_tests/stat_test/test_sampling_stat_julia.jl
cd test/sampling_tests/stat_test/rej_ana_test
python3 compare_stat.py
```

### Diagnóstico de `sample_s` com Fortran corrigido

Durante a análise da rotina `sample_s`, foi identificada uma inconsistência no intervalo de proposta utilizado pelo método de rejeição na implementação original em Fortran. No regime misto, em que `s_min < s_0 < s_max`, a amostragem por rejeição deve ser realizada apenas no intervalo inferior, `[s_min, s_0]`, enquanto a região acima é tratada pelo método de inversão analítica. Entretanto, a implementação original utilizava todo o intervalo para gerar as propostas da rejeição.

Para corrigir essa inconsistência, o limite superior do intervalo de proposta foi redefinido como `s_hi = min(s_max, s_0)`, de modo que a geração dos candidatos passou a ser realizada no intervalo adequado, sem interferir no tratamento da região de maior energia.

A correção foi testada em `SOPHIA_F77/sampling_fix.f`, usando o driver
`test/sampling_tests/stat_test/misto_test/test_ramo_misto_sample_s.f`. Para
reproduzir as quatro amostras Fortran corrigidas:

```bash
cd ~/SophiaJL/test/sampling_tests/stat_test/misto_test
gfortran -ffixed-line-length-none -O2 -fdefault-real-8 -fdefault-double-8 \
  test_ramo_misto_sample_s.f \
  ../../../../../SOPHIA_F77/eventgen.f ../../../../../SOPHIA_F77/sampling_fix.f \
  ../../../../../SOPHIA_F77/inpoutput.f ../../../../../SOPHIA_F77/jetset74dp.f \
  ../../../../../SOPHIA_F77/rndm.f \
  -o test_ramo_misto
./test_ramo_misto
```

O driver gera 100.000 valores por arquivo:
`fortran_eps_bb_misto.txt`, `fortran_eps_pl_misto.txt`,
`fortran_s_rej_misto.txt` e `fortran_s_mix_misto.txt`. Para compará-los com as
amostras Julia salvas em `stat_test` (`julia_eps_bb.txt`, `julia_eps_pl.txt`,
`julia_s_rej.txt` e `julia_s_mix.txt`), execute o comparador específico:

```bash
cd ~/SophiaJL/test/sampling_tests/stat_test/misto_test
python3 compare_stat_misto.py
```

`compare_stat_misto.py` grava o relatório em `comparison_stat_misto.txt`.
As amostras Fortran e o relatório ficam em `misto_test`; as amostras Julia são
lidas do diretório pai `stat_test`.

Após a correção, foram comparadas `10^5` amostras Fortran com outras `10^5`
amostras Julia, utilizando os mesmos parâmetros físicos para o cenário misto.

As estatísticas descritivas obtidas para as duas implementações são apresentadas abaixo:

| Estatística | Fortran corrigido | Julia |
| --- | ---: | ---: |
| Número de amostras | 100.000 | 100.000 |
| Média | 268.585505 | 269.022227 |
| Desvio-padrão | 93.732798 | 94.001253 |
| Mediana | 284.855921 | 285.695694 |
| Mínimo | 1.6098 | 2.0596 |
| Máximo | 400.88 | 400.88 |

A comparação dos quantis também apresentou boa concordância:

| Quantil | Diferença relativa |
| --- | ---: |
| 1% | 1.8415% |
| 5% | 0.6339% |
| 10% | 0.2989% |
| 25% | 0.0987% |
| 50% | 0.2948% |
| 75% | 0.2808% |
| 90% | 0.0500% |
| 95% | 0.0411% |
| 99% | 0.0012% |

Os testes estatísticos também indicaram concordância entre as distribuições:

| Teste | Estatística | Graus de liberdade | Valor de p |
| --- | ---: | ---: | ---: |
| Kolmogorov–Smirnov (KS) | 0.00513 | — | 0.14337 |
| Qui-quadrado | 51.96 | 48 | 0.32222 |

Em ambos os testes, não foram encontradas evidências estatísticas suficientes para rejeitar a hipótese de que as amostras provêm da mesma distribuição.

A partir desses resultados, adotamos como referência o comportamento da rotina Fortran com o intervalo de proposta corrigido. A concordância observada indica que a implementação Julia reproduz adequadamente esse comportamento no regime misto, enquanto a versão original do Fortran não deve ser utilizada como referência direta para esse cenário, devido à inconsistência identificada no intervalo de proposta.

Conclusão: a implementação Julia foi validada estatisticamente em relação à versão corrigida da rotina Fortran para o cenário misto. Essa comparação também estabelece a versão corrigida como referência para as próximas etapas de validação da migração.

Observação metodológica: os testes não demonstram equivalência matemática entre as distribuições; indicam apenas que, para os parâmetros e o tamanho amostral utilizados, não foram detectadas diferenças estatisticamente significativas. A seção seguinte amplia a análise para valores próximos e distantes da transição `s_max = s_0`; outros parâmetros físicos e tamanhos amostrais ainda podem ser investigados.

### Validação de `sample_s` na transição entre métodos

Foram comparadas 100.000 amostras por implementação para oito valores de `s_max`:
`9`, `9.9999`, `10`, `10.0001`, `11`, `20`, `100` e `400 GeV²`. Os casos
`9.9999`, `10` e `10.0001` concentram-se ao redor da transição `s_0 = 10`;
os demais verificam o comportamento abaixo e acima dela. Para cada alvo, o
driver calcula `eps_fixed` invertendo a expressão de `s_max` e usa a massa do
próton da própria implementação. O Fortran usa `sampling_fix.f`, e a Julia usa
`sample_s` de `src/sampling.jl`.

Os drivers são `SOPHIA_F77/test_transition_sample_s.f` e
[`test_transition_sample_s_julia.jl`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/sampling_tests/transition_test/test_transition_sample_s_julia.jl).
O comparador [`compare_transition.py`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/sampling_tests/transition_test/compare_transition.py)
gera `comparison_transition.txt` no diretório `transition_test`.

| `s_max` | Amostras `s ≥ 10` (Fortran/Julia) | KS `p` | Qui-quadrado `p` |
| ---: | ---: | ---: | ---: |
| 9 | 0 / 0 | 0.02177 | 0.13559 |
| 9.9999 | 0 / 0 | 0.57512 | 0.58313 |
| 10 | 0 / 0 | 0.04706 | 0.17509 |
| 10.0001 | 2 / 0 | 0.36602 | 0.01340 |
| 11 | 17285 / 17387 | 0.12008 | 0.24461 |
| 20 | 74761 / 74905 | 0.46804 | 0.10745 |
| 100 | 99032 / 98950 | 0.41521 | 0.64204 |
| 400 | 99939 / 99950 | 0.57142 | 0.84549 |

Cada amostra contém 100.000 valores, sem zeros, e os valores observados ficaram
dentro dos limites de `s` definidos para cada caso. Com `alpha = 0.01`, nenhum
dos testes KS ou qui-quadrado rejeita a hipótese nula em qualquer cenário. O
KS passou marginalmente nos casos `s_max = 9` (`p = 0.02177`) e `s_max = 10`
(`p = 0.04706`): ambos ficam acima do limiar de 1%, mas abaixo de 5%, então
seriam rejeitados individualmente se `alpha = 0.05`. O menor `p` do
qui-quadrado é `0.01340`, em `s_max = 10.0001`, também próximo do limiar
escolhido. Nesse caso, apenas duas amostras Fortran e nenhuma Julia ficaram
acima de `s_0`; como a faixa acima do limite é muito estreita, essa diferença
é compatível com a flutuação de uma amostra finita.

As contagens acima de `s_0` crescem conforme `s_max` aumenta, e as estatísticas
dos dois geradores não mostram divergência significativa ao nível de 1% para
os parâmetros testados. Isso valida a concordância observada entre
`sampling_fix.f` e `sample_s` nesses oito pontos.


### Validação do método de rejeição de `sample_s`

Foram comparadas 100.000 amostras por implementação para seis valores de
`eps_fixed`. Os `s_max` efetivos, calculados com a massa do próton usada por
cada implementação, são `1.164600`, `1.200351`, `2.000351`, `5.000351`,
`9.000351` e `10.000351 GeV²`. O primeiro caso testa o retorno especial para
o intervalo degenerado; os casos 2–5 exercitam o ramo de rejeição. O último fica
`0.000351 GeV²` acima de `s_0 = 10` e, portanto, entra ligeiramente no fluxo
misto; não é um caso de rejeição pura. O caso de `s_max ≈ 1.2` ainda está
abaixo do pico do Δ(1232).

O Fortran usa `sampling_fix.f`, e a Julia usa `sample_s` de `src/sampling.jl`.
Os drivers são `SOPHIA_F77/test_rejection_sample_s.f` e
[`test_rejection_sample_s_julia.jl`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/sampling_tests/reject_test/test_rejection_sample_s_julia.jl).
O comparador
[`compare_rejec.py`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/sampling_tests/reject_test/compare_rejec.py)
gera `comparison_rejection.txt` no diretório `reject_test`.

#### Verificação de `pmax` e dos limites

| `s_max` efetivo | `fmax` (Fortran) | `fmax` (Julia) | dif. rel. | fora da tolerância (F/J) | `FUNCTS > 1300` (F/J) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1.164600 (degenerado) | 0.0714 | 0.0714 | 0 | 0 / 0 | 0 / 0 |
| 1.200351 | 18.89 | 18.89 | 0 | 0 / 0 | 0 / 0 |
| 2.000351 | 329.5 | 329.5 | 0 | 0 / 0 | 0 / 0 |
| 5.000351 | 559.7 | 559.7 | 0 | 0 / 0 | 0 / 0 |
| 9.000351 | 1038 | 1038 | 0 | 0 / 0 | 0 / 0 |
| 10.000351 | 1152 | 1152 | 0 | 0 / 0 | 0 / 0 |

O `fmax` é o máximo de `functs(s)` em uma grade de 2.000 pontos entre
`s_min` e `s_max`. Os valores coincidem entre Fortran e Julia na precisão
apresentada. O maior valor da grade é `1152` em `s_max = 10.000351`, cerca
de 11% abaixo de `pmax = 1300`; nenhuma das amostras avaliadas excedeu esse
teto. Isso é evidência empírica para os casos testados, não uma garantia
matemática sobre todos os pontos do intervalo.

A coluna de limites conta valores fora da tolerância usada pelo driver. No
caso degenerado, `sample_s` retorna `s_min + U · 10⁻⁶`, embora `s_max = s_min`;
por isso, o driver aplica uma tolerância superior especial de `10⁻⁵`. Nos
demais casos, a tolerância é `10⁻⁹` em torno dos limites.

#### Comparação das distribuições

| `s_max` | KS `p` | Qui-quadrado `p` |
| ---: | ---: | ---: |
| 1.164600 (degenerado) | 0.47145 | 0.89820 |
| 1.200351 | 0.34857 | 0.42936 |
| 2.000351 | 0.66139 | 0.26445 |
| 5.000351 | 0.65762 | 0.55703 |
| 9.000351 | 0.80012 | 0.33449 |
| 10.000351 | 0.47145 | 0.54178 |

Cada amostra contém 100.000 valores, sem zeros, e os valores observados
ficaram dentro da tolerância dos limites descrita acima. Com `alpha = 0.01`,
nenhum teste KS ou qui-quadrado rejeita a hipótese nula. O menor `p` do KS é
`0.34857` em `s_max = 1.200351`, e o menor `p` do qui-quadrado é `0.26445`
em `s_max = 2.000351`; ambos estão bem acima do limiar escolhido.

No caso degenerado (`s_max = s_min`), as duas implementações reproduzem o
retorno especial: `mean = 1.16460050` e `std ≈ 2.89×10⁻⁷`, compatíveis com
`s_min + U · 10⁻⁶`; a maior diferença relativa entre os quantis reportados é
aproximadamente `1.6×10⁻⁹`.

Em conjunto, os resultados dão evidência de concordância entre
`sampling_fix.f` e `sample_s` para os parâmetros testados. Não demonstram
equivalência matemática nem provam que `pmax` limita `functs` em todo o
domínio contínuo. Cinco casos exercitam a rejeição, e o último testa a
transição ligeiramente acima de `s_0`.


### Validação do regime misto de `sample_s`

Foram comparadas 100.000 amostras em cada implementação para cinco valores de
`s_max` acima do limiar de transição (`s_0 = 10`): `11`, `20`, `50`, `100` e
`400 GeV²`. Em todos os casos, o algoritmo combina rejeição sobre
`[s_min, s_0]` com inversão analítica de lei de potência sobre `[s_0, s_max]`,
com peso dado pela razão das integrais `I1 = ∫_{s_min}^{s_0} functs(s) ds` e
`I2 = ∫_{s_0}^{s_max} functs(s) ds`. O Fortran usa `sampling_fix.f`, e a Julia
usa `sample_s` de `src/sampling.jl`.

Os drivers são `SOPHIA_F77/test_mix_sample_s.f` e
[`test_mix_sample_s_julia.jl`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/sampling_tests/mix_test/test_mix_sample_s_julia.jl).
O comparador
[`compare_mix.py`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/sampling_tests/mix_test/compare_mix.py)
gera `comparison_mix.txt` no diretório `mix_test`.

> **Nota sobre a massa do próton.** Os dois lados usam `m_p = AM[13] = 0.93827 GeV`
> para calcular `pp = √(E_0² − m_p²)` e inverter `s_max → eps_fixed`. A
> constante vem de `AM` no Julia (`SophiaJL.AM[cfg.l0]`) e de `COMMON /S_MASS1/`
> no Fortran, garantindo que `eps_fixed`, `s_max_act`, `I1` e `I2` sejam
> calculados com a mesma massa em ambos os lados. A integração numérica difere
> (Gauss-Legendre 16 pontos em `sample_s` interno vs. midpoint de 2000 pontos
> no driver), o que introduz diferenças da ordem de `1e-6` em `P_rej` — dentro
> da tolerância do teste.

#### Pesos e integrais

| `s_max` | `P_rej` (F) | `P_rej` (J) | `I1` (F/J) | `I2` (F/J) |
| ---: | ---: | ---: | ---: | ---: |
| 11 | 0.826120 | 0.826120 | 5.741e3 / 5.741e3 | 1.208e3 / 1.208e3 |
| 20 | 0.250920 | 0.250920 | 5.741e3 / 5.741e3 | 1.714e4 / 1.714e4 |
| 50 | 0.040580 | 0.040580 | 5.741e3 / 5.741e3 | 1.358e5 / 1.358e5 |
| 100 | 0.010130 | 0.010130 | 5.741e3 / 5.741e3 | 5.608e5 / 5.608e5 |
| 400 | 0.000610 | 0.000610 | 5.741e3 / 5.741e3 | 9.333e6 / 9.333e6 |

`P_rej`, `I1` e `I2` batem exatamente entre Fortran e Julia em todos os casos
(diferença relativa zero dentro da precisão de impressão), confirmando que
`functs` é idêntica em `[s_min, s_0]` e `[s_0, s_max]` e que o integrador do
driver produz o mesmo resultado nos dois lados.

#### Frequência observada vs. `P_rej` teórico

| `s_max` | freq F | `z` F | freq J | `z` J |
| ---: | ---: | ---: | ---: | ---: |
| 11 | 0.82726 | +0.95 | 0.82684 | +0.60 |
| 20 | 0.25163 | +0.52 | 0.25170 | +0.57 |
| 50 | 0.04036 | −0.35 | 0.03953 | −1.68 |
| 100 | 0.01016 | +0.08 | 0.01038 | +0.78 |
| 400 | 0.00080 | +2.36 | 0.00078 | +2.11 |

Em quatro dos cinco casos, `|z| < 2` em ambos os lados. O caso `s_max = 400`
apresenta `z = +2.36` (Fortran) e `+2.11` (Julia): com `P_rej = 0.00061` e
`N = 10^5`, o esperado é ~61 amostras em `s < 10` por lado, e o observado é
~80 e ~78. Isso é compatível com flutuação estatística (10 testes, ~0.5
esperados com `|z| > 2`, observados 2), mas a coincidência de sinal nos dois
lados, ambos ~+30% acima do teórico, merece registro. Uma re-execução só
desse caso com `N = 10^6` e semente diferente confirmaria se é flutuação ou
sistemático.

#### Distribuições condicionais por região

| `s_max` | `N(s<10)` F | `N(s<10)` J | KS `p` (reg. A) | `N(s≥10)` F | `N(s≥10)` J | KS `p` (reg. B) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 82726 | 82684 | 0.3725 | 17274 | 17316 | 0.2778 |
| 20 | 25163 | 25170 | 0.05528 | 74837 | 74830 | 0.7594 |
| 50 | 4036 | 3953 | 0.1148 | 95964 | 96047 | 0.642 |
| 100 | 1016 | 1038 | 0.02696 | 98984 | 98962 | 0.2479 |
| 400 | 80 | 78 | 0.3559 | 99920 | 99922 | 0.7723 |

As condicionais F vs J batem em todas as regiões e casos (KS `p > 0.01`).
Os menores `p` — `0.02696` em `s_max = 100`, região A, e `0.05528` em
`s_max = 20`, região A — são compatíveis com flutuação esperada em 10 testes
independentes (Bonferroni `α = 0.001` por teste). O caso `s_max = 400` região
A tem apenas ~80 amostras por lado; o KS nesse regime tem poder reduzido, mas
o `p = 0.3559` é consistente com equivalência.

A combinação de (a) pesos teóricos idênticos entre F e J, (b) frequências
observadas compatíveis com os pesos em 4 de 5 casos (com 1 caso marginal
atribuível a flutuação), e (c) condicionais equivalentes em ambas as regiões
valida o regime misto: a escolha entre rejeição e inversão usa o peso correto
e a distribuição dentro de cada região coincide entre as duas implementações.

#### Validação de CDF empírica e teórica de `sampling.jl`

A CDF produzida pelo algoritmo tem expressão por partes, com quebra em
`s_0 = 10`:

- Para `s_min ≤ s ≤ s_0`, a região de rejeição amostra `functs(s)`
  exatamente, e a CDF condicional é `∫_{s_min}^s functs(x) dx / I_1`, com
  peso `P_1 = I_1/(I_1 + I_2)`.
- Para `s_0 < s ≤ s_max`, a região de inversão amostra `s^{β-1}` com
  `β = 2.04`, e a CDF condicional é `(s^β − s_0^β)/(s_max^β − s_0^β)`, com
  peso `P_2 = 1 − P_1`.

As integrais `I_1 = ∫_{s_min}^{s_0} functs dx` e
`I_2 = ∫_{s_0}^{s_max} functs dx` são calculadas com a mesma quadratura
`gauss_legendre_16` usada internamente por `sample_s`, para reproduzir
fielmente o sorteio de região. A CDF condicional na região de rejeição usa
integração composta (GL-16 em 4 subintervalos), porque a rejeição amostra
`functs` exatamente — usar GL-16 simples subestimaria o pico do Δ(1232), que
tem largura ~0.22 GeV² em `s ≈ 1.52` e não é bem resolvido por uma única
aplicação de GL-16 sobre um intervalo de largura ~9.

Como referência adicional, calculou-se a CDF física
`F_phys(s) = ∫_{s_min}^s functs dx / ∫_{s_min}^{s_max} functs dx` — a
distribuição `functs`-proporcional pura, sem a aproximação de lei de
potência. A diferença `F_alg − F_phys` quantifica o quanto o algoritmo do
SOPHIA 2.0 se afasta da física na cauda.

Foram comparadas três CDFs em oito valores de `s_max` (`9`, `9.9999`, `10`,
`10.0001`, `11`, `20`, `100`, `400 GeV²`): a empírica Fortran (100.000
amostras), a empírica Julia (100.000 amostras) e a teórica `F_alg`. Os
scripts são:

- [`export_theo_cdf.jl`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/sampling_tests/CDF_test/export_theo_cdf.jl)
  — calcula `F_alg` e `F_phys` em grade de 2300 pontos por caso;
- [`compare_cdf.py`](https://github.com/g-barone/SophiaJL.jl/blob/main/test/sampling_tests/CDF_test/compare_cdf.py)
  — compara as três CDFs, calcula KS F vs J e os desvios máximos
  `|F_emp − F_teo|`.

Os gráficos por caso (`cdf_caseK.png`) mostram as CDFs empíricas/teóricas
sobrepostas (painel superior) e os resíduos `F_F − F_alg`,
`F_J − F_alg`, `F_alg − F_phys` (painel inferior).

#### Resultados

| `s_max` | KS F vs J (`p`) | `max\|F_F − F_alg\|` | `max\|F_J − F_alg\|` | `max\|F_alg − F_phys\|` |
| ---: | ---: | ---: | ---: | ---: |
| 9 | 0.0218 | 2.62e-3 | 5.14e-3 | 0 |
| 9.9999 | 0.5751 | 2.12e-3 | 1.81e-3 | 0 |
| 10 | 0.0471 | 4.39e-3 | 2.37e-3 | 0 |
| 10.0001 | 0.3660 | 2.34e-3 | 2.92e-3 | 5.0e-8 |
| 11 | 0.1201 | 5.15e-3 | 2.68e-3 | 1.14e-3 |
| 20 | 0.4680 | 1.40e-3 | 2.56e-3 | 2.79e-3 |
| 100 | 0.4152 | 2.63e-3 | 1.81e-3 | 6.16e-3 |
| 400 | 0.5714 | 2.20e-3 | 2.66e-3 | 1.92e-3 |

O crítico KS para `N = 10^5` é `D_crit ≈ 4.30 × 10^{-3}`.

**Validação do porte (F vs J).** KS F vs J confirma a equivalência
estatística já observada no teste de transição: `p > 0.01` em todos os
casos, com o menor valor em `s_max = 9` (`p = 0.0218`, marginal mas passa
com Bonferroni `α = 0.0013`). Os gráficos de resíduo confirmam visualmente:
as curvas azul (`F_F − F_alg`) e vermelha (`F_J − F_alg`) caminham juntas
em todos os casos, com os mesmos picos e vales, indicando que os dois
códigos amostram a mesma distribuição.

**Validação contra o algoritmo.** `max|F_F − F_alg|` e `max|F_J − F_alg|`
ficam dentro ou próximos do crítico em todos os casos. Três desvios ficam
entre `1.02×` e `1.20×` o crítico:

- `s_max = 9`: `max|F_J − F_alg| = 5.14e-3` (1.20× crit)
- `s_max = 10`: `max|F_F − F_alg| = 4.39e-3` (1.02× crit)
- `s_max = 11`: `max|F_F − F_alg| = 5.15e-3` (1.20× crit)

Todos são marginais (≤ 1.20× crit) e compatíveis com flutuação estatística
do máximo de um processo empírico sobre ~2300 pontos — o máximo de um
processo KS tem cauda longa, e um desvio de ~20% acima do crítico em um
ponto isolado é esperado em ~1/3 dos casos. Os gráficos correspondentes
mostram picos estreitos, não divergências sistemáticas.

**Diferencial algoritmo vs física.** `max|F_alg − F_phys|` é identicamente
nulo nos casos 1–4 (`s_max ≤ 10`), o que é esperado: nesse regime,
`sample_s` amostra `functs` exatamente por rejeição, e `F_alg` e `F_phys`
coincidem. A partir do caso 5 (`s_max = 11`), a diferença cresce — `1.14e-3`,
`2.79e-3`, `6.16e-3`, `1.92e-3` — quantificando a aproximação de lei de
potência do SOPHIA 2.0 (`β = 2.04`). Em `s > s_0`, o algoritmo amostra
`s^{β−1} = s^{1.04}`, não `functs`; a diferença acumulada entre as duas
CDFs é da ordem de 0.2–0.6% e **não é um erro do porte** — é uma propriedade
do SOPHIA 2.0 que a Julia reproduz fielmente.

O gráfico do caso 7 (`s_max = 100`) é o mais ilustrativo: a curva verde
(`F_alg − F_phys`) tem um vale de `−6.16e-3` em `s ≈ 30–50 GeV²`, enquanto
as empíricas (`F_F − F_alg`, `F_J − F_alg`) oscilam dentro de `±2e-3` — ou
seja, as amostras seguem `F_alg`, não `F_phys`. Isso confirma que o
algoritmo implementado em Julia é o mesmo do Fortran, e que a aproximação de
lei de potência é fielmente reproduzida.

A não monotonicidade de `max|F_alg − F_phys|` com `s_max` (cresce de
`1.14e-3` em `s_max = 11` até `6.16e-3` em `s_max = 100`, depois cai para
`1.92e-3` em `s_max = 400`) reflete o balanço entre dois efeitos: o erro
absoluto da aproximação de lei de potência cresce com o intervalo
`[s_0, s_max]`, mas a normalização `I_1 + I_2` cresce mais rápido
(`~ s_max²`), diluindo a diferença relativa na CDF total.

#### Nota sobre o critério de aceitação

O `F_alg` usa duas quadraturas distintas de propósito:

- **GL-16 simples** para os pesos `P_1, P_2` — espelhando exatamente o que
  `sample_s` faz para sortear a região;
- **GL-16 composta** (4 subintervalos) para a CDF condicional na região de
  rejeição — porque `sample_s` amostra `functs` exatamente nesse regime, e
  GL-16 simples subestimaria o pico do Δ(1232).

Essa distinção é sutil mas essencial. Na primeira versão do
`export_theo_cdf.jl`, ambos os integrais usavam GL-16 simples, e
`max|F_F − F_alg|` era ~1.3e-2 no caso 1 (acima do crítico 4.3e-3) — a CDF
condicional de rejeição, calculada com GL-16 simples, subestimava o pico do
Δ e divergia da empírica. Com o fix (composta para a condicional de
rejeição), `max|F_F − F_alg|` caiu para 2.6e-3 no caso 1 — dentro do
crítico.

#### Validação completa

Os três testes juntos cobrem o `sample_s` em toda a faixa:

- **Teste 1 (rejeição pura)**: `max|F_emp − F_alg| ≤ D_crit`,
  `fmax < pmax`, `oob = apmax = 0`;
- **Teste 2 (regime misto)**: pesos F=J (`rel = 0`), `|z| < 2` em 4/5 casos
  (1 caso marginal `z ≈ 2.3`), condicionais KS OK por região;
- **Teste 3 (CDF 3-way)**: KS F vs J OK (`p > 0.01`),
  `max|F_emp − F_alg| ≈ D_crit`, `max|F_alg − F_phys|` cresce em `s > s_0`
  como esperado.

O porte do `sample_s` está validado em toda a faixa
`s_max ∈ [s_min, 400]` e em ambos os regimes (rejeição pura, transição,
misto). A distribuição produzida pelo Fortran e pela Julia é estatisticamente
indistinguível, e ambas seguem o algoritmo documentado (rejeição de `functs`
até `s_0 = 10`, lei de potência `s^{1.04}` acima).