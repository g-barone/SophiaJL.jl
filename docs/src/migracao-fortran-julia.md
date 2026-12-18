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

> Em Julia, `const` impede que uma variável global seja reassociada, mas não
> torna imutável o conteúdo de um vetor ou matriz. Use cópias mutáveis para
> dados que uma execução precisa alterar.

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
ponteiros. Os testes em `test/test_types.jl` cobrem os construtores e o
isolamento básico do estado. `Pkg.test()` confirma essas verificações, mas não
compara ainda os resultados físicos de uma simulação Julia com uma execução de
referência do Fortran.

## Próximas etapas da migração

O próximo passo é portar rotinas de cálculo gradualmente. Para cada rotina,
identifique as variáveis `COMMON` que ela lê ou altera, passe os dados
necessários por `SimulationConfig`, `EventState` ou argumentos explícitos, e
adicione um teste comparando resultados com uma entrada de referência Fortran.
