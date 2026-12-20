# Propagação de uma onda de cheia no rio São Francisco

Trabalho final de GA-033, LNCC. O estudo representa o trecho a jusante de Três
Marias até a seção de São Francisco (MG) por um canal unidimensional idealizado.
**Todos os parâmetros são sintéticos**, inclusive as distâncias. Os resultados
não constituem previsão de inundação, tempo de alerta ou estimativa calibrada
para o rio real.

## Guia ilustrado da implementação

O notebook [Da forma fraca à onda de cheia](guia_firedrake.ipynb) mostra como
as equações do artigo se traduzem em código. Com quatro elementos e cinco nós,
você pode visualizar as funções de base, acompanhar a montagem das matrizes
de massa, advecção e rigidez e conferir como a condição de Dirichlet altera
o sistema a cada passo. O guia compara as soluções do NumPy e do Firedrake
e termina com a simulação do rio e um teste de refinamento temporal.

Os gráficos e as saídas já estão salvos para leitura. A execução do notebook
é opcional e independente das tarefas de reprodução do artigo.

Para executar o guia pela primeira vez, rode estes comandos na pasta deste
README com o Pixi instalado. Eles criam um ambiente auxiliar para o kernel
do Jupyter que utiliza as bibliotecas do projeto.

```bash
pixi install --locked
pixi run --locked python -m venv --system-site-packages .pixi/guia
.pixi/guia/bin/python -m pip install ipykernel
```

No VS Code com a extensão Jupyter, abra `guia_firedrake.ipynb`, selecione
`.pixi/guia/bin/python` como kernel e execute as células em ordem com
`Shift + Enter`.

## Reprodução

Requer Linux x86-64, [Pixi](https://pixi.sh/latest/installation/) e acesso
à internet na primeira instalação. Testado com Ubuntu 22.04 e Pixi 0.87.0.
No diretório deste README, execute

```bash
pixi install --locked
pixi run --locked verificar
pixi run --locked estudo
```

A última tarefa inclui o caso-base e reproduz todas as comparações. Para rodar
somente o cenário principal, use `pixi run --locked simular`. O Pixi instala
Python 3.12, Firedrake 2026.10.0, PETSc e petsc4py 3.26.0, MPICH, HDF5
paralelo, compiladores, NumPy e Matplotlib. A primeira instalação compila o
Firedrake com as bibliotecas do ambiente. A primeira execução compila as formas
variacionais. As tarefas usam um processo e transporte UCX local.

Ao transferir para o repositório da disciplina, inclua os arquivos Python,
`guia_firedrake.ipynb`,
`parametros.toml`, `pixi.toml`, `pixi.lock`, `.gitignore` e este README.
O arquivo de versões permite recriar o ambiente. As pastas `.pixi/` e
`resultados/` são geradas localmente e ignoradas pelo Git.

## Modelo e discretização

A perturbação de nível w, em metros, satisfaz

$$
\partial_t w + c\,\partial_x w-D\,\partial_{xx}w=0,
\qquad w(x,0)=0,\quad w(0,t)=f(t),\quad \partial_x w(L,t)=0.
$$

O pulso é dado por $f(t)=A\sin^2(\pi t/\tau)$ entre zero e $\tau$ e vale
zero depois disso. O arquivo [parametros.toml](parametros.toml) controla o cenário.

| Grandeza | Valor de referência |
|---|---:|
| Comprimento e seção de observação | 450 km e 350 km |
| Celeridade e difusão | 1,5 m/s e 1.500 m²/s |
| Amplitude e duração do pulso | 1 m e 24 h |
| Tempo final e limiar de chegada | 120 h e 0,05 m |
| Malha uniforme e passo temporal | 450 elementos de 1 km e 300 s |

[modelo.py](modelo.py) resolve a forma variacional de Galerkin com elementos
contínuos P1, massa consistente e Euler implícito. Para $B=M+\Delta t(cC+DK)$,
o sistema dos nós livres $F$ em cada passo é

$$
 B_{FF}W_F^{n+1}=M_{FF}W_F^n+M_{F0}f(t_n)-B_{F0}f(t_{n+1}).
$$

O Firedrake impõe a entrada em cada passo e preserva o valor anterior no lado
direito. A saída tem fluxo difusivo nulo. [verificar.py](verificar.py) compara
esse mesmo solver com uma montagem independente em NumPy em oito elementos.
Verifica o estado inicial e os três passos com entrada 1, 0,25 e 0 m.
As tolerâncias relativa e absoluta são 1e-10 e 1e-12.

## Resultados

[simular.py](simular.py) converte as grandezas para o SI e interpola linearmente
a solução na posição fixa de observação. O instante de chegada é a primeira
amostra que atinge o limiar. A célula fica vazia se ele não for atingido.
O instante do pico é a primeira ocorrência do máximo amostrado. A razão de
pico é esse máximo dividido pela amplitude prescrita.

As tarefas gravam em `resultados/base/` e `resultados/estudo/`, respectivamente
para `simular` e `estudo`. Uma nova execução substitui os arquivos de mesmo nome.

| Arquivo | Conteúdo |
|---|---|
| configuracao.json | Parâmetros usados na execução |
| serie.csv | Tempo em horas, entrada e nível na seção em metros |
| perfis.csv | Coordenadas em km e níveis em metros nos instantes solicitados, aproximados ao passo mais próximo |
| resumo.csv | Uma linha por caso, com resolução, Péclet, tempos, pico, razão e extremos globais |
| propagacao.pdf e .png | Perfis espaciais e séries temporais do caso-base |
| perfis_*_elementos.csv | Perfis das malhas alternativas no estudo |
| refinamento.pdf e .png | Comparação das resoluções espaciais e temporais |

[figuras.py](figuras.py) gera os gráficos. No estudo, a malha varia com
passo fixo de 300 s e o passo varia com malha fixa de 1 km. O caso de saída
estende o domínio até 550 km, preservando a seção de observação e a resolução.
A linha de base é compartilhada entre as comparações.

Com os parâmetros fornecidos, a chegada ocorre em 61,25 h e o pico de 0,682 m
em 76,5 h. A redução do passo de 300 para 150 s eleva o pico a 0,700 m.
Essa sensibilidade temporal deve ser considerada ao interpretar a atenuação.
A malha de 5 km apresenta um mínimo ligeiramente negativo, registrado sem
truncamento para permitir a análise de oscilações.

Para testar outra configuração, copie o TOML e escolha um diretório de saída
separado. O tempo total deve ser múltiplo de cada passo. A extensão de domínio
deve corresponder a um número inteiro de elementos da malha de referência.

```bash
cp parametros.toml alternativo.toml
# Edite os valores na cópia antes de executar.
pixi run --locked simular --config alternativo.toml --saida resultados/alternativo
```

## Advecção dominante

A tarefa `estudo` também executa três casos definidos em `[adveccao]`.
A difusão é reduzida de 1.500 para 375 m²/s para elevar o Péclet elementar
a uma mesma resolução. Para isolar o efeito da malha nesses três casos,
mantêm-se a difusão reduzida, o pulso e o passo de 300 s fixos.

O gráfico `adveccao.pdf` (também em PNG) mostra os perfis em 48 h e o
mínimo global de cada simulação em centímetros. Os perfis estão em
`adveccao_*_elementos.csv` e os mínimos em metros em `resumo.csv`.
Como o pulso e a condição inicial são não negativos, mínimos negativos
indicam oscilações numéricas. O mínimo passou de −0,954 cm com elementos
de 15 km a −0,0254 cm com elementos de 5 km. Com 500 m, não foram
observados valores negativos. Essa observação é específica deste teste.

## Convergência na seção de observação

O estudo completo utiliza 16 simulações. As tabelas do artigo são obtidas a
partir de `resumo.csv` (pico, chegada e extremos) e `convergencia.csv` (diferenças
em metros e ordens). Para apresentar as diferenças em milímetros, multiplique
`erro_max_m` por 1.000. As figuras do artigo são `propagacao.pdf` e
`adveccao.pdf`. O painel ampliado deste último usa a janela `zoom_km`.

[convergencia.py](convergencia.py) compara as séries na seção de 350 km.

- No tempo, fixa a malha de 1 km e compara com o passo de 9,375 s.
- No espaço, fixa o passo de 300 s e compara com elementos de 250 m.

Os arquivos `series_tempo.csv` e `series_espaco.csv` contêm os níveis em metros
nos horários da discretização mais grossa de cada estudo. Os intervalos são
1.200 e 300 s, respectivamente. Para outras configurações, a interpolação é
linear quando os instantes não coincidem. O pico e a chegada em `resumo.csv`
usam todas as amostras de cada execução.

A coluna `erro_max_m` é a maior diferença absoluta para a referência numérica.
A coluna `diferenca_sucessiva_m` compara cada nível com o próximo mais fino.
A ordem é o logaritmo da razão entre duas diferenças sucessivas dividido pelo
logaritmo da razão de refinamento. A célula fica vazia sem três resoluções
consecutivas em progressão geométrica ou se alguma diferença se anular.

No cenário fornecido, a última ordem temporal é 0,989 e a espacial é 2,000.
O pico da referência temporal é 0,71889 m. Com passo de 37,5 s, a diferença
máxima da série para essa referência é 3,87 mm. Esses testes medem sensibilidade
à discretização na seção escolhida e não substituem uma validação hidráulica.
