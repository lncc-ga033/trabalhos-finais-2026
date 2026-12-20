Modelo de Difusão-Reação para Infiltração de Células CAR-T em Tumores Sólidos

Discente: Krizia Rosy Capizzi

1. Descrição do projeto
________________________

Este projeto apresenta a implementação computacional de um modelo unidimensional estacionário de difusão-reação para descrever a infiltração de células CAR-T em tumores sólidos, considerando os efeitos da monoterapia e da terapia combinada com radioterapia.

A implementação utiliza o Método dos Elementos Finitos (MEF), por meio do framework FEniCSx (dolfinx 0.11), com aproximações polinomiais de primeira e segunda ordem (P1 e P2).

O projeto contempla:

Implementação da formulação variacional do problema;
Discretização espacial utilizando elementos finitos P1 e P2;
Verificação numérica por meio de solução manufaturada;
Análise de convergência sob refinamento de malha;
Comparação entre monoterapia e terapia combinada com radioterapia;
Cálculo do fluxo celular;
Geração de figuras e resultados numéricos.

2. Estrutura dos arquivos
__________________________
text
kriziarc-sys/
│
├── README.md
├── pixi.toml
├── pixi.lock
├── car_t_fem_dolfinx.py
├── gerar_figuras.py
├── resultados.txt
├── fig_convergencia.png
└── fig_perfil.png

3. Requisitos computacionais
_____________________________

O projeto foi desenvolvido e executado em ambiente Linux 64 bits.

Dependências
Python (gerenciado pelo Pixi);
FEniCSx (dolfinx 0.11.x);
NumPy;
Matplotlib;
MPI;
UFL;
mpi4py.

As dependências são gerenciadas pelo Pixi, utilizando o canal conda-forge.

O arquivo pixi.toml especifica as dependências principais, enquanto pixi.lock registra as versões resolvidas para reprodução do ambiente.

Instalação do Pixi

A instalação do Pixi foi realizada seguindo as instruções oficiais:

https://pixi.sh/latest/

4. Instalação do ambiente
___________________________

Clone o repositório e entre na pasta do projeto:

bash
cd kriziarc-sys


Para instalar o ambiente computacional utilizando as versões registradas no arquivo de bloqueio, execute:

bash
pixi install --locked


Esse comando instala as dependências necessárias para executar os códigos.

5. Execução dos códigos
________________________

Todos os comandos a seguir devem ser executados a partir da pasta kriziarc-sys.

5.1. Execução do modelo principal

Execute:

bash
pixi run python car_t_fem_dolfinx.py


O programa realiza:

Verificação de convergência para elementos P1;
Verificação de convergência para elementos P2;
Cálculo dos erros nas normas L² e H¹;
Determinação das taxas numéricas de convergência;
Simulação da monoterapia;
Simulação da terapia combinada com radioterapia;
Cálculo do ganho relativo de concentração celular;
Avaliação do fluxo celular em pontos representativos do domínio.

Os resultados numéricos são apresentados diretamente no terminal.

5.2. Geração das figuras

Para gerar as figuras utilizadas no artigo, execute:

bash
pixi run python gerar_figuras.py


Esse programa gera automaticamente:

fig_convergencia.png: curvas de convergência dos elementos P1 e P2 nas normas L² e H¹;
fig_perfil.png: comparação dos perfis de concentração celular para monoterapia e radioterapia.

As figuras são salvas na própria pasta do projeto.

6. Resultados esperados
________________________

6.1. Verificação de convergência

O estudo utiliza os seguintes refinamentos de malha:

N = {8, 16, 32, 64, 128}.

As ordens teóricas e numéricas esperadas são:

Elemento	Norma L²	Seminorma H¹
P1	2,00	1,00
P2	3,00	2,00

Esses resultados correspondem às Tabelas 1 e 2 do artigo.

6.2. Comparação entre protocolos terapêuticos

Para N = 64 elementos P2, os valores esperados da concentração celular no núcleo tumoral são:

Cenário	Concentração u(L)
Monoterapia	0,211342
Radioterapia	1,309091

O ganho relativo esperado é de aproximadamente 519,42%.

6.3. Fluxo celular

O fluxo celular é calculado por:

q(x) = -D(x)u'(x).

Os valores são avaliados nos pontos x = 0,25; 0,50; 0,75 e 1,00.

Os resultados correspondem à Tabela 4 do artigo.

A condição natural de Neumann no núcleo tumoral deve apresentar fluxo próximo de zero.

7. Correspondência entre códigos e resultados do artigo
________________________________________________________

Arquivo	Finalidade
car_t_fem_dolfinx.py	Implementação do modelo e geração dos resultados numéricos
gerar_figuras.py	Geração das figuras de convergência e dos perfis de concentração
fig_convergencia.png	Figura de análise de convergência
fig_perfil.png	Figura de comparação dos perfis terapêuticos
resultados.txt	Registro dos resultados numéricos

8. Reprodutibilidade
__________________________

Para reproduzir os resultados apresentados no artigo, recomenda-se executar os comandos na seguinte ordem:

bash
pixi install --locked
pixi run python car_t_fem_dolfinx.py
pixi run python gerar_figuras.py


O ambiente é configurado para Linux 64 bits.

Os arquivos pixi.toml e pixi.lock devem ser mantidos no repositório para permitir a reconstrução do ambiente computacional.

9. Tecnologias utilizadas
__________________________

Python;
FEniCSx (dolfinx);
UFL;
PETSc;
MPI;
NumPy;
Matplotlib;
Pixi.

10. Autoria
_____________

Trabalho final da disciplina GA033 – Método dos Elementos Finitos.

Ano: 2026.
