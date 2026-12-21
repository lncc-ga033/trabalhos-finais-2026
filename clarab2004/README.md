# Hipertermia 3D: aquecimento de um tumor por uma antena

Trabalho final de Método dos Elementos Finitos (GA-033).

O código resolve, em três dimensões e de forma sequencial, duas equações pelo Método dos Elementos Finitos, utilizando o pacote [scikit-fem](https://scikit-fem.readthedocs.io/):

1. **Equação de Maxwell harmônica** para o campo elétrico `E`, com elementos de Nédélec de menor ordem (`ElementTetN0`);
2. **Equação do calor com perfusão sanguínea** para a temperatura `θ`, com elementos de Lagrange P1 (`ElementTetP1`).

O campo elétrico `E` fornece a fonte de calor para a segunda equação. A intensidade da antena é ajustada para que a temperatura média no tumor seja de 43 °C.

## Requisitos

- Python 3.10 ou superior.
- Bibliotecas listadas no arquivo `requirements.txt`.

O código foi executado e testado em macOS, com Python 3.14.8, em um MacBook Air equipado com chip Apple M4 e 16 GB de memória unificada.

## Instalação

Crie e ative um ambiente virtual:

```bash
python -m venv venv
source venv/bin/activate
```

No Windows, a ativação deve ser feita com:

```bash
venv\Scripts\activate
```

Instale as dependências:

```bash
pip install -r requirements.txt
```

## Como reproduzir os resultados

Execute o comando na pasta que contém o script:

```bash
python hipertermia_3d.py
```

Não é necessário criar pastas previamente. As figuras e os resultados numéricos são salvos automaticamente na mesma pasta do script, independentemente do diretório a partir do qual o comando é executado.

O script executa três etapas, cujos resultados são apresentados no terminal:

1. **Verificação** com soluções manufaturadas, incluindo as ordens de convergência de Maxwell e da equação do calor;
2. **Caso principal**, com malha `n = 14`;
3. **Estudo de malha**, para `n = 8, 10, 12, 14, 16`.

O tempo de execução depende do computador utilizado.

## Arquivos gerados

| Arquivo | Conteúdo |
|---|---|
| `convergencia.png` | Erros em função de `h` nos testes de verificação |
| `geometria.png` | Corte do domínio em `z = 0` |
| `campo_temperatura.png` | Módulo do campo elétrico `|E|` e temperatura em `z = 0`, para o caso `n = 14` |
| `resultados.json` | Resultados numéricos calculados pelo programa |

## Saída esperada

```text
[1] Verificação com soluções manufaturadas
  Maxwell: ordem L2 [0.97 0.99 0.99 1.  ]  ordem rot [0.92 0.98 0.99 1.  ]
  Calor:   ordem L2 [1.45 1.84 1.96 1.99]  ordem H1  [0.74 0.93 0.98 1.  ]
[2] Caso principal, n = 14
[3] Estudo de malha
  n= 8 h=2.00 cm  E:  4184  máx tumor=44.55 média saudável=38.93 máx saudável=46.18 razão=3.10
  n=10 h=1.60 cm  E:  7930  máx tumor=46.19 média saudável=41.48 máx saudável=48.36 razão=1.34
  n=12 h=1.33 cm  E: 13428  máx tumor=45.99 média saudável=40.94 máx saudável=51.58 razão=1.52
  n=14 h=1.14 cm  E: 21014  máx tumor=46.58 média saudável=40.27 máx saudável=53.09 razão=1.84
  n=16 h=1.00 cm  E: 31024  máx tumor=47.00 média saudável=39.72 máx saudável=54.91 razão=2.21
Pronto.
```

Os tempos de execução apresentados no terminal podem variar conforme o computador utilizado.

## Arquivos do repositório

```text
trabalhos-finais-2026/
└── clarab2004/
    ├── README.md
    ├── requirements.txt
    └── hipertermia_3d.py
```