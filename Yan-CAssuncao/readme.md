# GA-033 · Resolvente de uma placa magnetoelástica

**Yan Costa de Assunção** · Método dos Elementos Finitos · LNCC

O notebook [Resolvente.ipynb](Resolvente.ipynb) calcula a resposta de uma
placa magnetoelástica ao forçamento combinado em cinco malhas e 17 frequências.
O sistema contém o termo `iλ` e usa o PETSc com escalares complexos. A solução
de cada sistema linear usa fatoração LU com MUMPS.

## Instalação

O ambiente foi testado em **Debian 13 x86-64 com Pixi 0.81.0**. O arquivo
[pixi.lock](pixi.lock) cobre Linux x86-64, com kernel 4.18 ou superior e
glibc 2.28 ou superior. No Windows, use uma distribuição Linux x86-64 no WSL2.
Para executar o notebook no VS Code, instale as extensões **Python** e
**Jupyter** da Microsoft no sistema em que o código vai rodar.

Instale o [Pixi](https://pixi.prefix.dev/latest/installation/) e abra um
terminal na raiz do clone que contém a pasta `Yan-CAssuncao`. A primeira
instalação precisa de acesso à internet.

```bash
cd Yan-CAssuncao
pixi install --locked
pixi run --locked verificar
```

Execute os demais comandos em `Yan-CAssuncao/`. O Pixi instala Python,
compilador e bibliotecas em `.pixi/envs/default/`. A tarefa `verificar`
confere o suporte a MUMPS e integra a constante `1 + 2j` no quadrado
unitário. A saída esperada indica `MUMPS disponível`, `complex128` e
integral aproximadamente igual a `(1+2j)`.

## Executar no VS Code

1. No terminal integrado, rode `pixi run --locked kernel` para registrar o
   ambiente desta pasta no Jupyter. Repita esse comando se mover o clone.
2. Abra `Resolvente.ipynb` e clique em **Selecionar Kernel** no canto superior
   direito. Escolha **FEniCSx Complex (GA-033)**. Se necessário, abra
   **Selecionar outro kernel → Kernels do Jupyter** ou escolha o interpretador
   `.pixi/envs/default/bin/python` em **Ambientes Python**.
3. Reinicie o kernel e clique em **Executar Tudo**. Mantenha a ordem das
   células. A terceira célula prepara as variáveis `dados`, `solucoes` e
   `malhas_graficas` usadas pelas demais.

O notebook exige **um único processo MPI**. A primeira execução compila as
formas variacionais. Ao final da terceira célula deve aparecer a mensagem
`85 resoluções disponíveis na memória do notebook.` Se a segunda célula
pedir um kernel complexo, confira a seleção do ambiente no
[seletor de kernels do VS Code](https://code.visualstudio.com/docs/datascience/jupyter-kernel-management).

## Reproduzir pelo terminal

Para recalcular todos os casos e salvar os oito PDFs sem abrir uma interface
gráfica, execute o comando abaixo na pasta do notebook.

```bash
pixi run --locked reproduzir
```

A tarefa verifica o ambiente e executa as células com IPython em um processo
novo. Os valores numéricos aparecem no terminal. Os PDFs são gravados no
diretório de trabalho, ao lado do notebook, e cada execução substitui os
arquivos de mesmo nome. Para ver os gráficos exibidos com `plt.show()`,
use o VS Code.

## Entradas do experimento

A segunda célula define os parâmetros. A terceira gera as malhas triangulares
no quadrado $[0,\pi]^2$ e constrói as forças por expressões analíticas.
Todos os dados de entrada vêm dessas duas células.

| Entrada | Valores |
| --- | --- |
| Subdivisões da malha, N | 8, 12, 16, 24, 32 |
| Frequências, λ | 0, 1e-5, 1e-4, 1e-3, 1e-2, 1, 5, 10, 25, 50, 75, 100, 500, 750, 1000, 10000, 1e6 |
| Coeficientes | d = ρ₀ = ρ₁ = ρ₂ = α₁ = α₂ = β₁ = β₂ = 1 |
| Direções magnéticas | H₁ = (1, 0) e H₂ = (0, 1) |
| Forçamento | `combinada` |

## Resultados e arquivos gerados

A execução completa gera **20 figuras no notebook** e salva oito delas em
PDF. Para esses PDFs, a seleção `lambdas[::4]` na malha N = 32 corresponde a
`0`, `0.01`, `25`, `500` e `1e6`, nessa ordem. A numeração abaixo segue a
posição das células, começando em 1.

| Célula | Resultado | Onde conferir |
| --- | --- | --- |
| 3 | Normas, ganho, Q e resíduo relativo por par (N, λ) | 85 linhas de saída e lista `dados` |
| 4 | Normas L² de u, h₁ e h₂, norma de energia de U, ganho e Q em função de λ | Painel com seis gráficos no notebook |
| 5 | Mapas de amplitude para as 17 frequências em N = 32 | Três figuras no notebook, uma por campo |
| 6 e 7 | Amplitudes, picos e partes reais e imaginárias em λ = 0,001 | Duas figuras e três valores de pico no notebook |
| 8 | Superfícies 3D das amplitudes de u, h₁ e h₂ nas cinco frequências selecionadas | `superficies_N32_01.pdf` até `superficies_N32_05.pdf`, na ordem das frequências |
| 9 | Mapas dos três campos nas cinco frequências selecionadas | `mapa_u_N32_passo4.pdf`, `mapa_h1_N32_passo4.pdf` e `mapa_h2_N32_passo4.pdf` |
| 10 | Cada uma das seis medidas do painel da célula 4 | Seis gráficos individuais no notebook |

### Conferência numérica

O ganho para a força escolhida é $G_F(\lambda)=\|U_\lambda\|_H/\|F\|_H$.
O indicador $Q_F(\lambda)=|\lambda|G_F(\lambda)$ vale zero em λ = 0 nas cinco
malhas. Para N = 32, compare os valores impressos pela terceira célula com os
valores de referência arredondados abaixo.

| λ | Norma L² de u | Ganho | Q |
| ---: | ---: | ---: | ---: |
| 0 | 0,7889 | 0,6154 | 0 |
| 25 | 0,06376 | 0,06493 | 1,623 |
| 10⁶ | 1,571 × 10⁻⁶ | 9,978 × 10⁻⁷ | 0,9978 |

O resíduo relativo é calculado por $\|Ax-b\|_2/\max(\|b\|_2,10^{-30})$.
Na execução de referência pelo terminal, o maior resíduo foi aproximadamente
4,02 × 10⁻¹². A aritmética de ponto flutuante pode produzir pequenas variações.

## Versões do ambiente

O [manifesto](pixi.toml) declara as dependências do canal `conda-forge`.
O Pixi usa as versões e compilações registradas em `pixi.lock`.

| Componente | Versões |
| --- | --- |
| Método dos elementos finitos | DOLFINx 0.11.0, Basix 0.11.0, FFCx 0.11.0, UFL 2026.1.0 |
| Álgebra linear | PETSc e petsc4py 3.25.6, SLEPc e slepc4py 3.25.2, MUMPS 5.8.2 |
| Comunicação | Open MPI 5.0.11, mpi4py 4.1.2 |
| Cálculo e gráficos | Python 3.13.16, NumPy 2.5.5, Matplotlib 3.11.2 |
| Notebooks | ipykernel 7.4.0, IPython 9.19.1, nbformat 5.11.1 |


## Uso de IA
Foi utilizado o ChatGPT (Astra 6.3) para realizar a criação do README.md e também do ambiente.
O ambiente foi previamente testado e lido pelo autor que assume toda a responsabilidade por 
eventuais erros.
