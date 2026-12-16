# Navier-Stokes incompressível 2D com MFEM (Taylor-Hood + projeção de pressão)

Código do trabalho final de GA-033. Resolve as equações de Navier-Stokes
incompressíveis em 2D com elementos de Taylor-Hood ($P_k/P_{k-1}$ ou $Q_k/Q_{k-1}$) e
método de projeção incremental da pressão, usando a biblioteca [MFEM](https://mfem.org).
Dois experimentos:

- **Vórtice de Taylor-Green** (`-e tgv`): estudo de convergência espacial contra a solução exata.
- **Cavidade com tampa deslizante** (`-e cavity`): Re = 100, comparação com Ghia et al. (1982).

## Requisitos

Linux x86_64 (testado no Ubuntu 24.04). Dependências do sistema:

```bash
sudo apt install build-essential cmake git liblapack3 libblas3 \
                 python3-numpy python3-matplotlib paraview
```

O ParaView (`pvpython`) só é usado para as figuras da cavidade.

MFEM (v4.8, serial) e SuiteSparse/UMFPACK (v7.8.3) são baixados e compilados
localmente em `extern/` pelo script abaixo (não precisa de root, ~10 min):

```bash
./build_deps.sh
```

## Compilar e executar

```bash
make            # gera o executável ./ns
./run_all.sh    # roda as duas cavidades e gera as figuras em plots/
```

Os resultados vão para `results/` e as figuras para `plots/`.

### Taylor-Green (convergência)

Comentado em `run_all.sh` porque demora (principalmente $k = 5$). Para rodar:

```bash
for k in 2 3 4 5; do ./ns -e tgv --order $k --time-step 0.001; done
python3 plots/plots.py   # plots/tg_convergence.png e plots/tg_streamlines.png
```

### Cavidade

```bash
./ns -e cavity -n 8                   # malha uniforme 8x8
./ns -e cavity -n 8 --edge-refine 3   # mesma malha, refinada 3 vezes junto às paredes
pvpython --force-offscreen-rendering plots/ldc_plots.py   # plots/ldc_re100_n8_*.png
```

Cada execução grava quadros `proc0001.vtk, proc0002.vtk, ...` em
`results/ldc_n<n>_er<r>/`, que o ParaView abre como série temporal.

`./ns --help` lista todas as opções (ordem, Reynolds, passo de tempo, tempo final, malha, ...).

## Estrutura

| Caminho | Conteúdo |
|---|---|
| `src/ns_solver.cpp` | solver de projeção (momento, Poisson da pressão, correção) |
| `src/mesh_utils.cpp` | malhas e refinamento junto às paredes |
| `src/main.cpp` | experimentos, cálculo de erros e saída |
| `headers/` | solução exata de Taylor-Green, condição de contorno da cavidade |
| `plots/` | scripts de pós-processamento (matplotlib e ParaView) |
| `results/` | dados de referência de Ghia et al. e estado do ParaView |