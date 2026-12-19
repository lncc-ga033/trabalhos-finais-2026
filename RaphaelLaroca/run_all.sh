#!/usr/bin/env bash
# All experiments. Output goes to results/.
# demora basyante
set -euo pipefail
cd "$(dirname "$0")"
make -s

# Taylor-Green vortex: spatial convergence, velocity orders 2..5
#for k in 2 3 4 5; do
#   ./ns -e tgv --order $k --time-step 0.001
#done

# Lid-driven cavity, Re = 100, T = 60 (frames in results/ldc_n<n>_er<r>/)
./ns -e cavity -n 8                 # very rough uniform grid
./ns -e cavity -n 8 --edge-refine 3 # same grid, refined 3 times at the walls

/usr/bin/python3 plots/plots.py
pvpython --force-offscreen-rendering plots/ldc_plots.py
