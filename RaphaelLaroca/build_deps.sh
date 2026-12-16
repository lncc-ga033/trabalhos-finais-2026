#!/usr/bin/env bash
# Builds the dependencies into ./extern (no root needed, no MPI/CUDA/PETSc):
#   SuiteSparse (UMFPACK + KLU, static)  -> extern/suitesparse
#   MFEM v4.8, serial, with SuiteSparse  -> extern/mfem (in-source build)
# Uses the system BLAS/LAPACK runtime libs (no -dev packages required).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p extern && cd extern
EXT=$PWD
LIBDIR=/usr/lib/x86_64-linux-gnu
BLAS=$LIBDIR/libblas.so.3
LAPACK=$LIBDIR/liblapack.so.3
JOBS=$(nproc)

[ -d SuiteSparse ] || git clone --depth 1 --branch v7.8.3 \
   https://github.com/DrTimothyAldenDavis/SuiteSparse.git
cmake -S SuiteSparse -B SuiteSparse/build-local -DCMAKE_BUILD_TYPE=Release \
   -DCMAKE_INSTALL_PREFIX="$EXT/suitesparse" \
   -DSUITESPARSE_ENABLE_PROJECTS="suitesparse_config;amd;camd;colamd;ccolamd;cholmod;umfpack;btf;klu" \
   -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON \
   -DSUITESPARSE_USE_OPENMP=OFF -DSUITESPARSE_USE_CUDA=OFF -DSUITESPARSE_USE_FORTRAN=OFF \
   -DBLAS_LIBRARIES="$BLAS" -DLAPACK_LIBRARIES="$LAPACK"
cmake --build SuiteSparse/build-local -j"$JOBS"
cmake --install SuiteSparse/build-local

[ -d mfem ] || git clone --depth 1 --branch v4.8 https://github.com/mfem/mfem.git
SS=$EXT/suitesparse
make -C mfem config MFEM_USE_MPI=NO MFEM_DEBUG=NO MFEM_USE_SUITESPARSE=YES \
   SUITESPARSE_DIR="$SS" SUITESPARSE_OPT="-I$SS/include/suitesparse" \
   SUITESPARSE_LIB="-L$SS/lib -lklu -lbtf -lumfpack -lcholmod -lcolamd -lamd -lcamd -lccolamd -lsuitesparseconfig $LAPACK $BLAS -lm"
make -C mfem lib -j"$JOBS"
