#!/bin/bash -l
# Build Hermes-3 for the turbulence case on Raven, into build-raven/ at the top of the repository.
# Run it on a login node that allows 6 cores: raven03i or raven04i. It downloads SUNDIALS and netCDF-cxx4.
# PETSc is left out: the flux tube uses cvode. The 2D island model (snes) needs a build with PETSc and MUMPS.
set -e
cd "$(dirname "$0")"
source raven_modules.sh
cd "$(git rev-parse --show-toplevel)"
git submodule update --init --recursive
cmake . -B build-raven -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ -DMPI_C_COMPILER=mpigcc -DMPI_CXX_COMPILER=mpigxx \
  -DBOUT_DOWNLOAD_SUNDIALS=ON -DBOUT_DOWNLOAD_NETCDF_CXX4=ON -DBOUT_USE_PETSC=OFF \
  -DnetCDF_ROOT="$NETCDF_HOME" -DFFTW_ROOT="$FFTW_HOME" -DBOUT_ENABLE_PYTHON=OFF -DHERMES_TESTS=OFF \
  -DCMAKE_BUILD_RPATH="$NETCDF_HOME/lib;$HDF5_HOME/lib;$FFTW_HOME/lib"
cmake --build build-raven --target hermes-3 -j 6
python3 -c "import numpy, netCDF4" || echo "seed.py needs netCDF4: pip install --user netCDF4"
ls -l build-raven/hermes-3
