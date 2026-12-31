# Modules to build and to run Hermes-3 on Raven (MPCDF), sourced by raven_build.sh and job.sh.
# These versions are from the MPCDF section of the BOUT++ manual. If one is gone:
#   find-module netcdf-serial      lists the compiler and MPI modules it needs first
# and change the versions here. Build again after any change.
module purge
module load gcc/13 impi/2021.9 hdf5-serial/1.12.2 netcdf-serial/4.8.1 fftw-mpi/3.3.10
module load cmake python-waterboa/2025.06
