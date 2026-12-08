# Bottom vapor flux operator regression

Run `bash tests/run_operator_test.sh` from this package on a host with gfortran. The harness compiles the actual production `invtrqvap.f90` and `solqvap.f90` unchanged, using 8 cells in a single horizontal column. Tests cover uniform and exponentially stretched meshes, constant and linearly varying diffusivity, and negative, zero and positive bottom fluxes. An independently assembled dense finite-volume matrix and dense Gaussian elimination give the Crank¨CNicolson reference update. The integrated moisture increment is checked against imposed bottom flux plus the trapezoidal top flux. A discrete constant-flux equilibrium must remain stationary.

MPI transposes are one-column identities, horizontal solvers have zero coefficients, and the external DNS tridiagonal-library API is replaced by a standalone Thomas LU implementation. This isolates the modified physical operator and its assembly. It does not validate MPI decomposition, production library linking, or a full DNS run.

The checked `param.f90` and `papero.f90` also compile independently with `gfortran -fdefault-real-8 -fdefault-double-8 -ffree-line-length-none -I/usr/mpi/gcc/openmpi-4.1.7a1/include -c` on c01n0012. Production executable linking has not been performed. The three unit checks pass at errors below 3e-17, as recorded in regression_results.json with tested source hashes.
