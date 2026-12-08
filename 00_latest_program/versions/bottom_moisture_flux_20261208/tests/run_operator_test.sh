#!/usr/bin/env bash
set -euo pipefail
package=$(cd "$(dirname "$0")/.." && pwd)
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
cd "$build"
gfortran -fdefault-real-8 -fdefault-double-8 -ffree-line-length-none -fcheck=all -Wall \
  "$package/tests/test_moisture_flux.f90" \
  "$package/source/fluid_solver/invtrqvap.f90" \
  "$package/source/fluid_solver/solqvap.f90" -o test_flux
./test_flux
