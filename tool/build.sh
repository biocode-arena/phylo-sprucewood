#!/bin/bash
# Builds the Sprucewood binaries inside this directory.
set -u
cd "$(dirname "$0")"
mkdir -p bin
CXX=${CXX:-g++}
COMMON="-std=c++17 -O3 -fopenmp -fno-math-errno -fno-trapping-math -ffp-contract=fast -Wno-psabi"
ok=0
# native build (preferred)
if $CXX $COMMON -march=native -mtune=native src/phylo.cpp -o bin/treebuild_native 2> bin/build_native.log; then ok=1; fi
$CXX $COMMON -march=native -mtune=native -DUSE_FLOAT src/phylo.cpp -o bin/treebuild_native_f32 2>> bin/build_native.log
# portable fallback
if $CXX $COMMON src/phylo.cpp -o bin/treebuild_generic 2> bin/build_generic.log; then ok=1; fi
$CXX $COMMON -DUSE_FLOAT src/phylo.cpp -o bin/treebuild_generic_f32 2>> bin/build_generic.log
if [ "$ok" != 1 ]; then
  echo "build failed" >&2
  cat bin/build_native.log bin/build_generic.log >&2
  exit 1
fi
exit 0
