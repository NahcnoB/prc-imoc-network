#!/bin/sh
set -eu
EXPERIMENT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
SOLVER_DIR="$EXPERIMENT_DIR/../pc_network/solver"
CXX=${CXX:-c++}
if [ "$(uname -s)" = Darwin ]; then
  EXPERIMENT_SDK=$(xcrun --show-sdk-path)
  if [ -f "$EXPERIMENT_SDK/usr/include/c++/v1/cstddef" ]; then
    CPLUS_INCLUDE_PATH="$EXPERIMENT_SDK/usr/include/c++/v1${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}"
    export CPLUS_INCLUDE_PATH
  fi
fi
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then
  for candidate in /opt/homebrew/include/eigen3 /usr/local/include/eigen3 /usr/include/eigen3; do
    if [ -f "$candidate/Eigen/Core" ]; then EIGEN3_INCLUDE_DIR=$candidate; break; fi
  done
fi
: "${EIGEN3_INCLUDE_DIR:?Set directory containing Eigen/Core}"
mkdir -p "$EXPERIMENT_DIR/build"
"$CXX" -O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE \
  -I"$SOLVER_DIR/include" -I"$EIGEN3_INCLUDE_DIR" "$EXPERIMENT_DIR/harness/periodic_runner.cpp" \
  "$SOLVER_DIR/src/gas.cpp" "$SOLVER_DIR/src/gas_properties.cpp" \
  "$SOLVER_DIR/src/gas_mixture_properties.cpp" "$SOLVER_DIR/src/gas_composition.cpp" \
  -o "$EXPERIMENT_DIR/build/periodic_runner"
"$CXX" --version > "$EXPERIMENT_DIR/build/compiler.txt"
