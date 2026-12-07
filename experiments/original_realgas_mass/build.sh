#!/bin/sh
set -eu
TASK_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
SOLVER_DIR="$TASK_DIR/../pc_network/solver"
R1_ROOT=$(CDPATH= cd -- "$TASK_DIR/../.." && pwd)
CXX=${CXX:-c++}
if [ "$(uname -s)" = Darwin ]; then
  R1_SDK_PATH=$(xcrun --show-sdk-path)
  if [ -f "$R1_SDK_PATH/usr/include/c++/v1/cstddef" ]; then
    CPLUS_INCLUDE_PATH="$R1_SDK_PATH/usr/include/c++/v1${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}"
    export CPLUS_INCLUDE_PATH
  fi
fi
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then
  for candidate in /opt/homebrew/include/eigen3 /usr/local/include/eigen3 /usr/include/eigen3; do
    if [ -f "$candidate/Eigen/Core" ]; then EIGEN3_INCLUDE_DIR=$candidate; break; fi
  done
fi
: "${EIGEN3_INCLUDE_DIR:?Set EIGEN3_INCLUDE_DIR}"
mkdir -p "$R1_ROOT/build"
"$CXX" -O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE \
 -I"$SOLVER_DIR/include" -I"$EIGEN3_INCLUDE_DIR" \
 "$TASK_DIR/network_runner.cpp" "$SOLVER_DIR/src/gas.cpp" \
 "$SOLVER_DIR/src/gas_properties.cpp" "$SOLVER_DIR/src/gas_mixture_properties.cpp" \
 "$SOLVER_DIR/src/gas_composition.cpp" -o "$R1_ROOT/build/original_realgas_mass"
