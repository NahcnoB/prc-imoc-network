#!/bin/sh
set -eu
TASK_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
SOLVER_DIR="$TASK_DIR/../solver"
CXX=${CXX:-c++}
# Select the installed macOS SDK C++ headers when the host toolchain omits them.
if [ "$(uname -s)" = Darwin ] && [ -z "${CPLUS_INCLUDE_PATH:-}" ] && command -v xcrun >/dev/null 2>&1; then
 task_sdk=$(xcrun --show-sdk-path)
 if [ -d "$task_sdk/usr/include/c++/v1" ]; then
  CPLUS_INCLUDE_PATH="$task_sdk/usr/include/c++/v1"
  export CPLUS_INCLUDE_PATH
 fi
fi
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then
  for candidate in /opt/homebrew/include/eigen3 /usr/local/include/eigen3 /usr/include/eigen3; do
    if [ -f "$candidate/Eigen/Core" ]; then EIGEN3_INCLUDE_DIR=$candidate; break; fi
  done
fi
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then
  echo "Set EIGEN3_INCLUDE_DIR to the directory containing Eigen/Core" >&2
  exit 1
fi
NETWORK_RUNNER_OUT=${NETWORK_RUNNER_OUT:-"$TASK_DIR/network_runner"}
"$CXX" -O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE \
  -I"$SOLVER_DIR/include" -I"$EIGEN3_INCLUDE_DIR" \
  "$TASK_DIR/network_runner.cpp" "$SOLVER_DIR/src/gas.cpp" \
  "$SOLVER_DIR/src/gas_properties.cpp" "$SOLVER_DIR/src/gas_mixture_properties.cpp" \
  "$SOLVER_DIR/src/gas_composition.cpp" -o "$NETWORK_RUNNER_OUT"
echo "Built $NETWORK_RUNNER_OUT"
