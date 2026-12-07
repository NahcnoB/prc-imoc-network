#!/bin/sh
set -eu
TASK_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
SOLVER_DIR="$TASK_DIR/../solver"
CXX=${CXX:-c++}
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then
  for candidate in /opt/homebrew/include/eigen3 /usr/local/include/eigen3 /usr/include/eigen3; do
    if [ -f "$candidate/Eigen/Core" ]; then EIGEN3_INCLUDE_DIR=$candidate; break; fi
  done
fi
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then
  echo "Set EIGEN3_INCLUDE_DIR to the directory containing Eigen/Core" >&2
  exit 1
fi
SOURCE_PROBE_OUT=${SOURCE_PROBE_OUT:-"$TASK_DIR/source_sampling_probe"}
"$CXX" -O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE \
  -I"$SOLVER_DIR/include" -I"$EIGEN3_INCLUDE_DIR" \
  "$TASK_DIR/source_sampling_probe.cpp" "$SOLVER_DIR/src/gas.cpp" \
  "$SOLVER_DIR/src/gas_properties.cpp" "$SOLVER_DIR/src/gas_mixture_properties.cpp" \
  "$SOLVER_DIR/src/gas_composition.cpp" -o "$SOURCE_PROBE_OUT"
echo "Built $SOURCE_PROBE_OUT"

"$SOURCE_PROBE_OUT" "$TASK_DIR/../harness" "$TASK_DIR"
