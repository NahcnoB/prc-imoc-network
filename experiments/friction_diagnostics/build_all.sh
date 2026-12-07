#!/bin/sh
set -eu
TASK_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
CXX=${CXX:-c++}
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then
 for candidate in /opt/homebrew/include/eigen3 /usr/local/include/eigen3 /usr/include/eigen3; do
  if [ -f "$candidate/Eigen/Core" ]; then EIGEN3_INCLUDE_DIR=$candidate;break;fi
 done
fi
: "${EIGEN3_INCLUDE_DIR:?Set Eigen include directory}"
# Local build workaround for this host's current Command Line Tools installation.
if [ -z "${CPLUS_INCLUDE_PATH:-}" ] && [ -d /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1 ]; then
 CPLUS_INCLUDE_PATH=/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1
 export CPLUS_INCLUDE_PATH
fi
build_one() {
 solver=$1;harness=$2;output=$3
 "$CXX" -O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE -I"$TASK_DIR/$solver/include" -I"$EIGEN3_INCLUDE_DIR" \
 "$TASK_DIR/harness/$harness.cpp" "$TASK_DIR/$solver/src/gas.cpp" "$TASK_DIR/$solver/src/gas_properties.cpp" \
 "$TASK_DIR/$solver/src/gas_mixture_properties.cpp" "$TASK_DIR/$solver/src/gas_composition.cpp" -o "$TASK_DIR/harness/$output"
}
build_one solver network_runner network_runner
build_one solver periodic_runner periodic_runner
build_one solver_linear_drag network_runner linear_drag_runner
