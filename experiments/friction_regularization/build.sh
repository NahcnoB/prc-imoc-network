#!/bin/sh
set -eu
TASK_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
"${PYTHON:-python3}" "$TASK_DIR/prepare.py"
SOURCE_DIR="$TASK_DIR/../friction_diagnostics"
CXX=${CXX:-c++}
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then
 for candidate in /opt/homebrew/include/eigen3 /usr/local/include/eigen3 /usr/include/eigen3; do
  if [ -f "$candidate/Eigen/Core" ]; then EIGEN3_INCLUDE_DIR=$candidate; break; fi
 done
fi
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ] || [ ! -f "$EIGEN3_INCLUDE_DIR/Eigen/Core" ]; then
 echo "Install Eigen3 or set EIGEN3_INCLUDE_DIR to the directory containing Eigen/Core" >&2
 exit 1
fi
if [ -z "${CPLUS_INCLUDE_PATH:-}" ] && [ -d /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1 ]; then
 CPLUS_INCLUDE_PATH=/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1
 export CPLUS_INCLUDE_PATH
fi
for eps in 0 25; do
 "$CXX" -O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE -DSMOOTH_DARCY_EPS=$eps -I"$SOURCE_DIR/solver/include" -I"$EIGEN3_INCLUDE_DIR" \
 "$SOURCE_DIR/harness/periodic_runner.cpp" "$TASK_DIR/build/gas_smooth.cpp" "$SOURCE_DIR/solver/src/gas_properties.cpp" \
 "$SOURCE_DIR/solver/src/gas_mixture_properties.cpp" "$SOURCE_DIR/solver/src/gas_composition.cpp" -o "$TASK_DIR/build/runner_eps$eps"
done
