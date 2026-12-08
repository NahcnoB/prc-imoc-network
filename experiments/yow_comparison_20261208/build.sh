#!/bin/sh
set -eu
TASK_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
SOURCE="$TASK_DIR/../public_gas_mass_audit/source"
CXX=${CXX:-c++}
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then
  for p in /usr/include/eigen3 /usr/local/include/eigen3 /opt/homebrew/include/eigen3; do
    if [ -f "$p/Eigen/Core" ]; then EIGEN3_INCLUDE_DIR=$p; break; fi
  done
fi
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then echo 'Set EIGEN3_INCLUDE_DIR to the directory containing Eigen/Core' >&2; exit 1; fi
if [ -z "${CPLUS_INCLUDE_PATH:-}" ] && [ -d /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1 ]; then export CPLUS_INCLUDE_PATH=/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1; fi
"$CXX" -O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE -I"$SOURCE/include" -I"$EIGEN3_INCLUDE_DIR" "$TASK_DIR/runner.cpp" "$SOURCE/src/gas.cpp" "$SOURCE/src/gas_io.cpp" -o "$TASK_DIR/runner"
"$CXX" --version > "$TASK_DIR/compiler.txt"
