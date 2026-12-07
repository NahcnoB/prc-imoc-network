#!/bin/sh
set -eu
PACKAGE_ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cd "$PACKAGE_ROOT"
CXX=${CXX:-c++}
if [ "$(uname -s)" = Darwin ] && command -v xcrun >/dev/null 2>&1; then
  PACKAGE_SDK=$(xcrun --show-sdk-path)
  if [ -f "$PACKAGE_SDK/usr/include/c++/v1/cstddef" ]; then
    CPLUS_INCLUDE_PATH="$PACKAGE_SDK/usr/include/c++/v1${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}"
    export CPLUS_INCLUDE_PATH
  fi
fi
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ]; then
  for candidate in /opt/homebrew/include/eigen3 /usr/local/include/eigen3 /usr/include/eigen3; do
    if [ -f "$candidate/Eigen/Core" ]; then EIGEN3_INCLUDE_DIR=$candidate; break; fi
  done
fi
if [ -z "${EIGEN3_INCLUDE_DIR:-}" ] || [ ! -f "$EIGEN3_INCLUDE_DIR/Eigen/Core" ]; then
  echo "Set EIGEN3_INCLUDE_DIR to the directory containing Eigen/Core" >&2
  exit 1
fi
mkdir -p build
"$CXX" -O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE \
  -Isolver/include -I"$EIGEN3_INCLUDE_DIR" harness/network_runner.cpp \
  solver/src/gas.cpp solver/src/gas_properties.cpp \
  solver/src/gas_mixture_properties.cpp solver/src/gas_composition.cpp \
  -o build/network_runner
echo "Built build/network_runner"
