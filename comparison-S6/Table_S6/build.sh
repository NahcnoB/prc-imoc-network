#!/bin/sh
# Network target of the original build. Supply the Eigen header directory.
set -eu
D=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
CXX=${CXX:-c++}
: "${EIGEN3_INCLUDE_DIR:?Set EIGEN3_INCLUDE_DIR to the directory containing Eigen/Core}"
test -f "$EIGEN3_INCLUDE_DIR/Eigen/Core"
if [ "$(uname -s)" = Darwin ]; then
 SDK=$(xcrun --show-sdk-path)
 export CPLUS_INCLUDE_PATH="$SDK/usr/include/c++/v1${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}"
fi
COMMON="-O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE"
NET_DIR="$D/network"
"$CXX" $COMMON -DNET_PAT=1 -DNET_NEWT=1 -DNET_WORK=1 -DNET_DENSE=1 -DNET_PROFILE=0 -I"$NET_DIR/source/include" -I"$EIGEN3_INCLUDE_DIR" "$NET_DIR/runner.cpp" "$NET_DIR/source/src/gas.cpp" "$NET_DIR/source/src/gas_io.cpp" -o "$NET_DIR/runner"
