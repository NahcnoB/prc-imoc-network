#!/bin/sh
set -eu
cd "$(dirname "$0")"
if test "$(uname -s)" = Darwin; then
  export CPLUS_INCLUDE_PATH="$(xcrun --show-sdk-path)/usr/include/c++/v1${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}"
fi
export EIGEN_DIR="${EIGEN_DIR:-/opt/homebrew/include/eigen3}"
mkdir -p build
make -j "${JOBS:-4}" water
