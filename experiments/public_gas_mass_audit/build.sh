#!/bin/sh
set -eu
TASK_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
CXX=${CXX:-c++}
if [ ! -x "$CXX" ]; then CXX=c++;fi
EIGEN3_INCLUDE_DIR=${EIGEN3_INCLUDE_DIR:-/opt/homebrew/include/eigen3}
if [ -z "${CPLUS_INCLUDE_PATH:-}" ] && [ -d /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1 ];then
 export CPLUS_INCLUDE_PATH=/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1
fi
for name in original diagnostic;do
 "$CXX" -O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE -I"$TASK_DIR/source/include" -I"$EIGEN3_INCLUDE_DIR" "$TASK_DIR/matched_runner_$name.cpp" "$TASK_DIR/source/src/gas.cpp" "$TASK_DIR/source/src/gas_io.cpp" -o "$TASK_DIR/runner_$name"
done
"$CXX" --version > "$TASK_DIR/compiler.txt"
