#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
/usr/bin/clang++ -isysroot /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk -isystem /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1 -std=c++17 -O3 -DNDEBUG -DEIGEN_DONT_PARALLELIZE -I/opt/homebrew/include/eigen3 -Isolver/include runner.cpp solver/src/gas.cpp solver/src/gas_properties.cpp solver/src/gas_mixture_properties.cpp solver/src/gas_composition.cpp -o build/composition_runner
/usr/bin/clang++ -isysroot /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk -isystem /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1 -std=c++17 -O3 -DNDEBUG -DEIGEN_DONT_PARALLELIZE -I/opt/homebrew/include/eigen3 -Isolver/include tests.cpp solver/src/gas.cpp solver/src/gas_properties.cpp solver/src/gas_mixture_properties.cpp solver/src/gas_composition.cpp -o build/composition_unit_tests
