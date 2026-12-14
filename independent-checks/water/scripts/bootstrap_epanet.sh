#!/bin/sh
# Build the official, pinned EPANET 2.2 toolkit locally; no global installation.
set -eu
ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
PREFIX=${1:-"$ROOT/.deps/epanet-2.2"}
REV=4d8d82ddc260fce216af9321fc3d9a4646ac6827
SOURCE="$PREFIX/source"
if [ ! -d "$SOURCE" ]; then
    mkdir -p "$PREFIX"
    git clone --depth 1 --branch v2.2 https://github.com/OpenWaterAnalytics/EPANET.git "$SOURCE"
fi
if [ "$(git -C "$SOURCE" rev-parse HEAD)" != "$REV" ]; then
    echo "Refusing to build an unverified EPANET source revision in $SOURCE" >&2
    exit 1
fi
if ! git -C "$SOURCE" diff --quiet HEAD --; then
    echo "Refusing to build modified EPANET source in $SOURCE" >&2
    exit 1
fi
case $(uname -s) in
    Darwin) SHARED=-dynamiclib; EXT=dylib ;;
    Linux) SHARED=-shared; EXT=so ;;
    *) echo 'Supported hosts: macOS and Linux' >&2; exit 1 ;;
esac
mkdir -p "$PREFIX/lib"
LIB="$PREFIX/lib/libepanet2.$EXT"
TEMP="$LIB.tmp.$$"
trap 'rm -f "$TEMP"' EXIT HUP INT TERM
# This is the same C source set used by upstream v2.2 CMakeLists.txt. The pinned
# release contains no Python wrapper in src/. CC must name one compiler binary.
"${CC:-cc}" -O2 -fPIC "$SHARED" -I"$SOURCE/include" \
    "$SOURCE"/src/*.c "$SOURCE"/src/util/*.c -lm -o "$TEMP"
mv "$TEMP" "$LIB"
{
    echo 'upstream=https://github.com/OpenWaterAnalytics/EPANET'
    echo "revision=$REV"
    echo 'release=v2.2'
    echo "compiler=${CC:-cc}"
    "${CC:-cc}" --version
} > "$PREFIX/build.txt"
printf '\nBuilt official EPANET 2.2: %s\n' "$LIB"
printf 'Set V50_EPANET_LIBRARY to that absolute path when running outside the repository root.\n'
