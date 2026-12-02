#!/usr/bin/env bash
# Build the four controls used in the prepared endpoint and regular series tables.
set -euo pipefail
if [[ $# != 2 ]]; then
  echo "Usage: bash build_controls.sh OUTPUT_DIRECTORY NTL_INSTALL_PREFIX" >&2
  exit 2
fi
src=$(cd "$(dirname "$0")/controls" && pwd)
prefix=$(cd "$2" && pwd)
mkdir -p "$1"
out=$(cd "$1" && pwd)
compiler=${CXX:-g++}
flags=(-O3 -march=native -std=c++17 -pthread -I"$prefix/include" -I"$src/upstream")
ntl="$prefix/lib/libntl.a"
if [[ ! -f $ntl ]]; then
  ntl="-lntl"
  flags+=(-L"$prefix/lib" "-Wl,-rpath,$prefix/lib")
fi
gmp=${GMP_SHARED_LIBRARY:--lgmp}
"$compiler" "${flags[@]}" "$src/ntl_anchors.cpp" "$ntl" "$gmp" -o "$out/ntl_anchors"
for name in harvey_prefix terminal benchmark; do
  "$compiler" "${flags[@]}" "$src/$name.cpp" "$src/upstream/recurrences_ntl.cpp" \
    "$src/upstream/hypellfrob.cpp" "$ntl" "$gmp" -o "$out/$name"
done
