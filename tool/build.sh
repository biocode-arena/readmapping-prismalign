#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "${SCRIPT_DIR}/bin"

CXX="${CXX:-g++}"
COMMON_FLAGS="-O3 -std=c++17 -DNDEBUG -pthread -Wall -Wextra"

if "${CXX}" ${COMMON_FLAGS} -march=native -x c++ - -o /dev/null <<< "int main(){return 0;}" 2>/dev/null; then
    ARCH_FLAGS="-march=native"
else
    ARCH_FLAGS=""
fi

"${CXX}" ${COMMON_FLAGS} ${ARCH_FLAGS} \
    "${SCRIPT_DIR}/src/main.cpp" \
    -o "${SCRIPT_DIR}/bin/prismalign"
