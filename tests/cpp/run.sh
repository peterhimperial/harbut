#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
CXX="${CXX:-g++}"

if [[ -n "${EIGEN3_INCLUDE_DIR:-}" && -f "${EIGEN3_INCLUDE_DIR}/Eigen/Core" ]]; then
    EIGEN="${EIGEN3_INCLUDE_DIR}"
elif [[ -f /usr/include/eigen3/Eigen/Core ]]; then
    EIGEN=/usr/include/eigen3
elif [[ -f /usr/local/include/eigen3/Eigen/Core ]]; then
    EIGEN=/usr/local/include/eigen3
else
    echo "Eigen 3 not found. Set EIGEN3_INCLUDE_DIR to the directory containing Eigen/." >&2
    exit 2
fi

BUILD_DIR="$(mktemp -d)"
trap 'rm -rf "$BUILD_DIR"' EXIT

"$CXX" -std=c++17 -O2 -fopenmp -Wall -Wextra -Werror \
    -I"$ROOT/src" -I"$EIGEN" \
    "$ROOT/tests/cpp/testBeamformingCore.cpp" \
    "$ROOT/src/beamformingCore.cpp" \
    -o "$BUILD_DIR/testBeamformingCore"

"$BUILD_DIR/testBeamformingCore"
