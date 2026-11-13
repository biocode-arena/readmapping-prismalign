#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 4 ]; then
    echo "Usage: $0 <ref.fa> <manifest.tsv> <out.sam> <threads>" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="${SCRIPT_DIR}/bin/prismalign"

if [ ! -x "${BIN}" ]; then
    "${SCRIPT_DIR}/build.sh" >&2
fi

exec "${BIN}" "$1" "$2" "$3" "$4"
