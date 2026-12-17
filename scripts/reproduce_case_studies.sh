#!/usr/bin/env sh
# SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
# SPDX-License-Identifier: MPL-2.0
# Portable wrapper to reproduce the PhaseCraft.jl reference case-study bundle.
set -eu

SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
REPO_ROOT=$(CDPATH= cd -- "$SCRIPT_DIR/.." && pwd)

JULIA_BIN="${JULIA_BIN:-julia}"
if ! command -v "$JULIA_BIN" >/dev/null 2>&1 && [ ! -x "$JULIA_BIN" ]; then
  echo "ERROR: Julia executable not found ('$JULIA_BIN'). Set JULIA_BIN or add julia to PATH." >&2
  exit 1
fi

exec "$JULIA_BIN" --project="$REPO_ROOT" --check-bounds=yes "$REPO_ROOT/scripts/reproduce_case_studies.jl" "$@"
