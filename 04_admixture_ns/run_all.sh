#!/usr/bin/env bash
# run_all.sh -- ADMIXTURE-NS module (single step)
# Usage: source env.sh && bash run_all.sh
set -euo pipefail
SDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
bash "$SDIR/admixture_ns.sh"
