#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== Running Deterministic Python Verification Suite ==="
python3 -B -W error "$SCRIPT_DIR/verify_exponents_and_tables.py"
python3 -B -W error "$SCRIPT_DIR/verify_k2t_and_hypergraph_absorbers.py"
python3 -B -W error "$SCRIPT_DIR/verify_cells_and_divisibility.py"
echo "=== ALL VERIFICATION SUITES PASSED ==="
