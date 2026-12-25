#!/usr/bin/env bash
# Full Gate-5 replay: exact Python verifier + Lean 4 kernel audit.
set -euo pipefail
cd "$(dirname "$0")/.."

echo "### [1/2] Exact zero-field & Q(gamma) verifier (verify/verify_crespo.py)"
python3 verify/verify_crespo.py

echo
echo "### [2/2] Standalone Lean 4 kernel proof audit (lean/CrespoSantosCounterexample.lean)"
lean lean/CrespoSantosCounterexample.lean
python3 verify/audit_lean.py lean/CrespoSantosCounterexample.lean \
  --strict-warnings --require-autoimplicit-false
