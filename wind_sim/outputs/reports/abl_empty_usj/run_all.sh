#!/bin/bash
# empty-domain ABL homogeneity checks, one z0 at a time (2026-12-07)
cd "$(dirname "$0")/../../.."
for c in usj_abl_empty usj_abl_empty_z0_0p01 usj_abl_empty_z0_0p1; do
  echo "=== $c $(date)"
  .venv/bin/windhazard run -c config/$c.yaml > outputs/reports/abl_empty_usj/$c.log 2>&1
  echo "exit $? $(date)"
done
