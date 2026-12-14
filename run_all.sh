#!/bin/sh
# Full validation suite: every case in validation/ at the finest grids, results appended to
# results/validation.jsonl (the numbers in VALIDATION.md). Hours on a small machine.
# Faster: `cargo xtask validate` (quick tier, minutes) or `--tier standard`.
exec cargo xtask validate --tier full --record "$@"
