#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
node dec28-cfmp-anisotropic-owner-box-universal-replay.js
node dec28-mub-full-relative-phase-linear-replay.js
node dec28-mub-phase-scalar-resultant-replay.js
node -e 'global.text=(x)=>console.log(JSON.stringify(x)); require("./dec28-rt-mixed-rank-sink-quantitative-gap-replay.js")'
python3 dec28-dag-arity2-erasure-independent-replay.py
python3 dec28-dag-arity2-rank-IE-independent-replay.py
python3 dec28-wss-trace-refinement-replay.py
