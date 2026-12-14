#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
base=/home/heca/trureturing-ch39-dyadic-threshold-43990/.lake
overlay=/tmp/ch39-8453-evidence/43990-mod25-unit-quotient.oMgxBYM4/bridge-objects
tool=/home/heca/.cache/trureturing-pinned-runtime/lean-4.35.0-linux/bin/lean
paths="$here:$overlay:$base/build/lib/lean"
for pkg in "$base"/packages/*/.lake/build/lib/lean; do
  paths="$paths:$pkg"
done
export LEAN_PATH="$paths"
cd "$here"
exec "$tool" "$@"
