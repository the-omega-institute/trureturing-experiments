#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."

sha256sum --check --quiet degree57/SHA256SUMS
printf '%s\n' 'Package manifest OK'

replay() {
    env -i PATH="$PATH" LC_ALL=C TZ=UTC PYTHONHASHSEED=0 \
        python3.11 -s -B "$1" | cmp - "$2"
    printf 'Exact match  %s\n' "$2"
}

# Wait for every independent calculation and propagate any failure.
replay degree56/verify_c56.py degree56/expected.json &
degree56=$!
replay degree57/replay_c57.py degree57/expected-ranking.json &
ranking=$!
replay degree57/verify_c57_positive.py degree57/expected-positive.json &
positive=$!
replay degree57/rank_audit.py degree57/expected-audit-ranking.json &
audit_ranking=$!
replay degree57/assemble_audit.py degree57/expected-audit.json &
audit=$!

failed=0
for pid in "$degree56" "$ranking" "$positive" "$audit_ranking" "$audit"; do
    wait "$pid" || failed=1
done
exit "$failed"
