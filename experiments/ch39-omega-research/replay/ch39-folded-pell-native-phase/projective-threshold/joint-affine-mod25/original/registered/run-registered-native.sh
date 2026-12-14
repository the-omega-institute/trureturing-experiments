#!/bin/bash
set -euo pipefail
e=$(cat /tmp/ch39-8453-evidence/43990-lab-gap-first-freeze-root.path)
old=$(cat /tmp/ch39-8453-evidence/43990-first-freeze-repaired.path)
r=$(cat /tmp/ch39-8453-evidence/active-r558-registration-and-frontier.path)
geo=/home/heca/.cache/geometry-research-runtime.OLjJU9wO
runtime=/home/heca/.local/share/mise/installs/http-trureturing-compiled-judge-runtime/0.1.0-alpha.8.pr.236
export CH39_SCOPE_REAL_MISE="$geo/mise/bin/mise" CH39_DISTRIBUTION_GLIBC_DIR="$geo/glibc/usr/lib/x86_64-linux-gnu"
export CH39_PREPARE_ORIGINAL="$r/freeze-prepare-host-issue/fixture/mise/data/installs/http-trureturing-report-prepare/0.1.0-alpha.7.pr.233/trureturing-report-prepare"
export CH39_PRIOR_PREPARE_WRAPPER="$old/compat-pinned/prepare-release"
export CH39_PRIOR_DEPOSIT_WRAPPER="$old/compat-deposit/deposit-release"
export CH39_DEPOSIT_WRAPPER="$e/compat/deposit-path"
export CH39_DISTRIBUTION_ORIGINAL=/home/heca/.local/share/mise/installs/http-chrono-distribution/0.1.9-alpha.1/chrono-distribution
export CH39_SLOT_ORIGINAL=/home/heca/.local/share/mise/installs/http-trureturing-lean-slot/0.1.0-alpha.1.pr.94/trureturing-lean-slot
export CH39_SCOPE_WRAPPER="$e/compat/distribution" CH39_SCOPE_SLOT_COMPAT="$e/compat/slot-path"
export CH39_COMPATIBLE_SLOT="$e/compat/trureturing-lean-slot-compatible"
export DOTNET_ROOT=/home/heca/.local/share/mise/installs/dotnet/10.0.103
select_bin=/home/heca/.local/share/mise/installs/http-trureturing-scoped-report/0.1.0-alpha.5/tools/lean-inspector/bin
python_bin="$(dirname "$(readlink -f /home/heca/.local/bin/python3.13)")"
export CH39_REPRODUCIBLE_PATH="$old/compat-deposit:$DOTNET_ROOT:$python_bin:/home/heca/.cache/trureturing-pinned-runtime/lean-4.35.0-linux/bin:$select_bin:$geo/mise/bin:/usr/local/bin:/usr/bin:/bin"
export PATH="$CH39_REPRODUCIBLE_PATH"
export STRATALINT_LEAN_PRODUCER_DLL="$runtime/managed/StrataLint.Lean.dll"
export CH39_REPAIRED_PREPARE_WRAPPER="$e/compat/prepare-path"
cd "/home/heca/trureturing-ch39-mod25-threshold-43990"
[ "$(git rev-parse HEAD)" = "$(cat "/tmp/ch39-8453-evidence/43990-mod25-native-delivery.C0X7UFj8/base.sha")" ]
[ -x "$select_bin/trureturing-scoped-report" ]
python3 -c 'from itertools import batched; import sys; print(sys.executable, sys.version.split()[0])' >&2
exec "$@"

