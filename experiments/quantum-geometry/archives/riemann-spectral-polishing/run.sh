#!/bin/sh
set -eu
script_dir=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
output=${1:-"$script_dir"}
mkdir -p -- "$output"

python=${PYTHON:-}
if [ -z "$python" ]; then
    if [ -x /tmp/burnol-cycle8/venv/bin/python ]; then
        python=/tmp/burnol-cycle8/venv/bin/python
    else
        python=python3
    fi
fi

export PYTHONDONTWRITEBYTECODE=1
export PYTHONOPTIMIZE=0
for bits in 256 320; do
    "$python" "$script_dir/suite1_anisotropic_curvature.py" --bits "$bits" --output "$output"
    "$python" "$script_dir/suite2_cayley_toeplitz.py" --bits "$bits" --output "$output"
    "$python" "$script_dir/suite3_grh_channels.py" --bits "$bits" --output "$output"
done
"$python" "$script_dir/compare.py" "$output" --tables
