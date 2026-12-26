#!/bin/sh
# Rerun of the closed-slab certifier for the numbered-zero phase t_z on the slab [0.35,0.37]
# (appendix C.11.1 of the Omega unification book).
# band_data.py and certified_fast.py are byte-for-byte the code blocks published in comments 7300188113
# and 7300222062 of issue 4069 of the-omega-institute/trureturing-books; joint_sharp_replay.py is the
# first 1787 bytes (through the 529/32/96 assertion) of the code block of comment 7298209111, which is
# all that band_data.py imports; highspy.py maps highspy.Highs onto the HiGHS object bundled with SciPy.
# A leaf is closed only by the certifier's exact integer dual test; HiGHS only proposes candidates.
# Usage: sh replay.sh WORK_DIR [NODE_LIMIT] > LOG     (WORK_DIR must not exist)
#        python3 check.py LOG
# The full run visits 52727 nodes and takes hours; NODE_LIMIT (default 1000000) stops it earlier.
# WORK_DIR receives the generated data file and the certifier's checkpoint; keep it outside the repository.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
work=$1
limit=${2:-1000000}
[ ! -e "$work" ] || { echo "work directory exists: $work" >&2; exit 2; }
mkdir -p "$work"
for f in band_data.py certified_fast.py joint_sharp_replay.py highspy.py; do cp "$src/$f" "$work/$f"; done
cd "$work"
for f in band_data.py certified_fast.py joint_sharp_replay.py highspy.py; do
  echo "INPUT $(sha256sum "$f" | cut -d' ' -f1) $f"
done
python3 -B band_data.py zero
echo "INPUT $(sha256sum band-zero-data.npz | cut -d' ' -f1) band-zero-data.npz"
python3 -B certified_fast.py zero .35 .37 "$limit" --name check
