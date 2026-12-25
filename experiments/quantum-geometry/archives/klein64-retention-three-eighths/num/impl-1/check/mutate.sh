#!/bin/bash
# Mutation runs of the final certificate: each stdin line "label | region | args".  Prints the status line of each run
# (PASS / FAIL = a box at the depth limit or 20 failed boxes / TIMEOUT = undecided).  Numerics only.
cd "$(dirname "$0")/.."
SEG=${SEG:-9/25:73/200}
TL=${TL:-120}
FULL="I1,I2,I3,I4,I6,I7,PM,JT,MIX,WB,LIN,CLIP,QT,UCY,GAP"
while IFS='|' read -r label reg args; do
  [ -z "$label" ] && continue
  args=${args//FULL/$FULL}
  res=$(timeout $((TL+30)) ./cert/s14cert box $reg c=$SEG tl=$TL $args 2>&1)
  st=$(echo "$res" | grep "tree nodes" | sed 's/^ *//')
  fb=$(echo "$res" | grep -m1 "reqs:" | sed 's/^ *//' | cut -c1-220)
  echo "$label | $reg | c=$SEG |$args | $st | $fb"
done
