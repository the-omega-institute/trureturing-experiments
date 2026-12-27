#!/bin/sh
# continues the certificate run (after mk_boxes.sh top35s.bin) : four slices of 138 s ; every finished slice leaves its points, its log and one line in run/progress.txt
# an interrupted slice leaves only run/tmp_* and is repeated from its first box (the random numbers depend on the box alone)
cd "$(dirname "$0")" || exit 1
mkdir -p run; rm -f run/tmp_*
for n in 1 2 3 4; do
  i=$(cat run/log_*.txt 2>/dev/null | awk '/^boxes/{split($0,a," next "); split(a[2],b," "); if(b[1]+0>m)m=b[1]+0} END{print m+0}')
  [ "$i" -ge 1093061 ] && { echo done; exit 0; }
  ./bin/cert 1.5 24 450 .25 20261227 top35s.bin "$i" 2000000 138 run/acc > "run/tmp_$i.txt" 2>&1 && mv "run/tmp_$i.txt" "run/log_$i.txt" || exit 1
  echo "$(date -u +%H:%M:%S) $(head -1 "run/log_$i.txt" | cut -c1-240)" >> run/progress.txt
done
tail -4 run/progress.txt | cut -c1-120
