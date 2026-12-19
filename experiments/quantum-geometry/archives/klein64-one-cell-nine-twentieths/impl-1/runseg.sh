#!/bin/sh
# s12: one certificate job with the final program.  Usage: ./runseg.sh REGION DESIGN cn cd hn hd [PART]
# writes cout/f_<design>_<region>_<cn>-<cd>_<hn>-<hd>[_<part>].out ; time limit 585 s per job
cd "$(dirname "$0")" || exit 2
R=$1; D=$2; P=${7:-}
tag=$(basename "$D" .txt)_${R}_$3-$4_$5-$6
[ -n "$P" ] && tag=${tag}_$(echo "$P" | tr ' ' '.')
if [ -n "$P" ]; then CERT_PART="$P"; export CERT_PART; fi
CERT_TRIAL=0 timeout 595 ./cert12 "$R" "$D" "$3" "$4" "$5" "$6" 60 585 > "cout/f_$tag.out"
e=$?
echo "$tag exit $e: $(tail -1 cout/f_$tag.out)"
