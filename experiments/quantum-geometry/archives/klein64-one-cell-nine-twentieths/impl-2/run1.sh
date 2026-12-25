#!/bin/bash
# one certificate run: run1.sh REG DES cn cd hn hd [K N]   (output in runs/)
cd "$(dirname "$0")"
R=$1; D=$2; cn=$3; cd_=$4; hn=$5; hd=$6; K=${7:-0}; N=${8:-1}; shift $(( $# < 8 ? $# : 8 ))
EXTRA="$*"
f=runs/R${R}_d${D}_${cn}-${cd_}_${hn}-${hd}_p${K}of${N}${EXTRA:+_$(echo $EXTRA | tr ' ' '_')}.out
./cert17 $R $D $cn $cd_ $hn $hd piece $K $N time 570 $EXTRA > $f 2>&1
echo "exit $?" >> $f
tail -3 $f
