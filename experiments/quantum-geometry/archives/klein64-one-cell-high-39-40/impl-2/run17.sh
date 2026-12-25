#!/bin/bash
# run17.sh PARAMFILE ID SECONDS TAG [opts...]   -- certificate run for rectangle ID of PARAMFILE (whole l range [0, W/4])
# PARAMFILE rows: id ca_n ca_d cb_n cb_d k_n k_d xlo_n xlo_d W_n W_d LW_n LW_d [TH_n TH_d g_n g_d]
# run17.sh RESUME TAG SECONDS
cd "$(dirname "$0")" || exit 2
BIN=${BIN:-./src/cert18}
if [ "$1" = RESUME ]; then
  tag=$2; secs=$3
  $BIN RESUME runs/$tag.ckpt $secs >> runs/$tag.out
  tail -n 1 runs/$tag.out | sed "s|^|[$tag] |"
  exit 0
fi
pf=$1; id=$2; secs=$3; tag=$4; shift 4
read _ ca_n ca_d cb_n cb_d k_n k_d xl_n xl_d W_n W_d LW_n LW_d TH_n TH_d G_n G_d <<< "$(grep "^$id " $pf)"
TH_n=${TH_n:-33}; TH_d=${TH_d:-64}; G_n=${G_n:-1025}; G_d=${G_d:-1024}
L0_n=${L0_n:-0}; L0_d=${L0_d:-1}; L1_n=${L1_n:-$W_n}; L1_d=${L1_d:-$((4*W_d))}
$BIN RUN $ca_n $ca_d $cb_n $cb_d $k_n $k_d $TH_n $TH_d $G_n $G_d $xl_n $xl_d $W_n $W_d $LW_n $LW_d $L0_n $L0_d $L1_n $L1_d 60 $secs runs/$tag.ckpt "$@" > runs/$tag.out
tail -n 1 runs/$tag.out | sed "s|^|[$tag] |"
