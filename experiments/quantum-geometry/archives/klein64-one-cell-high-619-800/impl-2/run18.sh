#!/bin/bash
# run18.sh ID SECONDS TAG [opts...]   -- start a certificate run for rectangle ID of params.txt (whole l range [0, W/4])
# run18.sh RESUME TAG SECONDS          -- continue a checkpointed run
# output appended to runs/<TAG>.out, checkpoint runs/<TAG>.ckpt
cd "$(dirname "$0")" || exit 2
if [ "$1" = RESUME ]; then
  tag=$2; secs=$3
  ./src/cert18 RESUME runs/$tag.ckpt $secs >> runs/$tag.out
  tail -n 1 runs/$tag.out | sed "s|^|[$tag] |"
  exit 0
fi
id=$1; secs=$2; tag=$3; shift 3
TH_n=${TH_n:-33}; TH_d=${TH_d:-64}; G_n=${G_n:-1025}; G_d=${G_d:-1024}
read _ ca_n ca_d cb_n cb_d k_n k_d xl_n xl_d W_n W_d LW_n LW_d <<< "$(grep "^$id " params.txt)"
[ -n "$K_n" ] && { k_n=$K_n; k_d=$K_d; }
[ -n "$CB_n" ] && { cb_n=$CB_n; cb_d=$CB_d; }
[ -n "$CA_n" ] && { ca_n=$CA_n; ca_d=$CA_d; }
L0_n=${L0_n:-0}; L0_d=${L0_d:-1}; L1_n=${L1_n:-$W_n}; L1_d=${L1_d:-$((4*W_d))}
./src/cert18 RUN $ca_n $ca_d $cb_n $cb_d $k_n $k_d $TH_n $TH_d $G_n $G_d $xl_n $xl_d $W_n $W_d $LW_n $LW_d $L0_n $L0_d $L1_n $L1_d 60 $secs runs/$tag.ckpt "$@" > runs/$tag.out
tail -n 1 runs/$tag.out | sed "s|^|[$tag] |"
