#!/bin/bash
# usage: run.sh NAME REGION c0 c1 b [extra args...]   (one region, one c-range, foreground, < 10 min)
cd "$(dirname "$0")"
name=$1; R=$2; c0=$3; c1=$4; b=$5; shift 5
timeout 595 ./cert16 box $R $c0 $c1 b=$b tl=570 "$@" > out/$name.out
ec=$?
echo "$name exit=$ec $(grep -o 'tree nodes [0-9]*\|max depth [0-9]*\|[0-9]*s -> [A-Z]*' out/$name.out | tr '\n' ' ')"
