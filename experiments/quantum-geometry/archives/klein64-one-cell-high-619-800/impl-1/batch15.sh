#!/bin/bash
# 顺序跑若干段：batch15.sh "ca_n ca_d cb_n cb_d k_n k_d TH_n TH_d g_n g_d" ...（每个参数一段）
cd "$(dirname "$0")" || exit 2
for seg in "$@"; do ./run15.sh $seg; done
