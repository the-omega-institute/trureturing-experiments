#!/bin/sh
# 重跑全部检查，只用 Python 标准库。用法：sh run_all.sh
# 文件注释里的“原文”指上一级目录的 rh-sentence-zero-axiom-interpretation.md，
# “复核”指上一级目录的 rh-sentence-zero-axiom-interpretation-review.md。
# compare_mini.py 与 compare_phi.py 读取上一级目录
# rh-sentence-zero-axiom-interpretation-check/ 里的 .mini 文件。
# fol.py、hilbert.py、minikernel.py 是三个小检查器；second_reader.py 是第二读者另写的核对。
cd "$(dirname "$0")" || exit 1
python3 --version
for f in check_identities pa_lemmas hilbert t_side audit_T rows_L0 sound_L0 l0_check mutate eval_defs compare_mini compare_phi check_interface second_reader; do
  echo "== $f"
  python3 -B "$f.py"; echo "exit $?"
done
