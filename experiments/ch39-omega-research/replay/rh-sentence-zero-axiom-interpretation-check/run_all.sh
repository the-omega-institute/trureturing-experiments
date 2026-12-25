#!/bin/sh
# 重跑全部检查，只用 Python 标准库。用法：sh run_all.sh
# 文件注释里的“原文”指上一级目录的 rh-sentence-zero-axiom-interpretation.md，
# “复核笔记”指上一级目录的 rh-sentence-zero-axiom-interpretation-review.md。
# kernel.py 是检查器的内核（定义等式只有 β、δ、ι，没有公理）；elab.py 是不可信的前端。
cd "$(dirname "$0")" || exit 1
python3 --version
echo "== 1. 手写的引理、求值核对与反面测试"
python3 -I run.py 00_prelude.mini 10_model.mini 20_lemmas.mini 21_negative.mini 22_mk_positive.mini 30_axioms.mini 40_nat.mini 41_negative.mini 42_eval.mini 50_repr.mini 51_literal.mini 60_arith.mini; echo "exit $?"
echo "== 2. 变异测试"
python3 -I mutate.py; echo "exit $?"
echo "== 3. 由公式语法生成的译式与实例"
python3 -I instances.py 1000 6838; echo "exit $?"
echo "== 4. 换一个种子"
python3 -I instances.py 300 152; echo "exit $?"
echo "== 5. 用独立的规范形裁决定义等式"
python3 -I nf_check.py 1000 2; echo "exit $?"
echo "== 6. 在标准模型里对算术句求值"
python3 -I sem_check.py 8; echo "exit $?"
echo "== 7. 有限算术核对"
python3 -I check_arith.py 1000; echo "exit $?"
