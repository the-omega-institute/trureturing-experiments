#!/bin/sh
# 逐个重跑 rh-sentence-lean-fragment-criterion.md 的全部程序，一次一个进程。
# 用法：sh run_all.sh        三到五分钟；只用 Python 标准库；随机样本用固定的种子，每次输出相同。
# 每个程序先原样运行，必须成功；coding_check、rank_check、tests 再各改坏一处定义或规则重跑，必须失败，而且失败里要有指定的那一条。
# 末行 RESULT: as stated 表示全部如此，RESULT: FAILED 表示有不符。
set -u
cd "$(dirname "$0")" || exit 2
T=$(mktemp -d) || exit 2
trap 'rm -rf "$T"' EXIT
trap 'exit 130' INT TERM
export PYTHONDONTWRITEBYTECODE=1
fail=0
run() {                          # run <要求的末行> <要求的退出码> <程序与参数>
  line=$1; status=$2; shift 2
  python3 "$@" > "$T/out" 2>&1; got=$?
  if [ "$got" -ne "$status" ] || [ "$(tail -n 1 "$T/out")" != "$line" ]; then
    cat "$T/out"; echo "UNEXPECTED (exit status $got): python3 $*"; fail=1
  fi
}
pass() {
  echo "== python3 $*"
  run 'RESULT: as stated' 0 "$@"; cat "$T/out"
}
refuse() {                       # refuse <失败里必须有的字样> <程序与参数>
  why=$1; shift
  echo "== python3 $*    （对照：必须失败）"
  run 'RESULT: FAILED' 1 "$@"
  grep -E '^(FAIL|BAD |改坏的规则)' "$T/out"; tail -n 2 "$T/out"
  if ! grep -E '^(FAIL|BAD )' "$T/out" | grep -q -F -e "$why"; then
    echo "UNEXPECTED: 失败里没有“$why”"; fail=1
  fi
}
pass coding_check.py
refuse 'var 0 与 bot 的值不同' coding_check.py flat
# 下面两个的主体出自独立复核者。axiom_constants.py 演示：不比对标准声明时，演算的其余规则挡不住的三个环境。
pass axiom_constants.py
pass variants.py
pass rank_check.py
refuse '(Sigma x:Nat, N x)' rank_check.py no-sigma
refuse '(Nat -> Type<w>)' rank_check.py sharp-w
refuse '(Pi x:Nat, N x)' rank_check.py no-sharp
refuse '(Pi x:Nat, N x)' rank_check.py no-sup
refuse '(Nat -> Prop)' rank_check.py free-domain
pass tests.py
refuse '(a) M: X |-> (X -> Prop)' tests.py no-sigma
refuse 'A13 X : Type<w+1> 推出' tests.py sharp-w
refuse '层数 Pi n, N n : Type<w+1>' tests.py no-sharp
refuse '(a) M: X |-> (X -> Prop)' tests.py no-sup
refuse 'Type : Type' tests.py free-domain
refuse 'A12 rfl : Type<1> = Type<2>' tests.py erased
refuse 'A11 定义域逆变：直接用' tests.py no-eq
refuse 'A16 Exists 消去到 Type' tests.py big-elim
refuse 'A24 由它造出 falso : False' tests.py no-block
refuse 'A24 def X : False := X' tests.py no-order
refuse 'A24 (fun X : Type<1> => X) M0' tests.py untyped
if [ "$fail" -eq 0 ]; then echo 'RESULT: as stated'; else echo 'RESULT: FAILED'; fi
exit "$fail"
