#!/bin/sh
# 重跑 rh-sentence-frozen-proof-level-survey.md 的全部计数，与复核说明的六个层数程序。
# 用法：sh run_all.sh <上游仓库的检出目录>        约两分钟；只用 git、POSIX 工具与 Python 标准库。
# 只读上游仓库。计数脚本把源码副本与清单写在自己所在的目录里，所以这里先把它们抄到临时目录再运行，结束时删掉临时目录。
# 十五份输出的摘要要与 expected.sha256 逐个相同；六个层数程序各要以退出码 0 和末行 RESULT: as stated 结束。
# 末行 RESULT: as stated 表示全部如此，RESULT: FAILED 表示有不符。
set -u
[ $# -eq 1 ] || { echo "用法：sh run_all.sh <上游仓库的检出目录>" >&2; exit 2; }
T=$(cd "$1" && pwd) || exit 2
H=$(cd "$(dirname "$0")" && pwd) || exit 2
W=$(mktemp -d) || exit 2
trap 'rm -rf "$W"' EXIT
trap 'exit 130' INT TERM
export PYTHONDONTWRITEBYTECODE=1
fail=0
for f in scan.sh sample.sh dist.sh part.sh induct.sh imports.sh closure.sh chain.sh \
  typedefs.py structfields.py selfrec.py polydata.py typeind.py padictest.py cmdlines.py \
  imports_args.txt chain_args.txt; do
  cp "$H/$f" "$W/$f" || exit 2
done
step() {                         # step <输出文件> <命令与参数>
  out=$1; shift
  echo "== $* > $out"
  ( cd "$W" && "$@" > "$out" ) || { echo "UNEXPECTED: $* 失败"; fail=1; }
}
step scan.tsv env T="$T" sh scan.sh
step dist.tsv sh dist.sh
step part.txt sh part.sh
step induct.txt sh induct.sh
step imports.txt sh imports.sh "$(cat "$H/imports_args.txt")"
step closure.tsv sh closure.sh
step chain.txt sh chain.sh "$(cat "$H/chain_args.txt")"
step typedefs.txt python3 -I typedefs.py
step structfields.txt python3 -I structfields.py
step selfrec.txt python3 -I selfrec.py f_arrow.txt
step selfrec_all.txt python3 -I selfrec.py files.txt
step polydata.txt python3 -I polydata.py
step typeind.txt python3 -I typeind.py
step padictest.txt python3 -I padictest.py
step cmdlines.tsv python3 -I cmdlines.py
echo "== 十五份输出的摘要"
( cd "$W" && sha256sum -c "$H/expected.sha256" ) || { echo "UNEXPECTED: 输出与 expected.sha256 不同"; fail=1; }
for p in levels.py ineq.py ineq_controls.py toys.py toys2.py toys3.py; do
  echo "== python3 $p"
  python3 "$H/$p" > "$W/out" 2>&1; got=$?
  tail -n 1 "$W/out"
  if [ "$got" -ne 0 ] || [ "$(tail -n 1 "$W/out")" != 'RESULT: as stated' ]; then
    cat "$W/out"; echo "UNEXPECTED (exit status $got): python3 $p"; fail=1
  fi
done
if [ "$fail" -eq 0 ]; then echo 'RESULT: as stated'; else echo 'RESULT: FAILED'; fi
exit "$fail"
