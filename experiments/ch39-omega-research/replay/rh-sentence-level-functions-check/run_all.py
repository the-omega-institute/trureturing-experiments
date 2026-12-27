"""一条命令跑完：python3 -B run_all.py        约六分钟，机器忙时到九分钟；一次一个进程；只用标准库；不写文件，不联网。
一、归档的 13 个程序各跑两遍：在它自己的目录里用原检查器，再用本目录改过的检查器，输出必须逐字相同，末行是 RESULT: as stated；
二、归档的 16 种改坏的规则在改过的检查器上重跑，必须失败，而且失败里有指定的那一条（归档 run_all.sh 的单子）；
三、新程序：样例、必须拒绝的例子、把新规则放宽一点、数值核对、四处热点。
末行 RESULT: as stated 表示全部如此，RESULT: FAILED 表示有不符。
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DIRS = [os.path.normpath(os.path.join(HERE, '..', d)) for d in ('rh-sentence-lean-fragment-criterion-check', 'rh-sentence-frozen-proof-level-survey-check')]
OK = 'RESULT: as stated'
bad = 0

ARCHIVED = ['axiom_constants', 'variants', 'quot_two_grades', 'nat_in_prop', 'rank_check', 'tests', 'coding_check', 'copies',
            'standard_list', 'value_sentences', 'toys', 'toys2', 'toys3']
BROKEN = [('rank_check', 'no-sigma', '(Sigma x:Nat, N x)'), ('rank_check', 'sharp-w', '(Nat -> Type<w>)'),
          ('rank_check', 'no-sharp', '(Pi x:Nat, N x)'), ('rank_check', 'no-sup', '(Pi x:Nat, N x)'),
          ('rank_check', 'free-domain', '(Nat -> Prop)'), ('tests', 'no-sigma', '(a) M: X |-> (X -> Prop)'),
          ('tests', 'sharp-w', 'A13 X : Type<w+1> 推出'), ('tests', 'no-sharp', '层数 Pi n, N n : Type<w+1>'),
          ('tests', 'no-sup', '(a) M: X |-> (X -> Prop)'), ('tests', 'free-domain', 'Type : Type'),
          ('tests', 'erased', 'A12 rfl : Type<1> = Type<2>'), ('tests', 'no-eq', 'A11 定义域逆变：直接用'),
          ('tests', 'big-elim', 'A16 Exists 消去到 Type'), ('tests', 'no-block', 'A24 由它造出 falso : False'),
          ('tests', 'no-order', 'A24 def X : False := X'), ('tests', 'untyped', 'A24 (fun X : Type<1> => X) M0')]
NEW = ['new_tests', 'new_reject', 'new_broken', 'new_rank_check', 'hotspots']


def run(cwd, *args):
    t = time.time()
    p = subprocess.run([sys.executable, '-B', *args], cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       env={**os.environ, 'PYTHONDONTWRITEBYTECODE': '1', 'PYTHONIOENCODING': 'utf-8'})
    out = p.stdout.decode('utf-8')
    return p.returncode, out, out.rstrip().split('\n')[-1], time.time() - t


def say(ok, what, note, secs):
    global bad
    bad += not ok
    print('%s  %-40s %-34s %5.1f 秒' % ('ok  ' if ok else 'FAIL', what, note, secs), flush=True)



print('== 一、归档的样例：原检查器与改过的检查器 ==')
for f in ARCHIVED:
    OLD = [d for d in DIRS if os.path.isfile(os.path.join(d, f + '.py'))][0]
    a, b = run(OLD, f + '.py'), run(HERE, 'run_orig.py', f + '.py')
    ok = a[1] == b[1] and a[0] == b[0] == 0 and a[2] == OK
    say(ok, f + '.py', '输出逐字相同，%d 行' % len(a[1].splitlines()) if ok else '不同：%s / %s' % (a[2], b[2]), a[3] + b[3])

print('\n== 二、归档的改坏的规则：必须失败 ==')
for f, v, why in BROKEN:
    c, out, last, t = run(HERE, 'run_orig.py', f + '.py', v)
    hit = [x for x in out.splitlines() if x.startswith(('FAIL', 'BAD ')) and why in x]
    say(c == 1 and last == 'RESULT: FAILED' and bool(hit), '%s.py %s' % (f, v), '失败里有“%s”' % why if hit else '没有命中“%s”' % why, t)

print('\n== 三、新程序 ==')
for f in NEW:
    c, out, last, t = run(HERE, f + '.py')
    print(out, end='')
    say(c == 0 and last == OK, f + '.py', last, t)
    print()
print('全部 %d 项，%d 项与期望不符' % (len(ARCHIVED) + len(BROKEN) + len(NEW), bad))
print('RESULT: FAILED' if bad else OK)
sys.exit(1 if bad else 0)
