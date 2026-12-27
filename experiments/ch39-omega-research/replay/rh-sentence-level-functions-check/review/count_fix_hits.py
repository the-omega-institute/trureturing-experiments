"""数一数作者的一个程序碰到归档时补的两处检查各多少次。
两处是：层函数的系数不许为负（level）；限制类型 A|<l> 里面的 A 先查类型再归约（typed）。
用法：python3 -B count_fix_hits.py <上一级目录里的程序>
被运行的程序照常输出；标准错误的末行给出 level 与 typed 被调用的次数，以及其中有多少次碰到负系数、碰到限制类型。
负系数的次数是零，说明那个程序的结果不依赖补上的第一处。new_rank_check.py 不能这样跑：它要求自己先装入检查器。
复核时的原程序名是 with_fix.py，那时检查器还没有补，由它临时补上再运行；归档的检查器已经补上，这里只留计数。
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CK_DIR = os.path.dirname(HERE)
name = sys.argv[1]
sys.path.insert(0, CK_DIR)
import checker                                                    # noqa: E402

CK = checker.Checker
LEVEL0, TYPED0 = CK.level, CK.typed
N = {'level': 0, '负系数': 0, 'typed': 0, 'Res': 0}


def level(self, ctx, g):
    N['level'] += 1
    if any(k < 0 for _, atoms in g[1] for _t, k in atoms):
        N['负系数'] += 1
    return LEVEL0(self, ctx, g)


def typed(self, ctx, T):
    N['typed'] += 1
    if T[0] == 'Res':
        N['Res'] += 1
    TYPED0(self, ctx, T)


CK.level, CK.typed = level, typed
sys.argv = [os.path.join(CK_DIR, name)]
try:
    runpy.run_path(os.path.join(CK_DIR, name), run_name='__main__')
finally:
    print(' '.join('%s=%d' % kv for kv in N.items()), file=sys.stderr)
