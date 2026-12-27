"""独立复核者所写：fol.py 的六种误用，都必须被拒。经 run_all.sh premise 运行。"""
import sys
import fol
from fol import *
refused = []
def bad(name, f):
    try: f(); print('!! 接受  ', name); refused.append(False)
    except ProofError as e: print('拒绝  ', name, '--', str(e)[:80]); refused.append(True)
x, X, k = mk('v', 'x'), mk('v', '_T5X'), mk('v', 'k'); triv = abstr(mk('=', x, x), x)
bad('T5_0 取 k = S0（T_N 没有这一条）', lambda: T5_0(S(Z), triv))
bad('T5_0 取变元 k', lambda: T5_0(k, triv))
bad('(T5) 的公式里含被定义的 X', lambda: T5(S(Z), abstr(Neg(In(x, X)), x)))
bad('(T5) 当成不带 Suc 前提的命题用', lambda: mp(mp(T5(S(Z), triv), mp(T2aS(Z), T2a0())), N3a()))
bad('假设里有 x 时对 x 作全称', lambda: allI(x, hyp(mk('=', x, Z))))
def noN3():
    raise ProofError('没有 (N3)')
import t_side as T
keep = fol.N3c; fol.N3c = noN3
bad('去掉 (N3) 的 pd 1 = 0 以后重跑等价的推导', lambda: T.theorem_A())
fol.N3c = keep
t, _ = T.theorem_A(); print('恢复以后：闭定理', is_T_theorem(t))
ok = len(refused) == 6 and all(refused) and is_T_theorem(t); print('RESULT: as stated' if ok else 'RESULT: FAILED'); sys.exit(0 if ok else 1)
