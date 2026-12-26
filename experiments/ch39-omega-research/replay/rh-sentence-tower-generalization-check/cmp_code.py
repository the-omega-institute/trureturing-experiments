"""独立复核者所写：oneway.py、t_side.py 里的 Φ 是否逐字等于 phi.py 里定理 A 的代码 PHI（对任意记号系统）。
用法：python3 cmp_code.py <本目录的路径>。经 run_all.sh premise 运行。"""
import sys, os
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import t_side as T
sys.path.insert(0, os.path.abspath(sys.argv[1])); os.environ['NOTATION'] = ''
import phi2 as TW, kernel as K
T1 = {'tv': 'var', 'tc': 'cn', 't1': 'f1', 't2': 'f2', 'ti': 'io', 'Fbot': 'bot', 'Feq': 'eq', 'Fin': 'mem', 'Flv': 'lv', 'Fand': 'and', 'For': 'or', 'Fimp': 'imp', 'Fall': 'all', 'Fex': 'ex'}
def num(t):
    n = 0
    while True:
        h, xs = K.spine(K.whnf(t))
        if h.a == 'zero': return n
        assert h.a == 'succ'; n += 1; t = xs[0]
def dec(t):
    h, xs = K.spine(K.whnf(t)); k = T1[h.a]
    if k in ('var', 'cn'): return (k, num(xs[0]))
    if k in ('f1', 'f2'): return (k, xs[0].a if xs[0].t == 'c' else '?') + tuple(dec(x) for x in xs[1:])
    return (k,) + tuple(dec(x) for x in xs)
G = {'=': 'eq', '&': 'and', '|': 'or', '>': 'imp', 'A': 'all', 'E': 'ex'}
def conv(t):                                     # fol.py 的语法树（同是 de Bruijn 下标）→ 元组
    g, a = t.tag, t.args
    if g == 'b': return ('var', a[0])
    if g == '0': return ('cn', 0)
    if g == 'S': return ('f1', 'succ', conv(a[0]))
    if g == '+': return ('f2', TW.addN.a, conv(a[0]), conv(a[1]))
    if g == '*': return ('f2', TW.mulN.a, conv(a[0]), conv(a[1]))
    if g == 'F': return ('bot',)
    if g == 'P': return ({'Lv': 'lv', 'in': 'mem'}[a[0]], conv(a[1]), conv(a[2]))
    return (G[g],) + tuple(conv(x) for x in a)
def size(e): return 1 + sum(size(x) for x in e if isinstance(x, tuple))
code, mine = dec(TW.PHI), conv(T.Phi())
print('PHI 的代码与 Φ 逐字相同：', code == mine, '；结点', size(code), size(mine))
wrong = conv(T.ALLn(lambda m: T.IMP(T.LeN(T.TWO, m), T.R(m)))); print('改动一处的公式相同（必须是 False）：', wrong == code)
ok = code == mine and wrong != code; print('RESULT: as stated' if ok else 'RESULT: FAILED'); sys.exit(0 if ok else 1)
