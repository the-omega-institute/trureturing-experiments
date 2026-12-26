"""第 3.6 节结构递归 J 的有限核对：J 沿标准的基本列展开，精确到深度 6，每处取前三支。只用标准库，不是证明。
层用符号表示：'nat'，('pow', A)，('sum', g)，g 是从自然数到层的函数。"""
import sys
sys.setrecursionlimit(20000)
def Lim(k, g):                                   # Lim k : (Nat → Fun k) → Fun k
    return ('sum', g) if k == 0 else (lambda x: Lim(k - 1, lambda n: g(n)(x)))
def it(f, n, x):                                 # iter f n x
    for _ in range(n): x = f(x)
    return x
def Sk(k):                                       # Sk k : Fun (k+1)
    if k == 0: return lambda X: ('pow', X)
    return lambda f: (lambda x: Lim(k - 1, lambda n: it(f, n, x)))
def J(a, k, X):                                  # J a k X 读作 “X + a”，在第 k 级函数类型上
    if a is None: return X
    e, n, r = a; return J(r, k, it(J(e, k + 1, Sk(k)), n + 1, X))
def lay(a): return J(a, 0, 'nat')
# 序数写成指数的非增列表，指数同样写法；fs 是极限序数的标准基本列，exp 是预期的层
def tolist(a): return [] if a is None else [tolist(a[0])] * (a[1] + 1) + tolist(a[2])
def fs(l, n): b, e = l[:-1], l[-1]; return b + [e[:-1]] * n if e[-1] == [] else b + [fs(e, n)]
def exp(l): return 'nat' if not l else ('pow', exp(l[:-1])) if l[-1] == [] else ('sum', lambda n: exp(fs(l, n)))
cnt = 0
def same(A, B, d):
    global cnt; cnt += 1
    if d == 0: return True
    if A == 'nat' or B == 'nat': return A == B
    if A[0] != B[0]: return False
    if A[0] == 'pow': return same(A[1], B[1], d - 1)
    return all(same(A[1](n), B[1](n), d - 1) for n in range(3))
o = None; one = (o, 0, o); two = (o, 1, o); w = (one, 0, o); w1 = (one, 0, one)
tests = {'0': o, '1': one, '3': (o, 2, o), 'ω': w, 'ω+2': (one, 0, two), 'ω·2': (one, 1, o), 'ω·2+1': (one, 1, one), 'ω^2': (two, 0, o), 'ω^2+ω': (two, 0, w), 'ω^3': ((o, 2, o), 0, o), 'ω^ω': (w, 0, o),
 'ω^ω+ω^2+1': (w, 0, (two, 0, one)), 'ω^(ω+1)': (w1, 0, o), 'ω^(ω·2)': ((one, 1, o), 0, o), 'ω^(ω^2)': ((two, 0, o), 0, o), 'ω^(ω^ω)': ((w, 0, o), 0, o), 'ω^(ω^(ω+1))': ((w1, 0, o), 0, o)}
bad = [name for name, a in tests.items() if not same(lay(a), exp(tolist(a)), 6)]
if same(lay(w1), exp(tolist(w)), 6): bad.append('对照：ω+1 与 ω 的层不应相同')
print('J 沿标准基本列展开：%d 个记号，直到 ω^(ω^(ω+1))，共比较 %d 个结点；不符 %s' % (len(tests), cnt, bad or '没有'))
print('RESULT: FAILED' if bad else 'RESULT: as stated'); sys.exit(1 if bad else 0)
