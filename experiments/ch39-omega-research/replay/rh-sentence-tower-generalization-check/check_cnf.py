"""第 2.1–2.6 节定义的独立核对：ε₀ 与 ε_X 的记号，有限样本，精确计算，只用标准库。不是证明。
照抄正文的 cmp、nf、kdC、pdC、scC、编码，然后核对：比较函数是严格全序；类别与前驱和次序相容（条件 (N4)）：
类别 1 的记号，pd 是样本中紧邻的前元；类别 2 的记号 p，对样本中每个 q ≺ p，后继记号 sc q 合法并且 q ≺ sc q ≺ p；编码往返，(N0)(N2)(N3)。"""
import functools, sys
from math import isqrt
sys.setrecursionlimit(10000)
bad = []
def need(ok, what):
    if not ok: bad.append(what)
LT, EQ, GT = -1, 0, 1
def cmpN(a, b): return (a > b) - (a < b)
def thn(x, y): return y if x == EQ else x
# --- 第 2.1–2.5 节：o = None，w e n r = (e, n, r)，读作 ω^e·(n+1) + r ---
ONE = (None, 0, None)
def cmp(a, b):
    if a is None: return EQ if b is None else LT
    if b is None: return GT
    return thn(cmp(a[0], b[0]), thn(cmpN(a[1], b[1]), cmp(a[2], b[2])))
def hd(r, e): return True if r is None else cmp(r[0], e) == LT
def nf(a): return True if a is None else nf(a[0]) and nf(a[2]) and hd(a[2], a[0])
def kdC(a):
    if a is None: return 0
    e, n, r = a
    if r is None: return 1 if e is None else 2
    return kdC(r)
def pdC(a):
    if a is None: return None
    e, n, r = a
    if r is None: return (None, n - 1, None) if e is None and n > 0 else None
    return (e, n, pdC(r))
def scC(a):
    if a is None: return ONE
    e, n, r = a
    if r is None: return (None, n + 1, None) if e is None else (e, n, ONE)
    return (e, n, scC(r))
def tri(s): return s * (s + 1) // 2
def cpair(a, b): return tri(a + b) + b
def unp(n): s = (isqrt(8 * n + 1) - 1) // 2; b = n - tri(s); return (s - b, b)      # 迭代 unp (n+1) = nxt (unp n) 的闭式
def cd(a): return 0 if a is None else 1 + cpair(cd(a[0]), cpair(a[1], cd(a[2])))
def dc(n):
    if n == 0: return None
    e, q = unp(n - 1); c, r = unp(q); return (dc(e), c, dc(r))
def ix(n): return cd(dc(n)) == n and nf(dc(n))
def lt(m, n): return ix(m) and ix(n) and cmp(dc(m), dc(n)) == LT
def kd(n): return kdC(dc(n))
def pd(n): return cd(pdC(dc(n)))
# --- 第 2.6 节：另有原子 ('a', x)，读作 ε_x；样本取 X = {0, 1, 2} ---
def isa(t): return t is not None and t[0] == 'a'
def cx(a, b):
    if a is None: return EQ if b is None else LT
    if b is None: return GT
    if isa(a) and isa(b): return cmpN(a[1], b[1])
    if isa(a): return GT if cx(a, b[0]) == GT else LT
    if isa(b): return LT if cx(a[0], b) == LT else GT
    return thn(cx(a[0], b[0]), thn(cmpN(a[1], b[1]), cx(a[2], b[2])))
def hx(r, e): return True if r is None else (cx(r, e) if isa(r) else cx(r[0], e)) == LT
def nx(a): return True if a is None or isa(a) else nx(a[0]) and nx(a[2]) and hx(a[2], a[0]) and not (isa(a[0]) and a[1] == 0 and a[2] is None)
def kx(a):
    if a is None: return 0
    if isa(a): return 2
    return (1 if a[0] is None else 2) if a[2] is None else kx(a[2])
def wN(e, n, r): return e if isa(e) and n == 0 and r is None else (e, n, r)
def px(a):
    if a is None or isa(a): return None
    e, n, r = a
    if r is None: return (None, n - 1, None) if e is None and n > 0 else None
    return None if isa(r) else wN(e, n, px(r))
def sx(a):
    if a is None: return ONE
    if isa(a): return (a, 0, ONE)
    e, n, r = a
    if r is None: return (None, n + 1, None) if e is None else (e, n, ONE)
    return (e, n, sx(r)) if not isa(r) else (e, n, (r, 0, ONE))

def order(name, T, legal, c, k, p, s):           # 一个样本 T 上的次序，以及类别、前驱与次序相容
    N = [a for a in T if legal(a)]
    need(all((c(a, b) == EQ) == (a == b) and c(a, b) == -c(b, a) for a in N for b in N), name + '：相等与反对称')
    N.sort(key=functools.cmp_to_key(c)); need(all(c(N[i], N[j]) == LT for i in range(len(N)) for j in range(i + 1, len(N))), name + '：传递')
    n1 = n2 = 0
    for i, a in enumerate(N):
        need((k(a) == 0) == (a is None) and k(a) in (0, 1, 2), name + '：类别 0'); q = s(a); need(legal(q) and k(q) == 1 and p(q) == a and c(a, q) == LT, name + '：后继')
        if k(a) == 1: q = p(a); n1 += 1; need(legal(q) and c(q, a) == LT and c(N[i - 1], q) != GT and s(q) == a, name + '：前驱紧邻')
        if k(a) == 2:
            for q in N[:i]: n2 += 1; need(c(s(q), a) == LT, name + '：类别 2 却有紧邻前元')
    print('%s：%d 个合法记号，严格全序；类别 1 的 %d 个，前驱紧邻；类别 2 的记号与更小记号共 %d 对，中间都有合法记号' % (name, len(N), n1, n2))
def terms(cur, depth, coef, cap):
    for _ in range(depth): cur = sorted(set(cur) | {(e, n, r) for e in cur for r in cur for n in range(coef)}, key=repr)[:cap]
    return cur
if __name__ == '__main__':
    order('ε₀', terms([None], 3, 2, 900), nf, cmp, kdC, pdC, scC)
    order('ε_X', terms([None, ('a', 0), ('a', 1), ('a', 2)], 2, 2, 2500), nx, cx, kx, px, sx)
    need(px((('a', 0), 0, ONE)) == ('a', 0) and kx(ONE) == 1, 'ε_0 + 1 的前驱是 ε_0')
    p = (0, 0)
    for n in range(20000): need(unp(n) == p and cpair(*p) == n and max(p) <= n, '配对'); p = (p[1] + 1, 0) if p[0] == 0 else (p[0] - 1, p[1] + 1)
    small = terms([None], 2, 3, 900); need(all(dc(cd(a)) == a for a in small) and cd(ONE) == 1, '编码往返')
    fld = [n for n in range(4000) if ix(n)]; need(ix(0) and kd(0) == 0 and ix(1) and kd(1) == 1 and pd(1) == 0, '(N0)(N3)'); need(all(lt(pd(n), n) for n in fld if kd(n) == 1), '(N2)')
    print('编码往返 %d 个；4000 以下的合法编码 %d 个，(N0)(N2)(N3) 成立' % (len(small), len(fld)))
    print('不符：', sorted(set(bad))[:5] if bad else '没有'); print('RESULT: FAILED' if bad else 'RESULT: as stated'); sys.exit(1 if bad else 0)
