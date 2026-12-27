"""第 2.7 节定义的独立核对：Γ 记号，有限样本，精确计算，只用标准库。不是证明。用法：python3 check_gam.py [wrong]。
照抄正文的 cmpF、sz、cmp、pn、kd、pd、编码。原子 a x 读作 Γ_x，x 取第 2.5 节的 ε₀ 记号。核对：
1. 把合法记号换算成通常的 Veblen 范式（不跳过不动点），用另写的比较函数比较，与 cmp 逐对相同；本身就是通常范式的记号，按通常读法比较也相同；
2. 燃料加大时比较值不变；3. 类别与次序相容（条件 (N4)），见 compat；4. 编码往返，(N0)(N2)(N3)，类别里内置的检查从不失败。
参数 wrong 是对照：把末项为 φ̄_0(a x) 的记号算作类别 2（看读出的序数值会这样算），第 3 项必须失败。"""
import itertools, math, sys
import check_cnf as E
sys.setrecursionlimit(10000)
WRONG = sys.argv[1:] == ['wrong']; bad = []
def need(ok, what):
    if not ok: bad.append(what)
O = ()                                           # 记号：() 是 0；('v', a, b, n, r) 读作 φ̄_a(b)·(n+1) + r；('a', x)，x 是 ε₀ 记号
def V(a, b, n=0, r=O): return ('v', a, b, n, r)
def A(x): return ('a', x)
LT, EQ, GT = -1, 0, 1
f1 = lambda x: LT if x == LT else GT
f2 = lambda x: GT if x == GT else LT
thn = lambda x, y: y if x == EQ else x
c3 = lambda m, n: (m > n) - (m < n)
isa = lambda x: x != O and x[0] == 'a'
def cmpF(k, x, y):
    if k == 0: return GT
    k -= 1
    if x == O: return EQ if y == O else LT
    if x[0] == 'a':
        if y == O: return GT
        if y[0] == 'a': return E.cmp(x[1], y[1])
        u, v = cmpF(k, x, y[1]), cmpF(k, x, y[2]); return LT if u != GT else f2(v)
    _, a, b, n, r = x
    if y == O: return GT
    if y[0] == 'a': u, v = cmpF(k, a, y), cmpF(k, b, y); return f1(v) if u == LT else GT
    _, c, d, m, s = y; t = cmpF(k, a, c)
    p = f1(cmpF(k, b, V(c, d))) if t == LT else cmpF(k, b, d) if t == EQ else f2(cmpF(k, V(a, b), d))
    return thn(p, thn(c3(n, m), cmpF(k, r, s)))
def sz(x): return 1 if x == O or x[0] == 'a' else 1 + sz(x[1]) + sz(x[2]) + sz(x[4])
def cmp(x, y): return cmpF(sz(x) + sz(y), x, y)
def hd(r, a, b): return r == O or cmp(r if r[0] == 'a' else V(r[1], r[2]), V(a, b)) == LT
def pn(x): return x == O or (E.nf(x[1]) if x[0] == 'a' else pn(x[1]) and pn(x[2]) and pn(x[4]) and hd(x[4], x[1], x[2]))
def kd0(x):                                      # 只看末项
    if x == O: return 0
    if x[0] == 'a': return 2
    _, a, b, n, r = x
    if r != O: return 2 if isa(r) else kd0(r)
    return 1 if a == O and (b == O or isa(b) and not WRONG) else 2
def pd(x):                                       # 末项 φ̄_0(0) 或 φ̄_0(a y) 的一份换成 0 或 a y
    if x == O or x[0] == 'a': return O
    _, a, b, n, r = x
    if r != O: return O if isa(r) else V(a, b, n, pd(r))
    return (b if n == 0 else V(O, b, n - 1, b)) if a == O and (b == O or isa(b)) else O
def kd(x): k = kd0(x); return k if k != 1 or pn(pd(x)) and cmp(pd(x), x) == LT else 3      # 正文的写法：检查不成立时取 3

# --- 通常的范式：非增的主项列表；主项是 ('G',x) 或 ('p',a,b)，表示 φ_a(b)，a、b 都小于它 ---
def pcmp(p, q):
    if p[0] == 'G' and q[0] == 'G': return E.cmp(p[1], q[1])
    if p[0] == 'G': return -pcmp(q, p)
    if q[0] == 'G': return LT if scmp(p[1], [q]) == LT and scmp(p[2], [q]) == LT else GT      # φ 对 Γ 封闭
    t = scmp(p[1], q[1])
    if t == EQ: return scmp(p[2], q[2])
    return scmp(p[2], [q]) if t == LT else scmp([p], q[2])
def scmp(s, t):
    for p, q in zip(s, t):
        c = pcmp(p, q)
        if c: return c
    return c3(len(s), len(t))
ONE = ('p', [], [])
def phibar(a, b):                                # 跳过不动点：b = b0 + n，φ_a(b0) 等于 b0 或 a 时取 φ_a(b+1)
    b0 = list(b)
    while b0 and b0[-1] == ONE: b0.pop()
    fix = len(b0) == 1 and (scmp(a, b0) == LT if b0[0][0] == 'G' else scmp(b0[0][1], a) == GT)
    return ('p', a, b + [ONE] if fix or (not b0 and len(a) == 1 and a[0][0] == 'G') else b)
def den(x): return [] if x == O else [('G', x[1])] if x[0] == 'a' else [phibar(den(x[1]), den(x[2]))] * (x[3] + 1) + den(x[4])
def std(x):                                      # x 本身就是通常的范式：b 不是 φ_a 的不动点；φ_Γ(0) = Γ 不单独出现，后面也不接同一个 Γ
    if x == O or x[0] == 'a': return True
    _, a, b, n, r = x
    fix = b != O and (cmp(a, b) == LT if b[0] == 'a' else b[3] == 0 and b[4] == O and cmp(b[1], a) == GT)
    return std(a) and std(b) and std(r) and not fix and not (isa(a) and b == O and (r == a or n == 0 and r == O))
def den0(x):                                     # 通常的读法；φ_Γ(0) = Γ
    if x == O: return []
    if x[0] == 'a': return [('G', x[1])]
    a, b = den0(x[1]), den0(x[2]); p = a[0] if isa(x[1]) and b == [] else ('p', a, b); return [p] * (x[3] + 1) + den0(x[4])

# --- 类别与次序相容 ---
def terms(x): return [] if x == O else [(x, 1)] if x[0] == 'a' else [(V(x[1], x[2]), x[3] + 1)] + terms(x[4])
def build(ts):                                   # 项表 ↦ 记号；a x 只能单独作末项
    if not ts: return O
    (p, n), rest = ts[0], ts[1:]; return p if p[0] == 'a' else V(p[1], p[2], n - 1, build(rest))
def between(q, p):                               # 类别 2 的 p 与 q ≺ p：照正文第 2.7 节的推导写出 q ≺ s ≺ p 的 s
    tp = terms(p); P, n = tp[-1]; pre = tp[:-1] + ([(P, n - 1)] if n > 1 else [])
    if cmp(q, build(pre)) != GT: return build(pre + [(V(O, O), 1)])                           # q ≼ p′：取 p′ + 1
    s0 = terms(q)[len(pre):]                                                                 # q = p′ + s0，0 ≺ s0 ≺ P
    if P[0] == 'a' or P[1] != O: return build(pre + [(V(O, build(s0)), 1)])                  # 取 p′ + φ̄_0(s0)
    l, m = s0[0]; return build(pre + [(V(O, l), 1) if l[0] == 'a' else (l, m + 1)])          # P = φ̄_0(b)
def compat(name, S):
    n1 = n2 = n3 = 0
    for x in S:
        k = kd(x); below = [y for y in S if cmp(y, x) == LT]; need((k == 0) == (x == O) and k in (0, 1, 2), name + '：类别 0，或内置的检查失败')
        if k == 1:
            p = pd(x); n1 += 1; n3 += p != O and den(x) != den(p) + [ONE]
            need(pn(p) and cmp(p, x) == LT and all(cmp(y, p) != GT for y in below), name + '：类别 1 的前驱不紧邻')
        if k == 2:
            for y in below: s = between(y, x); n2 += 1; need(pn(s) and cmp(y, s) == LT and cmp(s, x) == LT, name + '：类别 2 却有紧邻前元')
    print('  类别 1 的 %d 个，前驱合法且紧邻（其中 %d 个的末项是 φ̄_0(a x)）；类别 2 的记号与更小记号共 %d 对，都写出了夹在中间的合法记号' % (n1, n3, n2))

def gen(d, atoms):                               # 深度不超过 d 的合法记号的一个有限集
    if d == 0: return [O] + [A(x) for x in atoms]
    L = gen(d - 1, atoms); R = L if d == 1 else L[:14]
    return L + [x for a, b, r in itertools.product(L, L, R) for n in (0, 1) for x in [V(a, b, n, r)] if x not in L and pn(x)]
X = [None, E.ONE, (E.ONE, 0, None)]              # 0、1、ω 的 ε₀ 记号，即原子 Γ_0、Γ_1、Γ_ω
S1 = gen(3, ()); S1 = S1[:60] + S1[60::len(S1) // 340]; S2 = gen(1, X); S2 += [x for a, b in itertools.product(S2[::4], S2[::5]) for x in [V(a, b)] if x not in S2]
B = V(O, O); w = V(O, B); e0 = V(B, O); z0 = V(V(O, O, 1), O); G0, G1 = A(X[0]), A(X[1])      # 1, ω, ε_0, ζ_0, Γ_0, Γ_1
S3 = [O, B, w, e0, z0, V(O, e0), V(O, V(O, e0)), V(B, B), V(B, e0), V(w, O), V(e0, O), V(z0, O), V(z0, z0), G0, V(O, G0), V(O, G0, 0, G0), V(O, G0, 1), V(O, G0, 1, G0), V(O, V(O, G0)), V(G0, O), V(B, G0), V(G0, G0), V(G0, O, 0, B), V(G0, O, 0, V(O, G0)), G1, V(O, G1), V(G1, O), V(e0, O, 0, z0)]
S3 += [x for a in S3[:12] for b in S3[:12] for x in [V(a, b, 0, B)] if x not in S3 and pn(x)]
for name, S in (('无原子', S1), ('原子 Γ_0、Γ_1、Γ_ω', S2), ('混合', S3)):
    need(all(pn(x) for x in S), name + '：样本不合法'); D = [den(x) for x in S]
    for i, x in enumerate(S):
        for j, y in enumerate(S):
            c = cmp(x, y); need(c == scmp(D[i], D[j]) and (c == EQ) == (x == y), name + '：与通常范式的比较不同')
            if (i + j) % 7 == 0: need(cmpF(sz(x) + sz(y) + 5, x, y) == c, name + '：燃料')
    U = [x for x in S if std(x)]; DU = [den0(x) for x in U]; need(all(cmp(x, y) == scmp(DU[i], DU[j]) for i, x in enumerate(U) for j, y in enumerate(U)), name + '：与通常读法不同')
    print('%s：%d 个合法记号，%d 对比较与换算后的通常范式一致；其中 %d 个本身是通常的范式，%d 对比较与通常读法一致' % (name, len(S), len(S) ** 2, len(U), len(U) ** 2)); compat(name, S)
need([cmp(a, b) for a, b in ((V(O, e0), e0), (e0, w), (z0, V(B, z0)), (V(e0, O), G0), (G0, V(G0, O)), (z0, e0))] == [GT, GT, LT, LT, LT, GT], '六个熟悉的例子')
# --- 编码 ---
def cd(x): return 0 if x == O else 1 + E.cpair(1, E.cd(x[1])) if x[0] == 'a' else 1 + E.cpair(0, E.cpair(cd(x[1]), E.cpair(cd(x[2]), E.cpair(x[3], cd(x[4])))))
def dc(n):
    if n == 0: return O
    t, q = E.unp(n - 1)
    if t: return A(E.dc(q))
    a, q = E.unp(q); b, q = E.unp(q); m, r = E.unp(q); return V(dc(a), dc(b), m, dc(r))
need(all(dc(cd(x)) == x for x in S1 + S2 + S3), '编码往返')
M = 6000; T = [dc(n) for n in range(M)]; leg = [n for n, x in enumerate(T) if cd(x) == n and pn(x)]
need(all(pn(pd(T[n])) and cmp(pd(T[n]), T[n]) == LT for n in leg if kd0(T[n]) == 1) and all(kd(T[n]) != 3 for n in leg), '(N2)，或内置的检查失败')
need(T[0] == O and T[1] == B and kd(B) == 1 and pd(B) == O and T[2] == G0 and T[55] == V(O, G0) and pd(T[55]) == G0, '(N0)(N3)，与编码 2、55')
print('编码往返 %d 个记号；%d 以下的合法编码 %d 个，(N0)(N2)(N3) 成立' % (len(S1 + S2 + S3), M, len(leg)))
print('不符：', sorted(set(bad))[:5] if bad else '没有'); print('RESULT: FAILED' if bad else 'RESULT: as stated'); sys.exit(1 if bad else 0)
