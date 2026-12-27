"""核对 L0 闭项 ix、lt、kd、pd 的值是否就是所称的序数记号。次序与值的语义由另一位核对者另写：序数取加法主项的多重集，主项用通常的 Veblen 函数。
对每个自然数 n，这里自己解码、判断合法、求值，把预测写成 “lt m n = true” 一类的定理，证明一律是 Eq.refl，追加到 run.py 写出的导出文件之后，由 rc.rs 求值。
全部接受就是全部相符。用法：python3 values.py eps0|eps1|gam0 <导出文件> <输出文件> <单个数的上限> <成对的上限> <随机大对数> [wrong]。
参数 wrong 是对照：末项为 φ̄_0(a x) 的记号写成类别 2，rc.rs 必须拒绝。"""
import sys, random, functools
if len(sys.argv) not in (7, 8) or sys.argv[1] not in ('eps0', 'eps1', 'gam0'): print(__doc__); sys.exit(2)
sysn, src_, out_ = sys.argv[1:4]; N1, N2, NR = map(int, sys.argv[4:7]); WRONG = sys.argv[7:] == ['wrong']; rnd = random.Random(7)
# ---- 编码（照正文第 2.5–2.7 节的公式另写） ----
def tri(s): return s * (s + 1) // 2
def cpair(a, b): return tri(a + b) + b
def unpair(m):
    s = 0
    while tri(s + 1) <= m: s += 1
    b = m - tri(s); return s - b, b
def enc0(t): return 0 if t == 'o' else 1 + cpair(enc0(t[1]), cpair(t[2], enc0(t[3])))
def dec0(n):
    if n == 0: return 'o'
    e, y = unpair(n - 1); k, r = unpair(y); return ('w', dec0(e), k, dec0(r))
def enc1(t): return 0 if t == 'o' else 1 + (cpair(1, enc0(t[1])) if t[0] == 'a' else cpair(0, cpair(enc1(t[1]), cpair(t[2], enc1(t[3])))))
def dec1(n):
    if n == 0: return 'o'
    g, y = unpair(n - 1)
    if g == 1: return ('a', dec0(y))
    if g > 1: return None
    e, z = unpair(y); k, r = unpair(z); e, r = dec1(e), dec1(r); return None if e is None or r is None else ('w', e, k, r)
def encG(t): return 0 if t == 'o' else 1 + (cpair(1, enc0(t[1])) if t[0] == 'a' else cpair(0, cpair(encG(t[1]), cpair(encG(t[2]), cpair(t[3], encG(t[4]))))))
def decG(n):
    if n == 0: return 'o'
    g, y = unpair(n - 1)
    if g == 1: return ('a', dec0(y))
    if g > 1: return None
    a, z = unpair(y); b, u = unpair(z); k, r = unpair(u); a, b, r = decG(a), decG(b), decG(r); return None if None in (a, b, r) else ('v', a, b, k, r)
# ---- 语义：序数 = 主项的多重集（排好的元组，从大到小）；主项 ('G', x) 是 Γ_x（或 ε 系统里的 ε_x），('F', a, b) 是通常的 φ_a(b)，范式 ----
MODE = 'g' if sysn == 'gam0' else 'e'
@functools.lru_cache(None)
def lt(x, y):                                    # 多重集次序（Dershowitz–Manna）
    a, b = list(x), list(y)
    for p in x:
        if p in b: b.remove(p); a.remove(p)
    return bool(b) and all(any(plt(p, q) for q in b) for p in a)
@functools.lru_cache(None)
def plt(p, q):                                   # 主项的次序，通常的 Veblen 比较；p、q 是范式
    if p == q: return False
    if p[0] == 'G' and q[0] == 'G': return lt(p[1], q[1])
    if p[0] == 'G': return lt((p,), q[1]) or (p,) == q[1] or lt((p,), q[2]) or (p,) == q[2]
    if q[0] == 'G': return lt(p[1], (q,)) and lt(p[2], (q,))
    if p[1] == q[1]: return lt(p[2], q[2])
    if lt(p[1], q[1]): return lt(p[2], (q,))
    return lt((p,), q[2]) or (p,) == q[2]
O0, ONE = (), (('F', (), ()),)
def fixed(a, b):                                 # φ_a(b) = b ？
    if len(b) != 1: return False
    p = b[0]
    if p[0] == 'G': return MODE == 'e' or lt(a, b)
    return lt(a, p[1])
def phi(a, b):                                   # 通常的 φ_a(b) 的范式
    if fixed(a, b): return b
    if not b and len(a) == 1 and a[0][0] == 'G' and MODE == 'g': return a
    return (('F', a, b),)
def split(b):                                    # b = b0 + k
    k = sum(p == ONE[0] for p in b); return tuple(p for p in b if p != ONE[0]), k
def bar(a, b):                                   # 跳过不动点的 φ：值为 φ_a(c)、大于 a 与 c 的那些，按次序的第 b 个
    b0, k = split(b); v = phi(a, b0); ex = v == b0 or v == a; return phi(a, b0 + ONE[:1] * (k + ex))
def val0(t):
    if t == 'o': return O0
    e, r = val0(t[1]), val0(t[3]); return None if e is None or r is None else plus((('F', (), e),) * (t[2] + 1), r)
def plus(x, r): return x + r if not r or plt(r[0], x[-1]) else None                 # 只接受首项严格更小的余项
def val(t):
    """记号的值；不合法时为 None"""
    if t is None: return None
    if t == 'o': return O0
    if t[0] == 'a':
        x = val0(t[1]); return None if x is None else (('G', x),)
    if t[0] == 'w':
        e, r = val(t[1]), val(t[3])
        if e is None or r is None: return None
        if t[1] != 'o' and t[1][0] == 'a' and t[2] == 0 and t[3] == 'o': return None                                    # 与 ε_x 重复
        return plus(phi((), e) * (t[2] + 1), r)
    a, b, r = val(t[1]), val(t[2]), val(t[4])
    return None if a is None or b is None or r is None else plus(bar(a, b) * (t[3] + 1), r)
def tonot0(v):
    if not v: return 'o'
    n = sum(p == v[0] for p in v); return ('w', tonot0(v[0][2]), n - 1, tonot0(v[n:]))
def tonot(v):                                    # 值 ↦ 唯一的合法记号
    if not v: return 'o'
    p = v[0]; n = sum(q == p for q in v); r = v[n:]
    if MODE == 'e':
        if p[0] == 'G': return ('a', tonot0(p[1])) if n == 1 and not r else ('w', ('a', tonot0(p[1])), n - 1, tonot(r))
        return ('w', tonot(p[2]), n - 1, tonot(r))
    a, c = p[1], p[2]; c0, k = split(c); w = phi(a, c0); ex = w == c0 or w == a; b = c0 + ONE * (k - ex)
    return ('v', tonotG(a), tonotG(b), n - 1, tonotG(r))
def tonotG(v):                                   # Γ_x 只能单独出现，写成 a x
    if len(v) == 1 and v[0][0] == 'G': return ('a', tonot0(v[0][1]))
    return tonot(v)
dec, enc = {'eps0': (dec0, enc0), 'eps1': (dec1, enc1), 'gam0': (decG, encG)}[sysn]
valn = (lambda n: val0(dec0(n))) if sysn == 'eps0' else (lambda n: val(dec(n)))
V = {n: valn(n) for n in range(N1)}; legal = [n for n in V if V[n] is not None]
def kind(v): return 0 if not v else (1 if v[-1] == ONE[0] else 2)
def last(t): return t if t == 'o' or t[0] == 'a' or t[4] == 'o' else last(t[4])
def setlast(t, f): return f(t) if t == 'o' or t[0] == 'a' or t[4] == 'o' else ('v', t[1], t[2], t[3], setlast(t[4], f))
def special(n):                                  # 末项是 φ̄_0(a x)
    if MODE != 'g' or n == 0: return False
    z = last(dec(n)); return z[0] == 'v' and z[1] == 'o' and z[2] != 'o' and z[2][0] == 'a'
if MODE == 'g':                                  # 另取几个编码较大的这类记号，和一个 φ̄_1(0)
    v = lambda a, b, n=0, r='o': ('v', a, b, n, r); at = lambda x: ('a', x)
    for n in map(encG, [v('o', at('o')), v('o', at('o'), 1), v('o', at(('w', 'o', 0, 'o'))), v(v('o', 'o'), 'o')]):
        if n < 20000 and n not in V: V[n] = valn(n); legal.append(n)
if len({V[n] for n in legal}) != len(legal): raise SystemExit('两个合法编码的值相同')
# ---- 追加到导出文件 ----
src = open(src_, encoding='utf-8').read().splitlines(); names, nt = {}, 0
for l in src:
    if l.startswith('n '): _, i, nm = l.split(' '); names[nm] = int(i)
    elif l[:2] in ('v ', 's ', 'c ', 'a ', 'l ', 'p '): nt += 1
out = []; mk = {}
def T(l):
    global nt
    if l not in mk: out.append(l); mk[l] = nt; nt += 1
    return mk[l]
def nm(s):
    if s not in names: names[s] = len(names); out.append('n %d %s' % (names[s], s))
    return names[s]
def c(s): return T('c %d' % names[s])
def ap(f, *xs):
    for x in xs: f = T('a %d %d' % (f, x))
    return f
num = [c('zero')]
def nu(n):
    while len(num) <= n: num.append(ap(c('succ'), num[-1]))
    return num[n]
cnt = {'ix': 0, 'lt': 0, 'kd': 0, 'pd': 0}; true_ = [0, 0]
def thm(k, ty, lhs, rhs):
    cnt[k] += 1; out.append('T %d %d %d' % (nm('chk%d' % sum(cnt.values())), ap(c('Eq.{1}'), ty, lhs, rhs), ap(c('Eq.refl.{1}'), ty, rhs)))
B = lambda b: c('true' if b else 'false')
for n in range(N1): thm('ix', c('Bool'), ap(c('ix'), nu(n)), B(V[n] is not None))
for n in legal:
    if special(n):                               # 紧邻后继：前驱把末项的一份换成 a x
        q = encG(setlast(dec(n), lambda z: z[2] if z[3] == 0 else ('v', z[1], z[2], z[3] - 1, z[2]))); true_[1] += 1
        thm('kd', c('Nat'), ap(c('kd'), nu(n)), nu(2 if WRONG else 1))
        if q < 20000: thm('pd', c('Nat'), ap(c('pd'), nu(n)), nu(q)); thm('lt', c('Bool'), ap(c('lt'), nu(q), nu(n)), B(True))
        continue
    k = kind(V[n]); thm('kd', c('Nat'), ap(c('kd'), nu(n)), nu(k))
    if k == 1:
        w = V[n][:-1]; m = enc0(tonot0(w)) if sysn == 'eps0' else (enc(tonotG(w)) if MODE == 'g' else enc(tonot(w)))
        if m < 20000: thm('pd', c('Nat'), ap(c('pd'), nu(n)), nu(m))
def pair(m, n):
    b = V[m] is not None and V[n] is not None and lt(V[m], V[n]); true_[0] += b; thm('lt', c('Bool'), ap(c('lt'), nu(m), nu(n)), B(b))
for m in range(N2):
    for n in range(N2): pair(m, n)
for _ in range(NR): pair(rnd.choice(legal), rnd.choice(legal))
open(out_, 'w', encoding='utf-8').write('\n'.join(src + out) + '\n')
print('%s：%d 以下的合法编码 %d 个（另取的计入），其中末项为 φ̄_0(a x) 的 %d 个；写出的等式 %s，其中 lt 为 true 的 %d 条' % (sysn, N1, len(legal), true_[1], cnt, true_[0]))
print('RESULT: as stated')
