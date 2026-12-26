"""陈述核对：公理的正文写法与代码逐条相同。照正文第 1.2、1.3、9.2 节和 Φ 的定义（同目录上一级 rh-sentence-zero-axiom-interpretation.md 第 9.1 节），
用带名字的写法重写每条公理与 Φ、Φ^set，用自己的 de Bruijn 编码器转换，与检查器里实际代码（构造子类型）的正规形逐个比较；
带代入的模式和规则在随机公式上比较。带名字的一侧是另一位核对者写的，不用代码里的 fsb、ren、sub；代码一侧用检查器的归约算出它们的值。
正文的 1 是 S0，2 是 SS0。若代码在这两处改用独立的数字常元，理论会变弱，引理 5.3 不再成立；本程序能发现这类差别（见负对照）。"""
import os, sys, random
os.environ['NOTATION'] = 'eps0'
import zmain as Zm, phi2 as TW, zax as ZA, kernel as K
from lib import C, su, Z
rnd = random.Random(2027)
def num(t):
    n = 0
    while True:
        h, xs = K.spine(K.whnf(t))
        if h.a == 'zero': return n
        assert h.a == 'succ'; n += 1; t = xs[0]
def fname(f): return f.a if f.t == 'c' else 'fn%d' % f.i
# ---- 塔的语言：代码 → 元组 ----
T1 = {'tv': 'var', 'tc': 'cn', 't1': 'f1', 't2': 'f2', 'ti': 'io', 'Fbot': 'bot', 'Feq': 'eq', 'Fin': 'mem', 'Flv': 'lv', 'Fand': 'and', 'For': 'or', 'Fimp': 'imp', 'Fall': 'all', 'Fex': 'ex'}
def dec1(t):
    h, xs = K.spine(K.whnf(t)); k = T1[h.a]
    if k in ('var', 'cn'): return (k, num(xs[0]))
    if k in ('f1', 'f2'): return (k, fname(xs[0])) + tuple(dec1(x) for x in xs[1:])
    return (k,) + tuple(dec1(x) for x in xs)
def knum(n): return Z if n == 0 else su(knum(n - 1))
R1 = {v: k for k, v in T1.items()}
def enc1(a):                                     # 元组 → 代码（用来造随机实例）
    k = a[0]
    if k in ('var', 'cn'): return C(R1[k])(knum(a[1]))
    if k in ('f1', 'f2'): return C(R1[k])(C(a[1]), *[enc1(x) for x in a[2:]])
    return C(R1[k])(*[enc1(x) for x in a[1:]])
# 带名字的语法：变元是字符串；其余是元组。绑定：('all', x, A)、('ex', x, A)
def shift(t, c=0, by=1):                         # 塔的项里没有绑定；集合论的项有
    return mapv(t, lambda i, d: ('var', i + by) if i >= c + d else ('var', i))
BIND = {'all': (1,), 'ex': (1,), 'sep': (0, 1), 'im': (0, 1), 'rec': (2, 0), 'recN': (2, 0)}
def mapv(t, f, d=0):
    if t[0] == 'var': return f(t[1], d)
    if t[0] == 'cn': return t
    if t[0] in ('f1', 'f2'): return t[:2] + tuple(mapv(x, f, d) for x in t[2:])
    bs = BIND.get(t[0], (0,) * (len(t) - 1)); return (t[0],) + tuple(mapv(x, f, d + b) for x, b in zip(t[1:], bs))
def up1(sg, x): return lambda y: ('var', 0) if y == x else shift(sg(y))
def db(a, sg):                                   # 带名字 → 元组代码；sg：名字 → 元组项
    if isinstance(a, str): return sg(a)
    k = a[0]
    if k == '0': return ('cn', 0)
    if k == 'n': return ('cn', a[1])
    if k == 'S': return ('f1', 'succ', db(a[1], sg))
    if k == '+': return ('f2', TW.addN.a, db(a[1], sg), db(a[2], sg))
    if k == '*': return ('f2', TW.mulN.a, db(a[1], sg), db(a[2], sg))
    if k in ('f1', 'f2'): return a[:2] + tuple(db(x, sg) for x in a[2:])
    if k in ('all', 'ex'): return (k, db(a[2], up1(sg, a[1])))
    if k in ('sep', 'im'): return (k, db(a[2], sg), db(a[3], up1(sg, a[1])))
    if k in ('rec', 'recN'): return (k, db(a[3], up1(up1(sg, a[2]), a[1])), db(a[4], sg))      # (rec, y, x, t, s)：y 是 0 号，x 是 1 号
    return (k,) + tuple(db(x, sg) for x in a[1:])
_n = [0]
def newname(): _n[0] += 1; return '_%d' % _n[0]
def subst(a, s):                                 # 同时代入；约束变元一律换成全新的名字，所以不会捕获
    if isinstance(a, str): return s.get(a, a)
    k = a[0]
    if k in ('0', 'n', 'om', 'bot'): return a
    if k in ('f1', 'f2'): return a[:2] + tuple(subst(x, s) for x in a[2:])
    if k in ('all', 'ex'): z = newname(); return (k, z, subst(a[2], {**s, a[1]: z}))
    if k in ('sep', 'im'): z = newname(); return (k, z, subst(a[2], s), subst(a[3], {**s, a[1]: z}))
    if k in ('rec', 'recN'): y, x = newname(), newname(); return (k, y, x, subst(a[3], {**s, a[2]: x, a[1]: y}), subst(a[4], s))
    return (k,) + tuple(subst(x, s) for x in a[1:])
def fv(a):
    if isinstance(a, str): return {a}
    k = a[0]
    if k in ('0', 'n', 'om', 'bot'): return set()
    if k in ('f1', 'f2'): return set().union(*[fv(x) for x in a[2:]])
    if k in ('all', 'ex'): return fv(a[2]) - {a[1]}
    if k in ('sep', 'im'): return fv(a[2]) | (fv(a[3]) - {a[1]})
    if k in ('rec', 'recN'): return (fv(a[3]) - {a[1], a[2]}) | fv(a[4])
    return set().union(set(), *[fv(x) for x in a[1:]])
def Im(*a):
    r = a[-1]
    for x in reversed(a[:-1]): r = ('imp', x, r)
    return r
def Cj(*a):
    r = a[-1]
    for x in reversed(a[:-1]): r = ('and', x, r)
    return r
def Ng(a): return Im(a, ('bot',))
def Iff_(a, b): return ('and', Im(a, b), Im(b, a))
def Al(xs, a):
    for x in reversed(xs.split()): a = ('all', x, a)
    return a
def order(*xs): return lambda y: ('var', xs.index(y)) if y in xs else ('var', len(xs) + PAR.index(y))
PAR = ['a1', 'a2', 'a3', 'a4']
class Tower:                                     # 正文第 1.2、1.3 节
    def __init__(s, one, two): s.one, s.two = one, two
    def Nat(s, x): return ('lv', x, ('0',))
    def An(s, x, a): return ('all', x, Im(s.Nat(x), a))
    def En(s, x, a): return ('ex', x, ('and', s.Nat(x), a))
    def Ix(s, k): return ('eq', ('f1', TW.ixN.a, k), s.one)
    def prec(s, q, p): return ('eq', ('f2', TW.ltN.a, q, p), s.one)
    def Suc(s, k): return ('and', s.Ix(k), ('eq', ('f1', 'kd', k), s.one))
    def Lim(s, k): return ('and', s.Ix(k), ('eq', ('f1', 'kd', k), s.two))
    def pm(s, k): return ('f1', 'pd', k)
    def closed(s):
        N, An, En = s.Nat, s.An, s.En; S = lambda t: ('S', t); o = ('0',); pl = lambda a, b: ('+', a, b); ml = lambda a, b: ('*', a, b); eq = lambda a, b: ('eq', a, b); lv = lambda a, b: ('lv', a, b)
        return {'T0': Al('x k', Im(lv('x', 'k'), ('and', N('k'), s.Ix('k')))), 'T1a': Al('x', En('k', lv('x', 'k'))), 'T1b': Al('x k l', Im(('and', lv('x', 'k'), lv('x', 'l')), eq('k', 'l'))),
          'T2a': Cj(N(o), An('n', N(S('n'))), An('n', An('m', ('and', N(pl('n', 'm')), N(ml('n', 'm')))))),
          'T2b': Cj(An('n', Ng(eq(o, S('n')))), An('n', An('m', Im(eq(S('n'), S('m')), eq('n', 'm'))))),
          'T2c': An('n', Cj(eq(pl('n', o), 'n'), eq(ml('n', o), o), An('m', Cj(eq(pl('n', S('m')), S(pl('n', 'm'))), eq(ml('n', S('m')), pl(ml('n', 'm'), 'n')))))),
          'T3': Al('x X', Im(('mem', 'x', 'X'), En('k', Cj(s.Suc('k'), lv('X', 'k'), lv('x', s.pm('k')))))),
          'T4a': Al('l x k', Im(Cj(s.Lim('l'), N('l'), lv('x', 'k'), s.prec('k', 'l')), lv(('io', 'l', 'x'), 'l'))),
          'T4b': Al('l y', Im(('and', s.Lim('l'), lv('y', 'l')), En('k', ('ex', 'x', Cj(s.prec('k', 'l'), lv('x', 'k'), eq('y', ('io', 'l', 'x'))))))),
          'T4c': Al('l x k y m', Im(Cj(s.Lim('l'), N('l'), lv('x', 'k'), s.prec('k', 'l'), lv('y', 'm'), s.prec('m', 'l'), eq(('io', 'l', 'x'), ('io', 'l', 'y'))), eq('x', 'y'))),
          'T6': Al('l X Y', Im(Cj(s.Suc('l'), lv('X', 'l'), lv('Y', 'l'), ('all', 'x', Iff_(('mem', 'x', 'X'), ('mem', 'x', 'Y')))), eq('X', 'Y')))}
    def T5(s, f): return s.An('l', Im(s.Suc('l'), ('ex', 'X', ('and', ('lv', 'X', 'l'), ('all', 'x', Iff_(('mem', 'x', 'X'), ('and', ('lv', 'x', s.pm('l')), f)))))))       # f 的自由变元 x、l、参数
    def T7(s, f): return Im(('and', subst(f, {'n': ('0',)}), s.An('n', Im(f, subst(f, {'n': ('S', 'n')})))), s.An('n', f))
    def T8(s, f): return Im(s.An('p', Im(s.An('q', Im(s.prec('q', 'p'), subst(f, {'p': 'q'}))), f)), s.An('p', f))
def PhiText(NatP, Set1, zero, S, plus, times):   # Φ 的定义，上述文件第 9.1 节
    An = lambda x, a: ('all', x, Im(NatP(x), a)); En = lambda x, a: ('ex', x, ('and', NatP(x), a)); one = S(zero); two = S(S(zero)); c = [0]
    def nw(b): c[0] += 1; return '%s%d' % (b, c[0])
    le = lambda x, y: (lambda d: En(d, ('eq', plus(x, d), y)))(nw('d'))
    pi_ = lambda x, y: plus(times(plus(x, y), plus(x, y)), x); inn = lambda t, X: ('mem', t, X)
    def Gr(g0, step, k, y): X = nw('X'); return ('all', X, Im(Set1(X), inn(pi_(zero, g0), X), step(X), inn(pi_(k, y), X)))
    def pw(a, k, y):
        def st(X): u, v = nw('u'), nw('v'); return An(u, An(v, Im(inn(pi_(u, v), X), inn(pi_(S(u), times(v, a)), X))))
        return Gr(one, st, k, y)
    def fact(k, y):
        def st(X): u, v = nw('u'), nw('v'); return An(u, An(v, Im(inn(pi_(u, v), X), inn(pi_(S(u), times(v, S(u))), X))))
        return Gr(one, st, k, y)
    def GA(e, k, y):
        def st(X): u, v, z = nw('u'), nw('v'), nw('z'); return An(u, An(v, An(z, Im(inn(pi_(u, v), X), pw(e, S(u), z), inn(pi_(S(u), plus(times(S(u), v), z)), X)))))
        return Gr(one, st, k, y)
    def isq(k, y):
        def st(X): u, v = nw('u'), nw('v'); return An(u, An(v, Im(inn(pi_(u, v), X), ('and', Im(le(times(S(v), S(v)), S(u)), inn(pi_(S(u), S(v)), X)), Im(Ng(le(times(S(v), S(v)), S(u))), inn(pi_(S(u), v), X))))))
        return Gr(zero, st, k, y)
    def bl(k, y):
        def st(X): u, v, z = nw('u'), nw('v'), nw('z'); return An(u, An(v, An(z, Im(inn(pi_(u, v), X), pw(two, v, z), ('and', Im(le(z, S(u)), inn(pi_(S(u), S(v)), X)), Im(Ng(le(z, S(u))), inn(pi_(S(u), v), X)))))))
        return Gr(zero, st, k, y)
    def CM(m, l): j, q = nw('j'), nw('q'); return An(j, Im(le(one, j), le(j, m), En(q, ('eq', times(q, j), l))))
    e = plus('m', times('i', times('b', 'b'))); ee = plus(e, e)
    body = Cj(isq('m', 'i'), bl('m', 'b'), fact(ee, 'f'), GA(e, ee, 'r'), le(one, 'l'), CM('m', 'l'), le(times('f', 'l'), 'r'))
    return An('m', Im(le(one, 'm'), En('i', En('b', En('f', En('r', En('l', body)))))))
fails = []
def cmpr(what, code, named, sg=None):
    ok = code == db(named, sg or order()); print('%s %s' % ('相同' if ok else '不同', what))
    if not ok: fails.append(what)
    return ok
S0 = ('S', ('0',)); SS0 = ('S', S0)
coded, const = Tower(S0, SS0), Tower(('n', 1), ('n', 2))      # 后者用独立的数字常元，只作负对照
def cformula(n):                                 # 构造子 x_n 的类型 ∀ ar, AxT ar φ 里的 φ
    t = K.whnf(K.ENV['x_' + n]['ty']()); return K.spine(K.whnf(K.inst(t.b, K.fresh(t.a))))[1][-1]
cd = coded.closed()
print('== 塔：闭公理 ==')
for n in cd: cmpr(n, dec1(cformula(n)), cd[n])
Nt = lambda x: ('lv', x, ('0',))
cmpr('Φ', dec1(TW.PHI), PhiText(Nt, lambda X: ('lv', X, S0), ('0',), lambda t: ('S', t), lambda a, b: ('+', a, b), lambda a, b: ('*', a, b)))
# ---- 随机公式与模式 ----
def rt(names, d):
    r = rnd.random()
    if d == 0 or r < .45: return rnd.choice(names) if rnd.random() < .8 else ('0',)
    k = rnd.choice(['S', '+', '*', 'io', 'f1', 'f2'])
    if k == 'S': return ('S', rt(names, d - 1))
    if k == 'f1': return ('f1', rnd.choice(['kd', 'pd']), rt(names, d - 1))
    if k == 'f2': return ('f2', TW.ltN.a, rt(names, d - 1), rt(names, d - 1))
    return (k, rt(names, d - 1), rt(names, d - 1))
def rf(names, d, bnd):
    if d == 0 or rnd.random() < .2: return (rnd.choice(['eq', 'mem', 'lv']), rt(names, 2), rt(names, 2)) if rnd.random() < .93 else ('bot',)
    k = rnd.choice(['and', 'or', 'imp', 'all', 'ex', 'all', 'ex'])
    if k in ('all', 'ex'): x = rnd.choice(bnd); return (k, x, rf(names + [x], d - 1, bnd))
    return (k, rf(names, d - 1, bnd), rf(names, d - 1, bnd))
def inst_c(cn, a): t = K.whnf(K.inst(K.whnf(K.ENV[cn]['ty']()).b, K.fresh(K.whnf(K.ENV[cn]['ty']()).a))); return dec1(K.spine(K.whnf(K.inst(t.b, a)))[1][-1])
cnt = {}
def tally(k, ok): a = cnt.setdefault(k, [0, 0]); a[0] += 1; a[1] += not ok
for _ in range(400):
    f = rf(['x', 'l', 'a1', 'a2', 'a3'], 3, ['x', 'l', 'a1', 'z', 'X']); tally('T5', inst_c('x_T5', enc1(db(f, order('x', 'l')))) == db(coded.T5(subst(f, {'X': 'a4'})), order()))
    f = rf(['n', 'a1', 'a2', 'a3'], 3, ['n', 'a1', 'z', 'q']); tally('T7', inst_c('x_T7', enc1(db(f, order('n')))) == db(coded.T7(f), order()))
    f = rf(['p', 'a1', 'a2', 'a3'], 3, ['p', 'a1', 'z', 'q']); tally('T8', inst_c('x_T8', enc1(db(f, order('p')))) == db(coded.T8(f), order()))
# ---- 规则：对一般的 σ（名字 ↦ 任意项的代码） ----
def rule1(cn, args, k_prem=False):               # 取构造子在给定参数处的类型，返回（前提公式们，结论公式）
    t = K.whnf(K.ENV[cn]['ty']()); t = K.whnf(K.inst(t.b, K.fresh(t.a)))
    for a in args: t = K.whnf(K.inst(t.b, a))
    prem = []
    while t.t == 'p': prem.append(K.spine(K.whnf(t.a))[1][-1]); t = K.whnf(t.b)
    return prem, K.spine(t)[1][-1]
def rtu(d): return db(rt(PAR[:3], d), order())
for _ in range(500):
    names = ['x', 'y', 'z', 'a1']; vals = {n: rtu(2) for n in names}; sg = lambda y: vals.get(y) or ('var', 9)
    A, B = rf(names, 3, ['x', 'y', 'z']), rf(['y', 'z', 'a1'], 3, ['x', 'y', 'z']); t, u = rt(names, 2), rt(names, 2); sx = up1(sg, 'x')
    ax, bs, ts, us = enc1(db(A, sx)), enc1(db(B, sg)), enc1(db(t, sg)), enc1(db(u, sg)); At, Au = subst(A, {'x': t}), subst(A, {'x': u})
    tally('Q1', dec1(rule1('p_q1', [ax, ts])[1]) == db(Im(('all', 'x', A), At), sg)); tally('Q2', dec1(rule1('p_q2', [ax, ts])[1]) == db(Im(At, ('ex', 'x', A)), sg))
    tally('E2', dec1(rule1('p_e2', [ax, ts, us])[1]) == db(Im(('eq', t, u), At, Au), sg))
    p, c = rule1('p_ga', [ax, bs]); tally('G∀', len(p) == 1 and dec1(p[0]) == db(Im(B, A), sx) and dec1(c) == db(Im(B, ('all', 'x', A)), sg))
    p, c = rule1('p_ge', [ax, bs]); tally('G∃', len(p) == 1 and dec1(p[0]) == db(Im(A, B), sx) and dec1(c) == db(Im(('ex', 'x', A), B), sg))
print('== 塔：随机实例（总数，不符） =='); print(cnt)

# ---- 集合论一侧 ----
T2 = dict(yv='var', yo='om', yp='pair', yu='un', yw='pow', ys='sep', yi='im', yr='rec', y1='f1', y2='f2', yn='recN', zb='bot', ze='eq', zm='mem', za='and', zo='or', zi='imp', zq='all', zx='ex')
R2 = {v: k for k, v in T2.items()}
def dec2(t):
    h, xs = K.spine(K.whnf(t)); k = T2[h.a]
    if k == 'var': return (k, num(xs[0]))
    if k in ('f1', 'f2'): return (k, fname(xs[0])) + tuple(dec2(x) for x in xs[1:])
    return (k,) + tuple(dec2(x) for x in xs)
def enc2(a):
    k = a[0]
    if k == 'var': return C(R2[k])(knum(a[1]))
    if k in ('f1', 'f2'): return C(R2[k])(C(a[1]), *[enc2(x) for x in a[2:]])
    return C(R2[k])(*[enc2(x) for x in a[1:]])
om = ('om',); z_ = ('sep', 'w', om, ('bot',)); pr_ = lambda s, t: ('pair', s, t); Sz = lambda t: ('un', pr_(t, pr_(t, t))); one_ = Sz(z_); opz = lambda a, b: pr_(pr_(a, a), pr_(a, b)); mem = lambda a, b: ('mem', a, b)
Bi = Iff_
zc = {'Z1': Al('x y', Im(('all', 'z', Bi(mem('z', 'x'), mem('z', 'y'))), ('eq', 'x', 'y'))), 'Z2p': Al('z s t', Bi(mem('z', pr_('s', 't')), ('or', ('eq', 'z', 's'), ('eq', 'z', 't')))),
      'Z2u': Al('z s', Bi(mem('z', ('un', 's')), ('ex', 'y', ('and', mem('y', 's'), mem('z', 'y'))))), 'Z2w': Al('z s', Bi(mem('z', ('pow', 's')), ('all', 'w', Im(mem('w', 'z'), mem('w', 's'))))),
      'Z3a': mem(z_, om), 'Z3b': Al('x', Im(mem('x', om), mem(Sz('x'), om))), 'Z3c': Al('x', Im(mem('x', om), ('or', ('eq', 'x', z_), ('ex', 'y', ('and', mem('y', om), ('eq', 'x', Sz('y')))))))}
def zform(n): t = K.whnf(K.ENV['a_' + n]['ty']()); return K.spine(K.whnf(K.inst(t.b, K.fresh(t.a))))[1][-1]
print('== 集合论：闭公理 ==')
for n in zc: cmpr(n, dec2(zform(n)), zc[n])
cmpr('Φ^set', dec2(Zm.PHIz), PhiText(lambda x: mem(x, om), lambda X: mem(X, ('pow', om)), z_, Sz, lambda a, b: ('f2', TW.addN.a, a, b), lambda a, b: ('f2', TW.mulN.a, a, b)))
def zt_(names, d, bnd):
    if d == 0 or rnd.random() < .3: return rnd.choice(names) if rnd.random() < .85 else om
    k = rnd.choice(['pair', 'un', 'pow', 'sep', 'im', 'rec', 'recN', 'f1', 'f2', 'sep', 'im', 'rec', 'recN'])
    if k == 'pair': return (k, zt_(names, d - 1, bnd), zt_(names, d - 1, bnd))
    if k in ('un', 'pow'): return (k, zt_(names, d - 1, bnd))
    if k == 'f1': return (k, 'kd', zt_(names, d - 1, bnd))
    if k == 'f2': return (k, TW.ltN.a, zt_(names, d - 1, bnd), zt_(names, d - 1, bnd))
    x = rnd.choice(bnd)
    if k == 'sep': return (k, x, zt_(names, d - 1, bnd), zf_(names + [x], d - 1, bnd))
    if k == 'im': return (k, x, zt_(names, d - 1, bnd), zt_(names + [x], d - 1, bnd))
    y = rnd.choice([b for b in bnd if b != x]); return (k, y, x, zt_(names + [x, y], d - 1, bnd), zt_(names, d - 1, bnd))
def zf_(names, d, bnd):
    if d == 0 or rnd.random() < .15: return (rnd.choice(['eq', 'mem']), zt_(names, max(d, 1), bnd), zt_(names, max(d, 1), bnd)) if rnd.random() < .95 else ('bot',)
    k = rnd.choice(['and', 'or', 'imp', 'all', 'ex', 'all', 'ex'])
    if k in ('all', 'ex'): x = rnd.choice(bnd); return (k, x, zf_(names + [x], d - 1, bnd))
    return (k, zf_(names, d - 1, bnd), zf_(names, d - 1, bnd))
def inst_z(cn, a): t = K.whnf(K.ENV[cn]['ty']()); t = K.whnf(K.inst(t.b, K.fresh(t.a))); return dec2(K.spine(K.whnf(K.inst(t.b, a)))[1][-1])
cnt2 = {}
def tl2(k, ok): a = cnt2.setdefault(k, [0, 0]); a[0] += 1; a[1] += not ok
B1 = ['x', 'y', 'a1', 'w']
for _ in range(250):
    f = zf_(['x', 'a1', 'a2', 'a3'], 3, B1); sg = order('x')
    tl2('Z2s 分离', inst_z('a_Z2s', enc2(db(f, sg))) == db(Al('z s', Bi(mem('z', ('sep', 'x', 's', f)), ('and', mem('z', 's'), subst(f, {'x': 'z'})))), order()))
    tl2('Z4 ∈-归纳', inst_z('a_Z4', enc2(db(f, sg))) == db(Im(('all', 'x', Im(('all', '_y', Im(mem('_y', 'x'), subst(f, {'x': '_y'}))), f)), ('all', 'x', f)), order()))
    t = zt_(['x', 'a1', 'a2', 'a3'], 3, B1); tl2('Z2i 像', inst_z('a_Z2i', enc2(db(t, sg))) == db(Al('z s', Bi(mem('z', ('im', 'x', 's', t)), ('ex', '_x', ('and', mem('_x', 's'), ('eq', 'z', subst(t, {'x': '_x'})))))), order()))
    t = zt_(['y', 'x', 'a1', 'a2', 'a3'], 3, B1); sg = order('y', 'x'); rc = lambda k, s: (k, 'y', 'x', t, s)
    tl2('Z5', inst_z('a_Z5', enc2(db(t, sg))) == db(('all', '_s', ('eq', rc('rec', '_s'), subst(t, {'y': ('im', '_u', '_s', rc('rec', '_u')), 'x': '_s'}))), order()))
    dom = ('sep', '_q', om, ('eq', ('f2', TW.ltN.a, '_q', '_p'), one_))
    tl2('Z7', inst_z('a_Z7', enc2(db(t, sg))) == db(('all', '_p', Im(mem('_p', om), ('eq', rc('recN', '_p'), subst(t, {'y': ('im', '_q', dom, opz('_q', rc('recN', '_q'))), 'x': '_p'})))), order()))
def rule2(cn, args):
    t = K.whnf(K.ENV[cn]['ty']()); t = K.whnf(K.inst(t.b, K.fresh(t.a)))
    for a in args: t = K.whnf(K.inst(t.b, a))
    prem, side = [], 0
    while t.t == 'p':
        h, xs = K.spine(K.whnf(t.a))
        if h.a == 'Eq': side += 1
        else: prem.append(xs[-1])
        t = K.whnf(t.b)
    return prem, K.spine(t)[1][-1], side
for _ in range(300):
    names = ['x', 'y', 'z', 'a1']; vals = {n: db(zt_(PAR[:3], 2, B1), order()) for n in names}; sg = lambda y: vals.get(y) or ('var', 9); bd = ['x', 'y', 'z']
    A, B = zf_(names, 3, bd), zf_(['y', 'z', 'a1'], 3, bd); t, u = zt_(names, 2, bd), zt_(names, 2, bd); sx = up1(sg, 'x')
    ax, bs, ts, us = enc2(db(A, sx)), enc2(db(B, sg)), enc2(db(t, sg)), enc2(db(u, sg)); At, Au = subst(A, {'x': t}), subst(A, {'x': u})
    p, c, s = rule2('q_q1', [ax, ts]); tl2('Q1', s == 1 and dec2(c) == db(Im(('all', 'x', A), At), sg)); p, c, s = rule2('q_q2', [ax, ts]); tl2('Q2', s == 1 and dec2(c) == db(Im(At, ('ex', 'x', A)), sg))
    p, c, s = rule2('q_e2', [ax, ts, us]); tl2('E2', s == 2 and dec2(c) == db(Im(('eq', t, u), At, Au), sg))
    p, c, s = rule2('q_ga', [ax, bs]); tl2('G∀', dec2(p[0]) == db(Im(B, A), sx) and dec2(c) == db(Im(B, ('all', 'x', A)), sg)); p, c, s = rule2('q_ge', [ax, bs]); tl2('G∃', dec2(p[0]) == db(Im(A, B), sx) and dec2(c) == db(Im(('ex', 'x', A), B), sg))
print('== 集合论：随机实例（总数，不符） =='); print(cnt2)
# ---- 负对照：故意写错的正文公式应当被发现 ----
neg = {}
def tn(k, ok): a = neg.setdefault(k, [0, 0]); a[0] += 1; a[1] += not ok
for _ in range(200):
    f = rf(['x', 'l', 'a1', 'a2', 'a3'], 3, ['x', 'l', 'a1', 'z']); c = inst_c('x_T5', enc1(db(f, order('x', 'l'))))
    tn('T5 中 x 与 l 对调', c == db(coded.T5(subst(f, {'x': 'l', 'l': 'x'})), order())); tn('T5 用数字常元 1', c == db(const.T5(f), order()))
    f = rf(['p', 'a1', 'a2', 'a3'], 3, ['p', 'a1', 'z']); c = inst_c('x_T8', enc1(db(f, order('p')))); tn('T8 前提少代入', c == db(Im(coded.An('p', Im(coded.An('q', Im(coded.prec('q', 'p'), f)), f)), coded.An('p', f)), order()))
    f = zf_(['x', 'a1', 'a2', 'a3'], 3, B1); c = inst_z('a_Z4', enc2(db(f, order('x')))); tn('Z4 漏掉内层代入', c == db(Im(('all', 'x', Im(('all', '_y', Im(mem('_y', 'x'), f)), f)), ('all', 'x', f)), order()))
print('== 负对照（总数，发现不同） =='); print(neg)
# ---- “f̂ 把自然数送到自然数”两条，两侧 ----
def instf(cn, f, dec): t = K.whnf(K.ENV[cn]['ty']()); t = K.whnf(K.inst(t.b, K.fresh(t.a))); return dec(K.spine(K.whnf(K.inst(t.b, f)))[1][-1])
g1, g2 = C('kd'), TW.ltN
r1 = {'塔 F1': instf('x_F1', g1, dec1) == db(coded.An('n', coded.Nat(('f1', 'kd', 'n'))), order()), '塔 F2': instf('x_F2', g2, dec1) == db(coded.An('n', coded.An('m', coded.Nat(('f2', g2.a, 'n', 'm')))), order()),
      '集 F1': instf('a_F1', g1, dec2) == db(('all', 'n', Im(mem('n', om), mem(('f1', 'kd', 'n'), om))), order()), '集 F2': instf('a_F2', g2, dec2) == db(Al('n m', Im(mem('n', om), mem('m', om), mem(('f2', g2.a, 'n', 'm'), om))), order())}
print('== f̂ 的闭合条件 =='); print(r1)
have = {n[2:] for n in K.ENV if n.startswith('x_')}, {n[2:] for n in K.ENV if n.startswith('a_')}
want = set(cd) | {'ar', 'T5', 'T7', 'T8', 'F1', 'F2'}, set(zc) | {'ar', 'Z2s', 'Z2i', 'Z4', 'Z5', 'Z7', 'F1', 'F2'}
print('公理类型的构造子恰是以上各条：', have == want)
ok = not fails and have == want and all(r1.values()) and not any(b for _, b in cnt.values()) and not any(b for _, b in cnt2.values()) and all(b for _, b in neg.values())
print('RESULT: as stated' if ok else 'RESULT: FAILED'); sys.exit(0 if ok else 1)
