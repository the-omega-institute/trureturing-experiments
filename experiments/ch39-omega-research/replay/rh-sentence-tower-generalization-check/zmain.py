"""定理 B 端到端：Φ^set 的代码 PHIz，它在 V 中的译式等价于塔中的 Φ*，再接 phi2.py 的末步。
等价的证明沿 Φ 的结构逐步生成（每一步用第 9.2 节末步的四条归约），整个证明项由检查器核对。"""
import phi2 as TW, reduce as RD                  # 塔要先加载，V 一侧才会用同一个记号系统
from zax import *

class Ast:                                       # 与 phi.py 的 Syn、Sem 同一接口，只记下公式的结构；all、ex 存函数
    zero = ('zero',)
    all = staticmethod(lambda f: ('all', f)); ex = staticmethod(lambda f: ('ex', f)); neg = staticmethod(lambda a: ('neg', a)); S = staticmethod(lambda t: ('S', t))
    plus, times, eq, mem, lv, imp, and_ = [staticmethod(lambda x, y, k=k: (k, x, y)) for k in ('plus', 'times', 'eq', 'mem', 'lv', 'imp', 'and')]
def Vr(**kw): return ('var', kw)                 # 变元：lvl 层号，z 在 V 中的值，d 在塔中的值，n 或 P、hs
PHIa = TW.Phi_(Ast)
def fold(a, al, var):                            # al：各构造的解释；var：量词下新变元的造法
    r = lambda b: fold(b, al, var); k = a[0]
    if k == 'zero': return al['zero']
    if k == 'var': return al['var'](a[1])
    if k in ('S', 'neg'): return al[k](r(a[1]))
    if k == 'lv': return al['lv'](r(a[1]), a[2] == Ast.zero)      # 数：层 0；集合：层 1
    if k in ('all', 'ex'): return al[k](lambda x: r(a[1](var(x))))
    return al[k](r(a[1]), r(a[2]))
zAL = {'zero': zeroV, 'var': lambda o: o['z'], 'S': lambda t: SV(t), 'plus': lambda t, u: fhat2(TW.addN, t, u), 'times': lambda t, u: fhat2(TW.mulN, t, u), 'eq': lambda t, u: eqV(t, u), 'mem': lambda t, u: memV(t, u),
    'lv': lambda t, z: memV(t, omV if z else powV(omV)), 'imp': arr, 'and': And, 'neg': Not, 'all': lambda f: pi(Vt, f), 'ex': lambda f: Not(pi(Vt, lambda x: Not(f(x))))}
dAL = {'zero': TW.zeroD, 'var': lambda o: o['d'], 'S': lambda t: TW.succD(t), 'plus': TW.plus, 'times': TW.times, 'eq': lambda t, u: TW.eqv(t, u), 'mem': lambda t, u: TW.mem(t, u),
    'lv': lambda t, z: TW.Lv(t, TW.zeroD if z else TW.oneD), 'imp': arr, 'and': And, 'neg': Not, 'all': TW.fa, 'ex': TW.ex}
def zsem(a): return fold(a, zAL, lambda x: Vr(z=x))
def dsem(a): return fold(a, dAL, lambda x: Vr(d=x))
def code(a, d, z):                               # 深度 d 处的 de Bruijn 代码；z：集合论一侧
    r = lambda b: code(b, d, z); k = a[0]
    if k == 'zero': return z0 if z else TW.tc(Z)
    if k == 'var': return (w_ if z else TW.v)(d - 1 - a[1]['lvl'])
    if k == 'S': return zS(r(a[1])) if z else TW.t1(TW.SUC, r(a[1]))
    if k in ('plus', 'times'): return (y2 if z else TW.t2)(TW.addN if k == 'plus' else TW.mulN, r(a[1]), r(a[2]))
    if k == 'lv': return zm(r(a[1]), yo if a[2] == Ast.zero else yw(yo)) if z else TW.Flv(r(a[1]), r(a[2]))
    if k == 'neg': return zneg(r(a[1])) if z else TW.nneg(r(a[1]))
    if k in ('all', 'ex'): return {('all', True): zq, ('ex', True): zx, ('all', False): TW.Fall, ('ex', False): TW.Fex}[k, z](code(a[1](Vr(lvl=d)), d + 1, z))
    return {'eq': (ze, TW.Feq), 'mem': (zm, TW.Fin), 'imp': (zi, TW.Fimp), 'and': (za, TW.Fand)}[k][0 if z else 1](r(a[1]), r(a[2]))
PHIz = Def('PHIz', code(PHIa, 0, True))          # Φ^set 的代码
PHI_same = Thm('PHI_same', eq(code(PHIa, 0, False), TW.PHI), rfl(TW.PHI))        # 塔一侧就是 phi.py 的 Φ
PhiV = zsem(PHIa)
PHIz_sat = Thm('PHIz_sat', arr(P_(PHIz, rz), PhiV), lam(P_(PHIz, rz), lambda h: h))      # 代码与译式定义相等
# --- 存在量词的归约 ---
def exz(p): return Not(pi(Vt, lambda x: Not(p(x))))
def exN_(p): return Not(pi(Nat, lambda n: Not(p(n))))
def nE(p, h, k):                                 # h : ¬∀¬p，目标 False
    al = whnf(whnf(infer(h)).a).a; return h(lamN(al, lambda x: p(x), k))
def _qe(A_, hi):
    b = lambda x: And(memV(x, omV), A_(x)); g = lambda n: A_(num(n)); n1, n2_ = pi(Vt, lambda x: Not(b(x))), pi(Nat, lambda n: Not(g(n)))
    f = lambda h: lam(n2_, lambda n: nE(b, h, lambda x, p: omE(pr1(p), x)(lam(Ex(Nat, lambda n: eqV(x, num(n))), lambda e: exE(e, F, lambda k, e: n(k)(hi(x, num(k), e, pr2(p))))))))
    return iffI(exz(b), exN_(g), f, lambda h: lam(n1, lambda n: nE(g, h, lambda k, a: n(num(k))(conj(omI(num(k), k, v_refl(num(k))), a)))))
QE = ThmN('QE', PV, INV, lambda A_, hi: Iff(exz(lambda x: And(memV(x, omV), A_(x))), exN_(lambda n: A_(num(n)))), _qe)
def _pe(A_):
    b = lambda x: And(TW.natP(x), A_(x)); g = lambda n: A_(TW.natD(n)); n1, n2_ = pi(TW.D, lambda x: arr(TW.SD(x), Not(b(x)))), pi(Nat, lambda n: Not(g(n)))
    f = lambda h: lam(n2_, lambda n: h(lamN(TW.D, lambda x: TW.SD(x), lambda x, s: b(x), lambda x, s, p: n(TW.toNat(x))(tr(sym(TW.nat_norm(x, pr2(ascribe(pr1(p), TW.natP(x))))), lambda w: A_(w), pr2(p))))))
    return iffI(TW.ex(b), exN_(g), f, lambda h: lam(n1, lambda n: nE(g, h, lambda k, a: n(TW.natD(k), triv, conj(TW.natI1(TW.natD(k), rfl(Z)), a)))))
PE = ThmN('PE', TW.PD, lambda A_: Iff(TW.exn(lambda x: A_(x)), exN_(lambda n: A_(TW.natD(n)))), _pe)
# --- 两边的译式等价：沿公式的结构 ---
def nv(n, l): return Vr(lvl=l, z=num(n), d=TW.natD(n), n=n, zt=num(n), dt=TW.natD(n), sd=triv)
def sv(p, hs, l): return Vr(lvl=l, z=setOf(p), d=RD.setD(p), P=p, hs=hs, sd=RD.setD_SD(p, hs))
def tT(t):                                       # 数项：(V 中的值, 数 n, 值 ~ num n)；塔中的值定义上就是 natD n
    k = t[0]
    if k == 'zero': return zeroV, Z, zero_num
    if k == 'var': n = t[1]['n']; return num(n), n, v_refl(num(n))
    if k == 'S': z, n, p = tT(t[1]); return SV(z), su(n), ascribe(S_cong(z, num(n), p), eqV(SV(z), num(su(n))))
    f = TW.addN if k == 'plus' else TW.mulN; z1_, n1, p1 = tT(t[1]); z2_, n2, p2 = tT(t[2])
    return fhat2(f, z1_, z2_), f(n1, n2), v_trans(fhat2(f, z1_, z2_), fhat2(f, num(n1), num(n2)), num(f(n1, n2)), fhat2_cong(f, z1_, num(n1), z2_, num(n2), p1, p2), Z6b(f, n1, n2))
def envs(cx):                                    # 上下文 → (V 的环境, 塔的环境, 它满足 OK)
    r, q, o = rz, TW.r0, TW.ok0
    for x in cx: a = x[1]; r, q, o = cv(a['z'], r), TW.cns(a['d'], q), TW.ok_cns(a['d'], q, a['sd'], o)
    return r, q, o
def trF(a, cx):                                  # Iff (V 中的译式) (塔中的译式)；每个量词单独成一条引理，对上下文中的 n、P 封闭
    if a[0] not in ('all', 'ex'): return trF_(a, cx)
    xs = [y for x in cx for y in ([x[1]['n']] if 'n' in x[1] else [x[1]['P'], x[1]['hs']])]; TR.append(a)
    return Thm('TR%d' % len(TR), pis(xs, Iff(zsem(a), dsem(a))), lams(xs, trF_(a, cx)))(*xs)
TR = []
def trF_(a, cx):
    k = a[0]; A_, B_ = zsem(a), dsem(a); L_ = len(cx)
    if k == 'eq':
        (x, m, p), (y, n, q) = tT(a[1]), tT(a[2]); d1, d2 = dsem(a[1]), dsem(a[2])
        f = lambda h: ascribe(mpr(RD.P_eq(m, n), num_inj(m, n, v_trans(num(m), x, num(n), v_symm(x, num(m), p), v_trans(x, y, num(n), h, q)))), B_)
        g = lambda h: v_trans(x, num(m), y, p, v_trans(num(m), num(n), y, mpr(Q_eq(m, n), mp(RD.P_eq(m, n), ascribe(h, TW.eqv(TW.natD(m), TW.natD(n))))), v_symm(y, num(n), q)))
        return iffI(A_, B_, f, g)
    if k == 'mem':
        x, m, p = tT(a[1]); P0, hs = a[2][1]['P'], a[2][1]['hs']; s = setOf(P0)
        return iffI(A_, B_, lambda h: ascribe(mpr(RD.P_mem(P0, m), mp(Q_mem(P0, hs, m), m_left(x, num(m), s, p, h))), B_),
            lambda h: m_left(num(m), x, s, v_symm(x, num(m), p), mpr(Q_mem(P0, hs, m), mp(RD.P_mem(P0, m), ascribe(h, TW.mem(TW.natD(m), RD.setD(P0)))))))
    if k == 'neg': i = trF(a[1], cx); x, y = zsem(a[1]), dsem(a[1]); return iffI(A_, B_, lambda h: lam(y, lambda u: h(mpr(i, u))), lambda h: lam(x, lambda u: h(mp(i, u))))
    if k in ('imp', 'and'):
        i, j = trF(a[1], cx), trF(a[2], cx)
        if k == 'and': return iffI(A_, B_, lambda h: conj(mp(i, pr1(h)), mp(j, pr2(h))), lambda h: conj(mpr(i, pr1(h)), mpr(j, pr2(h))))
        return iffI(A_, B_, lambda h: lam(dsem(a[1]), lambda u: mp(j, h(mpr(i, u)))), lambda h: lam(zsem(a[1]), lambda u: mpr(j, h(mp(i, u)))))
    b = lambda x: a[1](x)[2]; g = a[1](Vr(lvl=L_)); isn = g[1][2] == Ast.zero
    if not (g[0] == ('imp' if k == 'all' else 'and') and g[1][0] == 'lv' and g[1][1] == Vr(lvl=L_)): raise Err('Φ 里有没有相对化的量词')
    r, q, o = envs(cx); cz, cd_ = code(g[2], L_ + 1, True), code(g[2], L_ + 1, False); hi, hs, _ = iV(cz, r)
    Az, Ad = lam(Vt, lambda x: zsem(b(Vr(z=x)))), lam(TW.D, lambda x: dsem(b(Vr(d=x))))
    hi, hs = ascribe(hi, INV(Az)), ascribe(hs, STB(Az))                              # 替换与稳定由引理 A、B 给出
    if isn:
        i = lam(Nat, lambda n: (lambda x: ascribe(trF(b(x), cx + [x]), Iff(Az(num(n)), Ad(TW.natD(n)))))(nv(n, L_)))
        if k == 'all':
            l, r_ = pi(Nat, lambda n: Az(num(n))), pi(Nat, lambda n: Ad(TW.natD(n)))
            m = iffI(l, r_, lambda h: lam(Nat, lambda n: mp(i(n), h(n))), lambda h: lam(Nat, lambda n: mpr(i(n), h(n)))); return ascribe(iff_trans(iff_trans(Q_num(Az, hi, hs), m), iff_symm(RD.P_num(Ad))), Iff(A_, B_))
        p, p2 = (lambda n: Az(num(n))), (lambda n: Ad(TW.natD(n))); u = lambda p: pi(Nat, lambda n: Not(p(n)))
        m = iffI(exN_(p), exN_(p2), lambda h: lam(u(p2), lambda n: nE(p, h, lambda k, x: n(k)(mp(i(k), x)))), lambda h: lam(u(p), lambda n: nE(p2, h, lambda k, x: n(k)(mpr(i(k), x)))))
        return ascribe(iff_trans(iff_trans(QE(Az, hi), m), iff_symm(PE(Ad))), Iff(A_, B_))
    if k != 'all': raise Err('Φ 里只有对集合的全称量词')
    rp = ascribe(TW.repS(cd_, q, o), TW.REP(Ad)); st = lambda p: STN(p)
    i = lamN(NP, st, lambda p, h: (lambda x: ascribe(trF(b(x), cx + [x]), Iff(Az(setOf(p)), Ad(RD.setD(p)))))(sv(p, h, L_)))
    l, r_ = pi(NP, lambda p: arr(st(p), Az(setOf(p)))), pi(NP, lambda p: arr(st(p), Ad(RD.setD(p))))
    m = iffI(l, r_, lambda h: lamN(NP, st, lambda p, s: mp(i(p, s), h(p, s))), lambda h: lamN(NP, st, lambda p, s: mpr(i(p, s), h(p, s))))
    return ascribe(iff_trans(iff_trans(Q_set(Az, hi), m), iff_symm(RD.P_set(Ad, rp))), Iff(A_, B_))
PHI_tr = Thm('PHI_tr', Iff(PhiV, TW.PhiS), trF(PHIa, []))
MAINZ = ThmN('MAINZ', FPz, ARZ, lambda ar, har: PfZ(AxZ(ar), PHIz), lambda ar, har, h: pi(Nat, lambda m: eq(TW.Rpsi(m), tt)), lambda ar, har, h: TW.final(mp(PHI_tr, PHIz_sat(ThmB(ar, har, PHIz, h, rz)))))
MAINZ0 = Thm('MAINZ0', arr(PfZ(AxZ(lam(Sy, lambda _: F)), PHIz), pi(Nat, lambda m: eq(TW.Rpsi(m), tt))), MAINZ(lam(Sy, lambda _: F), lamN(Sy, lambda a: F, lambda a, h: bot(h, SND(a)))))      # Ar 取空集
