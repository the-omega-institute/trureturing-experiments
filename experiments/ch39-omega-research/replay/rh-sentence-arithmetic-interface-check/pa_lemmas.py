#!/usr/bin/env python3
"""interface-proof.md 第 3 节的 PA 引理，逐条写成 fol.py 的推导。引理名与正文编号相同。

每条引理是闭的 PA 定理：没有剩余假设，只用 PA1–PA7。模式字母 '?St' 代表任意公式 St(u,w,w')。
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fol import *

# ================================================================ 第 1.2、1.3 节的缩写
ONE, TWO = S(Z), S(S(Z))
def Le(x, y): return EX(lambda d: EQ(x + d, y))
def Lt(x, y): return Le(S(x), y)
def Dvd(z, x): return EX(lambda q: EQ(q * z, x))
def Cp(x, y): return ALL(lambda z: IMP(Dvd(z, x), Dvd(z, y), EQ(z, ONE)))
def mu(d, i): return S(S(i) * d)
def Rem(c, m, w): return AND(Lt(w, m), EX(lambda q: EQ(q * m + w, c)))
def Bt(c, d, i, w): return Rem(c, mu(d, i), w)
def pair(x, y): return (x + y) * (x + y) + x
def GrAr(g0, St, k, y):
    return EX(lambda c, d: AND(Bt(c, d, Z, g0), Bt(c, d, k, y), ALL(lambda u: IMP(Lt(u, k), ALL(lambda w, w1: IMP(
        Bt(c, d, u, w), Bt(c, d, S(u), w1), St(u, w, w1)), 2)))), 2)
def StAny(u, w, w1): return mk('P', '?St', u, w, w1)

# ================================================================ 3.1 加法与乘法
def by_ind(P, base, step): return lambda n: use(induct(P, base, step), n)
def zS(h):
    """h : S t = 0，得 ⊥"""
    return mp(PA1(h.concl.args[0].args[0]), sym(h))

a0 = lemma('a0', 1, lambda n: OR(EQ(n, Z), EX(lambda p: EQ(n, S(p)))), lambda n: by_ind(
    lambda n: OR(EQ(n, Z), EX(lambda p: EQ(n, S(p)))), orL(refl(Z), EX(lambda p: EQ(Z, S(p)))),
    lambda n, ih: orR(EQ(S(n), Z), exi(lambda p: EQ(S(n), S(p)), n, refl(S(n)))))(n))
a1 = lemma('a1', 1, lambda n: EQ(Z + n, n), by_ind(lambda n: EQ(Z + n, n), PA3(Z), lambda n, ih: trans(PA4(Z, n), cong(S, ih))))
a2 = lemma('a2', 2, lambda n, m: EQ(S(n) + m, S(n + m)), lambda n, m: by_ind(
    lambda m: EQ(S(n) + m, S(n + m)), trans(PA3(S(n)), sym(cong(S, PA3(n)))),
    lambda m, ih: trans(PA4(S(n), m), cong(S, ih), sym(cong(S, PA4(n, m)))))(m))
a3 = lemma('a3', 2, lambda n, m: EQ(n + m, m + n), lambda n, m: by_ind(
    lambda m: EQ(n + m, m + n), trans(PA3(n), sym(a1(n))), lambda m, ih: trans(PA4(n, m), cong(S, ih), sym(a2(m, n))))(m))
a4 = lemma('a4', 3, lambda n, m, k: EQ((n + m) + k, n + (m + k)), lambda n, m, k: by_ind(
    lambda k: EQ((n + m) + k, n + (m + k)), trans(PA3(n + m), cong(lambda t: n + t, sym(PA3(m)))),
    lambda k, ih: trans(PA4(n + m, k), cong(S, ih), sym(PA4(n, m + k)), cong(lambda t: n + t, sym(PA4(m, k)))))(k))
a5 = lemma('a5', 3, lambda n, m, k: IMP(EQ(n + m, n + k), EQ(m, k)), lambda n, m, k: by_ind(
    lambda n: IMP(EQ(n + m, n + k), EQ(m, k)), imp(EQ(Z + m, Z + k), lambda h: trans(sym(a1(m)), h, a1(k))),
    lambda n, ih: imp(EQ(S(n) + m, S(n) + k), lambda h: mp(ih, mp(PA2(n + m, n + k), trans(sym(a2(n, m)), h, a2(n, k))))))(n))
a6 = lemma('a6', 2, lambda n, m: IMP(EQ(n + m, Z), AND(EQ(n, Z), EQ(m, Z))), lambda n, m: imp(EQ(n + m, Z), lambda h: ore(
    a0(m), lambda e: conj(trans(sym(PA3(n)), rw(lambda t: EQ(n + t, Z), e, h)), e),
    lambda s: exe(s, lambda p, e: exfalso(AND(EQ(n, Z), EQ(m, Z)), zS(trans(sym(PA4(n, p)), rw(lambda t: EQ(n + t, Z), e, h))))))))
a7 = lemma('a7', 1, lambda n: EQ(Z * n, Z), by_ind(lambda n: EQ(Z * n, Z), PA5(Z), lambda n, ih: trans(PA6(Z, n), PA3(Z * n), ih)))
a4r = lemma('a4r', 3, lambda x, y, z: EQ((x + y) + z, (x + z) + y), lambda x, y, z: trans(
    a4(x, y, z), cong(lambda t: x + t, a3(y, z)), sym(a4(x, z, y))))
a8 = lemma('a8', 2, lambda n, m: EQ(S(n) * m, n * m + m), lambda n, m: by_ind(
    lambda m: EQ(S(n) * m, n * m + m), trans(PA5(S(n)), sym(trans(PA3(n * Z), PA5(n)))),
    lambda m, ih: trans(PA6(S(n), m), cong(lambda t: t + S(n), ih), PA4(n * m + m, n), cong(S, a4r(n * m, m, n)),
                        sym(PA4(n * m + n, m)), cong(lambda t: t + S(m), sym(PA6(n, m)))))(m))
a9 = lemma('a9', 2, lambda n, m: EQ(n * m, m * n), lambda n, m: by_ind(
    lambda m: EQ(n * m, m * n), trans(PA5(n), sym(a7(n))),
    lambda m, ih: trans(PA6(n, m), cong(lambda t: t + n, ih), sym(a8(m, n))))(m))
a10 = lemma('a10', 3, lambda n, m, k: EQ(n * (m + k), n * m + n * k), lambda n, m, k: by_ind(
    lambda k: EQ(n * (m + k), n * m + n * k),
    trans(cong(lambda t: n * t, PA3(m)), sym(trans(cong(lambda t: n * m + t, PA5(n)), PA3(n * m)))),
    lambda k, ih: trans(cong(lambda t: n * t, PA4(m, k)), PA6(n, m + k), cong(lambda t: t + n, ih), a4(n * m, n * k, n),
                        cong(lambda t: n * m + t, sym(PA6(n, k)))))(k))
a10b = lemma('a10b', 3, lambda m, k, n: EQ((m + k) * n, m * n + k * n), lambda m, k, n: trans(
    a9(m + k, n), a10(n, m, k), cong(lambda t: t + n * k, a9(n, m)), cong(lambda t: m * n + t, a9(n, k))))
a11 = lemma('a11', 3, lambda n, m, k: EQ((n * m) * k, n * (m * k)), lambda n, m, k: by_ind(
    lambda k: EQ((n * m) * k, n * (m * k)), trans(PA5(n * m), sym(trans(cong(lambda t: n * t, PA5(m)), PA5(n)))),
    lambda k, ih: trans(PA6(n * m, k), cong(lambda t: t + n * m, ih), sym(a10(n, m * k, m)),
                        cong(lambda t: n * t, sym(PA6(m, k)))))(k))
a12 = lemma('a12', 1, lambda n: EQ(n * ONE, n), lambda n: trans(PA6(n, Z), cong(lambda t: t + n, PA5(n)), a1(n)))
a12b = lemma('a12b', 1, lambda n: EQ(ONE * n, n), lambda n: trans(a9(ONE, n), a12(n)))
a13 = lemma('a13', 1, lambda n: EQ(n + ONE, S(n)), lambda n: trans(PA4(n, Z), cong(S, PA3(n))))
a4c = lemma('a4c', 3, lambda x, y, z: EQ(x + (y + z), y + (x + z)), lambda x, y, z: trans(
    sym(a4(x, y, z)), cong(lambda t: t + z, a3(x, y)), a4(y, x, z)))
a11c = lemma('a11c', 3, lambda x, y, z: EQ(x * (y * z), y * (x * z)), lambda x, y, z: trans(
    sym(a11(x, y, z)), cong(lambda t: t * z, a9(x, y)), a11(y, x, z)))


# ---------------------------------------------------------------- (SR)：把半环恒等式展开成推导（不是可信规则）
def mono(p):
    if not p: return ONE
    v = mk('v', p[0])
    return v if len(p) == 1 else v * mono(p[1:])
def summ(M):
    if not M: return Z
    return mono(M[0]) if len(M) == 1 else mono(M[0]) + summ(M[1:])
def m_add(M, N):
    """⊢ summ M + summ N = summ R，R 是归并"""
    sM, sN = summ(M), summ(N)
    if not M: return N, a1(sN)
    if not N: return M, PA3(sM)
    if M[0] <= N[0]:
        p = mono(M[0])
        if len(M) == 1: return (M[0],) + N, refl(p + sN)
        R, th = m_add(M[1:], N)
        return (M[0],) + R, trans(a4(p, summ(M[1:]), sN), cong(lambda x: p + x, th))
    q = mono(N[0])
    if len(N) == 1: return (N[0],) + M, a3(sM, q)
    R, th = m_add(M, N[1:])
    return (N[0],) + R, trans(a4c(sM, q, summ(N[1:])), cong(lambda x: q + x, th))
def m_mono(p, q):
    mp_, mq = mono(p), mono(q)
    if not p: return q, a12b(mq)
    if not q: return p, a12(mp_)
    if p[0] <= q[0]:
        v = mk('v', p[0])
        if len(p) == 1: return p + q, refl(v * mq)
        r, th = m_mono(p[1:], q)
        return (p[0],) + r, trans(a11(v, mono(p[1:]), mq), cong(lambda x: v * x, th))
    v = mk('v', q[0])
    if len(q) == 1: return (q[0],) + p, a9(mp_, v)
    r, th = m_mono(p, q[1:])
    return (q[0],) + r, trans(a11c(mp_, v, mono(q[1:])), cong(lambda x: v * x, th))
def m_ms(p, N):
    if not N: return (), PA5(mono(p))
    r, t1 = m_mono(p, N[0])
    if len(N) == 1: return (r,), t1
    P, q, rest = mono(p), mono(N[0]), summ(N[1:])
    R2, t2 = m_ms(p, N[1:])
    R, t3 = m_add((r,), R2)
    return R, trans(a10(P, q, rest), cong(lambda x: x + P * rest, t1), cong(lambda x: mono(r) + x, t2), t3)
def m_mul(M, N):
    if not M: return (), a7(summ(N))
    if len(M) == 1: return m_ms(M[0], N)
    p, rest, sN = mono(M[0]), summ(M[1:]), summ(N)
    R1, t1 = m_ms(M[0], N)
    R2, t2 = m_mul(M[1:], N)
    R, t3 = m_add(R1, R2)
    return R, trans(a10b(p, rest, sN), cong(lambda x: x + rest * sN, t1), cong(lambda x: summ(R1) + x, t2), t3)
_norm = {}
def norm(t):
    """返回 (单项式的有序多重集, ⊢ t = 标准形)"""
    r = _norm.get(t.uid)
    if r is None:
        g = t.tag
        if g == 'v': r = ((t.args[0],),), refl(t)
        elif g == '0': r = (), refl(Z)
        elif g == 'S':
            M, th = norm(t.args[0])
            R, t2 = m_add(M, ((),))
            r = R, trans(sym(a13(t.args[0])), cong(lambda x: x + ONE, th), t2)
        elif g in '+*':
            a, b = t.args
            (M, ta), (N, tb) = norm(a), norm(b)
            sM = summ(M)
            op = (lambda x, y: x + y) if g == '+' else (lambda x, y: x * y)
            R, t2 = (m_add if g == '+' else m_mul)(M, N)
            r = R, trans(cong(lambda x: op(x, b), ta), cong(lambda x: op(sM, x), tb), t2)
        else: raise ProofError("norm")
        _norm[t.uid] = r
    return r
RING = [0]
def ring(a, b):
    """⊢ a = b；两边展开不同就报错"""
    (M, ta), (N, tb) = norm(a), norm(b)
    if M != N: raise ProofError("ring: %s = %s" % (show(a), show(b)))
    RING[0] += 1
    return refl(a) if a is b else trans(ta, sym(tb))

# ================================================================ 3.2 序
o0 = lemma('o0', 2, lambda x, y: IFF(Lt(x, y), EX(lambda d: EQ(x + S(d), y))), lambda x, y: conj(
    imp(Lt(x, y), lambda h: exe(h, lambda d, e: exi(lambda d: EQ(x + S(d), y), d, trans(ring(x + S(d), S(x) + d), e)))),
    imp(EX(lambda d: EQ(x + S(d), y)), lambda h: exe(h, lambda d, e: exi(lambda d: EQ(S(x) + d, y), d, trans(ring(S(x) + d, x + S(d)), e))))))
le_refl = lemma('o1.refl', 1, lambda x: Le(x, x), lambda x: exi(lambda d: EQ(x + d, x), Z, PA3(x)))
le_add = lemma('o1.add', 2, lambda x, k: Le(x, x + k), lambda x, k: exi(lambda d: EQ(x + d, x + k), k, refl(x + k)))
zero_le = lemma('o1.zero', 1, lambda x: Le(Z, x), lambda x: exi(lambda d: EQ(Z + d, x), x, a1(x)))
lt_S = lemma('o1.lt', 1, lambda x: Lt(x, S(x)), lambda x: le_refl(S(x)))
one_le_S = lemma('o1.one', 1, lambda x: Le(ONE, S(x)), lambda x: exi(lambda d: EQ(ONE + d, S(x)), x, ring(ONE + x, S(x))))
o2 = lemma('o2', 3, lambda x, y, z: IMP(Le(x, y), Le(y, z), Le(x, z)), lambda x, y, z: imps([Le(x, y), Le(y, z)], lambda h1, h2:
    exe(h1, lambda d, e1: exe(h2, lambda f, e2: exi(lambda t: EQ(x + t, z), d + f, trans(sym(a4(x, d, f)), cong(lambda t: t + f, e1), e2))))))
o3f = lemma('o3.f', 2, lambda x, y: IMP(Le(x, y), Le(S(x), S(y))), lambda x, y: imp(Le(x, y), lambda h: exe(h, lambda d, e:
    exi(lambda t: EQ(S(x) + t, S(y)), d, trans(a2(x, d), cong(S, e))))))
o3b = lemma('o3.b', 2, lambda x, y: IMP(Le(S(x), S(y)), Le(x, y)), lambda x, y: imp(Le(S(x), S(y)), lambda h: exe(h, lambda d, e:
    exi(lambda t: EQ(x + t, y), d, mp(PA2(x + d, y), trans(sym(a2(x, d)), e))))))
o2c = lemma('o2.c', 3, lambda x, y, z: IMP(Le(x, y), Lt(y, z), Lt(x, z)), lambda x, y, z: imps([Le(x, y), Lt(y, z)], lambda h1, h2:
    use(o2(S(x), S(y), z), use(o3f(x, y), h1), h2)))
o4f = lemma('o4.f', 2, lambda x, y: IMP(Le(x, y), OR(Lt(x, y), EQ(x, y))), lambda x, y: imp(Le(x, y), lambda h: exe(h, lambda d, e: ore(
    a0(d), lambda z: orR(Lt(x, y), trans(sym(PA3(x)), cong(lambda t: x + t, sym(z)), e)),
    lambda s: exe(s, lambda p, hp: orL(exi(lambda t: EQ(S(x) + t, y), p, trans(ring(S(x) + p, x + S(p)), cong(lambda t: x + t, sym(hp)), e)), EQ(x, y)))))))
o4g = lemma('o4.g', 2, lambda x, y: IMP(Lt(x, y), Le(x, y)), lambda x, y: imp(Lt(x, y), lambda h: exe(h, lambda d, e:
    exi(lambda t: EQ(x + t, y), S(d), trans(ring(x + S(d), S(x) + d), e)))))
o4s = lemma('o4.s', 2, lambda x, y: IMP(Le(x, S(y)), OR(Le(x, y), EQ(x, S(y)))), lambda x, y: imp(Le(x, S(y)), lambda h: ore(
    use(o4f(x, S(y)), h), lambda l: orL(use(o3b(x, y), l), EQ(x, S(y))), lambda e: orR(Le(x, y), e))))
o5a = lemma('o5.a', 1, lambda x: Neg(Lt(x, x)), lambda x: imp(Lt(x, x), lambda h: exe(h, lambda d, e:
    zS(use(a5(x, S(d), Z), trans(ring(x + S(d), S(x) + d), e, sym(PA3(x))))))))
o5b = lemma('o5.b', 1, lambda x: Neg(Lt(x, Z)), lambda x: imp(Lt(x, Z), lambda h: exe(h, lambda d, e: zS(trans(sym(a2(x, d)), e)))))
o5c = lemma('o5.c', 1, lambda x: IMP(Le(x, Z), EQ(x, Z)), lambda x: imp(Le(x, Z), lambda h: exe(h, lambda d, e: andL(use(a6(x, d), e)))))
le_S = lemma('o1.leS', 1, lambda x: Le(x, S(x)), lambda x: use(o4g(x, S(x)), le_refl(S(x))))
o6 = lemma('o6', 2, lambda x, y: OR(Le(x, y), Lt(y, x)), lambda x, y: by_ind(
    lambda x: OR(Le(x, y), Lt(y, x)), orL(zero_le(y), Lt(y, Z)), lambda x, ih: ore(
        ih, lambda h: ore(use(o4f(x, y), h), lambda l: orL(l, Lt(y, S(x))),
                          lambda e: orR(Le(S(x), y), rw(lambda t: Lt(t, S(x)), e, le_refl(S(x))))),
        lambda h: orR(Le(S(x), y), use(o2(S(y), x, S(x)), h, le_S(x)))))(x))
tri = lemma('o6.tri', 2, lambda x, y: OR(Lt(x, y), OR(EQ(x, y), Lt(y, x))), lambda x, y: ore(
    o6(x, y), lambda h: ore(use(o4f(x, y), h), lambda l: orL(l, OR(EQ(x, y), Lt(y, x))), lambda e: orR(Lt(x, y), orL(e, Lt(y, x)))),
    lambda h: orR(Lt(x, y), orR(EQ(x, y), h))))
nle = lemma('o6.nle', 2, lambda x, y: IMP(Neg(Le(x, y)), Lt(y, x)), lambda x, y: imp(Neg(Le(x, y)), lambda n: ore(
    o6(x, y), lambda h: absurd(Lt(y, x), h, n), lambda h: h)))
o7 = lemma('o7', 3, lambda x, y, z: IMP(Le(x, y), Le(z * x, z * y)), lambda x, y, z: imp(Le(x, y), lambda h: exe(h, lambda d, e:
    exi(lambda t: EQ(z * x + t, z * y), z * d, trans(sym(a10(z, x, d)), cong(lambda t: z * t, e))))))
o8 = lemma('o8', 2, lambda x, z: IMP(Le(ONE, z), Le(x, z * x)), lambda x, z: imp(Le(ONE, z), lambda h: exe(h, lambda d, e:
    exi(lambda t: EQ(x + t, z * x), d * x, trans(ring(x + d * x, (ONE + d) * x), cong(lambda t: t * x, e))))))
o8b = lemma('o8.b', 2, lambda x, y: IMP(Le(ONE, x), Le(ONE, y), Le(ONE, x * y)), lambda x, y: imps([Le(ONE, x), Le(ONE, y)], lambda h1, h2:
    use(o2(ONE, y, x * y), h2, use(o8(y, x), h1))))
o9a = lemma('o9.a', 1, lambda n: IMP(Le(ONE, n), EX(lambda p: EQ(n, S(p)))), lambda n: imp(Le(ONE, n), lambda h: exe(h, lambda d, e:
    exi(lambda p: EQ(n, S(p)), d, trans(sym(e), ring(ONE + d, S(d)))))))
o9b = lemma('o9.b', 1, lambda n: IMP(Neg(EQ(n, Z)), Le(ONE, n)), lambda n: imp(Neg(EQ(n, Z)), lambda h: ore(
    a0(n), lambda e: absurd(Le(ONE, n), e, h), lambda s: exe(s, lambda p, e: rw(lambda t: Le(ONE, t), sym(e), one_le_S(p))))))
o9c = lemma('o9.c', 1, lambda n: IMP(Le(ONE, n), Neg(EQ(n, Z))), lambda n: imps([Le(ONE, n), EQ(n, Z)], lambda h, e:
    use(o5b(Z), rw(lambda t: Le(ONE, t), e, h))))

# ================================================================ 3.3 最小数原理（模式：P 是 Python 函数 项 -> 公式）
def LNP(P):
    chi = lambda n: ALL(lambda m: IMP(Lt(m, n), Neg(P(m))))
    Q = lambda n: AND(P(n), chi(n))
    def body(no):
        base = alls(1, lambda m: imps([Lt(m, Z), P(m)], lambda l, _: use(o5b(m), l)))
        step = lambda n, ih: alls(1, lambda m: imps([Lt(m, S(n)), P(m)], lambda l, p: ore(
            use(o4f(m, n), use(o3b(m, n), l)), lambda l1: use(ih, m, l1, p),
            lambda e: mp(no, exi(Q, n, conj(rw(P, e, p), ih))))))
        return induct(chi, base, step)
    return imp(EX(P), lambda h: by_raa(EX(Q), lambda no: exe(h, lambda n, p: use(body(no), S(n), n, le_refl(S(n)), p))))
LEMMAS['LNP[?P]'] = LNP(lambda n: mk('P', '?P', n))

# ================================================================ 3.4 带余除法
D1 = lemma('D1', 2, lambda m, c: IMP(Le(ONE, m), EX(lambda w: Rem(c, m, w))), lambda m, c: imp(Le(ONE, m), lambda h1: by_ind(
    lambda c: EX(lambda w: Rem(c, m, w)),
    exi(lambda w: Rem(Z, m, w), Z, conj(h1, exi(lambda q: EQ(q * m + Z, Z), Z, ring(Z * m + Z, Z)))),
    lambda c, ih: exe(ih, lambda w, r: exe(andR(r), lambda q, hq: ore(
        use(o4f(S(w), m), andL(r)),
        lambda l: exi(lambda w: Rem(S(c), m, w), S(w), conj(l, exi(lambda q: EQ(q * m + S(w), S(c)), q, trans(PA4(q * m, w), cong(S, hq))))),
        lambda e: exi(lambda w: Rem(S(c), m, w), Z, conj(h1, exi(lambda q: EQ(q * m + Z, S(c)), S(q), trans(
            ring(S(q) * m + Z, q * m + m), cong(lambda t: q * m + t, sym(e)), PA4(q * m, w), cong(S, hq)))))))))(c)))
def _D2a(m, q, q1, w, w1):
    def f(h, hw, l):
        def g(e, he):
            R = m + (e * m + w1)
            h1 = trans(cong(lambda t: t * m + w1, sym(he)), ring((S(q) + e) * m + w1, q * m + R))
            h2 = use(a5(q * m, w, R), trans(h, h1))
            return use(o5a(w), use(o2(S(w), m, w), hw, exi(lambda t: EQ(m + t, w), e * m + w1, sym(h2))))
        return exe(l, g)
    return imps([EQ(q * m + w, q1 * m + w1), Lt(w, m), Lt(q, q1)], f)
D2a = lemma('D2.a', 5, lambda m, q, q1, w, w1: IMP(EQ(q * m + w, q1 * m + w1), Lt(w, m), Lt(q, q1), BOT), _D2a)
D2 = lemma('D2', 4, lambda c, m, w, w1: IMP(Rem(c, m, w), Rem(c, m, w1), EQ(w, w1)), lambda c, m, w, w1: imps(
    [Rem(c, m, w), Rem(c, m, w1)], lambda r, r1: exe(andR(r), lambda q, hq: exe(andR(r1), lambda q1, hq1: ore(
        tri(q, q1), lambda l: exfalso(EQ(w, w1), use(D2a(m, q, q1, w, w1), trans(hq, sym(hq1)), andL(r), l)),
        lambda o: ore(o, lambda e: use(a5(q * m, w, w1), trans(hq, sym(hq1), cong(lambda t: t * m + w1, sym(e)))),
                      lambda l: exfalso(EQ(w, w1), use(D2a(m, q1, q, w1, w), trans(hq1, sym(hq)), andL(r1), l))))))))
D3 = lemma('D3', 3, lambda c, m, w: IMP(Rem(c, m, w), Le(w, c)), lambda c, m, w: imp(Rem(c, m, w), lambda r: exe(andR(r), lambda q, hq:
    exi(lambda t: EQ(w + t, c), q * m, trans(a3(w, q * m), hq)))))
D4 = lemma('D4', 4, lambda c, m, w, z: IMP(Rem(c, m, w), Dvd(m, z), Rem(c + z, m, w)), lambda c, m, w, z: imps(
    [Rem(c, m, w), Dvd(m, z)], lambda r, h: exe(andR(r), lambda q, hq: exe(h, lambda q1, hq1: conj(andL(r), exi(
        lambda t: EQ(t * m + w, c + z), q + q1, trans(ring((q + q1) * m + w, (q * m + w) + q1 * m), cong(lambda t: t + q1 * m, hq),
                                                      cong(lambda t: c + t, hq1))))))))

# ================================================================ 3.5 整除
v1a = lemma('v1.a', 1, lambda z: Dvd(z, Z), lambda z: exi(lambda q: EQ(q * z, Z), Z, a7(z)))
v1b = lemma('v1.b', 1, lambda z: Dvd(z, z), lambda z: exi(lambda q: EQ(q * z, z), ONE, a12b(z)))
v1c = lemma('v1.c', 2, lambda z, q: Dvd(z, q * z), lambda z, q: exi(lambda t: EQ(t * z, q * z), q, refl(q * z)))
v2 = lemma('v2', 3, lambda z, x, k: IMP(Dvd(z, x), Dvd(z, k * x)), lambda z, x, k: imp(Dvd(z, x), lambda h: exe(h, lambda q, e:
    exi(lambda t: EQ(t * z, k * x), k * q, trans(a11(k, q, z), cong(lambda t: k * t, e))))))
v2r = lemma('v2.r', 3, lambda z, x, k: IMP(Dvd(z, x), Dvd(z, x * k)), lambda z, x, k: imp(Dvd(z, x), lambda h:
    rw(lambda t: Dvd(z, t), a9(k, x), use(v2(z, x, k), h))))
v3 = lemma('v3', 3, lambda z, x, y: IMP(Dvd(z, x), Dvd(x, y), Dvd(z, y)), lambda z, x, y: imps([Dvd(z, x), Dvd(x, y)], lambda h1, h2:
    exe(h2, lambda k, e: rw(lambda t: Dvd(z, t), e, use(v2(z, x, k), h1)))))
def _v4(z, x, y):
    def f(h1, h2):
        def g(q, e1, p, e2):
            def c1(l):
                return exe(l, lambda e, he: exi(lambda t: EQ(t * z, y), e, sym(use(a5(x, y, e * z), trans(
                    sym(e2), cong(lambda t: t * z, sym(he)), a10b(q, e, z), cong(lambda t: t + e * z, e1))))))
            def c2(l):
                def k(e, he):
                    r = S(e) * z
                    E = trans(sym(a4(x, y, r)), cong(lambda t: t + r, sym(e2)), ring(p * z + r, (S(p) + e) * z),
                              cong(lambda t: t * z, he), e1, sym(PA3(x)))
                    y0 = andL(use(a6(y, r), use(a5(x, y + r, Z), E)))
                    return rw(lambda t: Dvd(z, t), sym(y0), v1a(z))
                return exe(l, k)
            return ore(o6(q, p), c1, c2)
        return exe(h1, lambda q, e1: exe(h2, lambda p, e2: g(q, e1, p, e2)))
    return imps([Dvd(z, x), Dvd(z, x + y)], f)
v4 = lemma('v4', 3, lambda z, x, y: IMP(Dvd(z, x), Dvd(z, x + y), Dvd(z, y)), _v4)
def _v5(z):
    G = EQ(z, ONE)
    def f(q, e):
        c0 = lambda e0: exfalso(G, mp(PA1(Z), trans(sym(a7(z)), cong(lambda t: t * z, sym(e0)), e)))
        d0 = lambda e0: exfalso(G, mp(PA1(Z), trans(sym(PA5(q)), cong(lambda t: q * t, sym(e0)), e)))
        def both(a, ha, b, hb):
            E = trans(ring(S(a * S(b) + b), S(a) * S(b)), cong(lambda t: t * S(b), sym(ha)), cong(lambda t: q * t, sym(hb)), e)
            b0 = andR(use(a6(a * S(b), b), mp(PA2(a * S(b) + b, Z), E)))
            return trans(hb, cong(S, b0))
        return ore(a0(q), c0, lambda s: exe(s, lambda a, ha: ore(a0(z), d0, lambda s: exe(s, lambda b, hb: both(a, ha, b, hb)))))
    return imp(Dvd(z, ONE), lambda h: exe(h, f))
v5 = lemma('v5', 1, lambda z: IMP(Dvd(z, ONE), EQ(z, ONE)), _v5)
v6 = lemma('v6', 2, lambda z, x: IMP(Dvd(z, x), Le(ONE, x), Le(ONE, z)), lambda z, x: imps([Dvd(z, x), Le(ONE, x)], lambda h, h1: ore(
    a0(z), lambda e: exfalso(Le(ONE, z), exe(h, lambda q, hq: use(o9c(x), h1, trans(sym(hq), cong(lambda t: q * t, e), PA5(q))))),
    lambda s: exe(s, lambda p, e: rw(lambda t: Le(ONE, t), sym(e), one_le_S(p))))))
cp_sym = lemma('cp.sym', 2, lambda x, y: IMP(Cp(x, y), Cp(y, x)), lambda x, y: imp(Cp(x, y), lambda h: alls(1, lambda z: imps(
    [Dvd(z, y), Dvd(z, x)], lambda a, b: use(h, z, b, a)))))

# ================================================================ 3.6 公倍数
def AllDvd(n, D): return ALL(lambda j: IMP(Le(ONE, j), Le(j, n), Dvd(j, D)))
CM = lemma('CM', 1, lambda n: EX(lambda D: AND(Le(ONE, D), AllDvd(n, D))), by_ind(
    lambda n: EX(lambda D: AND(Le(ONE, D), AllDvd(n, D))),
    exi(lambda D: AND(Le(ONE, D), AllDvd(Z, D)), ONE, conj(le_refl(ONE), alls(1, lambda j: imps([Le(ONE, j), Le(j, Z)], lambda a, b:
        exfalso(Dvd(j, ONE), use(o9c(j), a, use(o5c(j), b))))))),
    lambda n, ih: exe(ih, lambda D, h: exi(lambda D: AND(Le(ONE, D), AllDvd(S(n), D)), D * S(n), conj(
        use(o8b(D, S(n)), andL(h), one_le_S(n)), alls(1, lambda j: imps([Le(ONE, j), Le(j, S(n))], lambda a, b: ore(
            use(o4s(j, n), b), lambda l: use(v2r(j, D, S(n)), use(andR(h), j, a, l)),
            lambda e: rw(lambda t: Dvd(t, D * S(n)), sym(e), v1c(S(n), D))))))))))

# ================================================================ 3.7 Bezout
def _Bez(P, m):
    goal = EX(lambda x, u: EQ(x * P, u * m + ONE), 2)
    combo = lambda g: EX(lambda x, u: EQ(x * P, u * m + g), 2)
    phi = lambda g: AND(Le(ONE, g), combo(g))
    def two(g, x, u, th): return exi(lambda x: EX(lambda u: EQ(x * P, u * m + g)), x, exi(lambda u: EQ(x * P, u * m + g), u, th))
    def f(h1, h2, hcp):
        start = exi(phi, P, conj(h1, two(P, ONE, Z, ring(ONE * P, Z * m + P))))
        def main(P1, eP, m1, em_):
            def low(g, hg, x, u, hu):
                hphi, hmin = andL(hg), andR(hg)
                def divides(T, mk_eq):
                    """g | T：T = q g + r；r ≠ 0 时用 mk_eq(q,r,hq) 给出 (x', u', ⊢ x' P = u' m + r)"""
                    def h(r, hr):
                        def k(q, hq):
                            def pos(n):
                                x1, u1, th = mk_eq(q, r, hq)
                                return exfalso(Dvd(g, T), use(hmin, r, andL(hr), conj(use(o9b(r), n), two(r, x1, u1, th))))
                            zero = lambda e0: exi(lambda t: EQ(t * g, T), q, trans(sym(PA3(q * g)), cong(lambda t: q * g + t, sym(e0)), hq))
                            return ore(em(EQ(r, Z)), zero, pos)
                        return exe(andR(hr), k)
                    return exe(use(D1(g, T), andL(hphi)), h)
                def eq_i(q, r, hq):
                    x1, u1 = S(q * (x * m1)), q * g + q * (m1 * u)
                    th = trans(ring(x1 * P, P + (q * m1) * (x * P)), cong(lambda t: t + (q * m1) * (x * P), sym(hq)),
                               cong(lambda t: (q * g + r) + (q * m1) * t, hu), cong(lambda t: (q * g + r) + (q * m1) * (u * t + g), em_),
                               ring((q * g + r) + (q * m1) * (u * S(m1) + g), u1 * S(m1) + r), cong(lambda t: u1 * t + r, sym(em_)))
                    return x1, u1, th
                def eq_ii(q, r, hq):
                    x2, u2 = q * (x * m1) + m, (q * (m1 * u) + P1) + q * g
                    th = trans(ring(x2 * P, (q * m1) * (x * P) + m * P), cong(lambda t: (q * m1) * (x * P) + m * t, eP),
                               cong(lambda t: (q * m1) * (x * P) + t, PA6(m, P1)), cong(lambda t: (q * m1) * (x * P) + (m * P1 + t), sym(hq)),
                               cong(lambda t: (q * m1) * t + (m * P1 + (q * g + r)), hu),
                               cong(lambda t: (q * m1) * (u * t + g) + (t * P1 + (q * g + r)), em_),
                               ring((q * m1) * (u * S(m1) + g) + (S(m1) * P1 + (q * g + r)), u2 * S(m1) + r),
                               cong(lambda t: u2 * t + r, sym(em_)))
                    return x2, u2, th
                g1 = use(hcp, g, divides(P, eq_i), divides(m, eq_ii))
                return two(ONE, x, u, rw(lambda t: EQ(x * P, u * m + t), g1, hu))
            return exe(mp(LNP(phi), start), lambda g, hg: exe(andR(andL(hg)), lambda x, hx: exe(hx, lambda u, hu: low(g, hg, x, u, hu))))
        return exe(use(o9a(P), h1), lambda P1, eP: exe(use(o9a(m), h2), lambda m1, em_: main(P1, eP, m1, em_)))
    return imps([Le(ONE, P), Le(ONE, m), Cp(P, m)], f)
Bez = lemma('Bez', 2, lambda P, m: IMP(Le(ONE, P), Le(ONE, m), Cp(P, m), EX(lambda x, u: EQ(x * P, u * m + ONE), 2)), _Bez)

# ================================================================ 3.8 Euclid 引理
def _Eu(z, x, y):
    def f(h1, h2, h3, h4):
        def g(a, u, hu):
            E = trans(sym(a11(a, x, y)), cong(lambda t: t * y, hu), ring((u * z + ONE) * y, (u * y) * z + y))
            return use(v4(z, (u * y) * z, y), v1c(z, u * y), rw(lambda t: Dvd(z, t), E, use(v2(z, x * y, a), h4)))
        return exe(use(Bez(x, z), h2, h1, use(cp_sym(z, x), h3)), lambda a, ha: exe(ha, lambda u, hu: g(a, u, hu)))
    return imps([Le(ONE, z), Le(ONE, x), Cp(z, x), Dvd(z, x * y)], f)
Eu = lemma('Eu', 3, lambda z, x, y: IMP(Le(ONE, z), Le(ONE, x), Cp(z, x), Dvd(z, x * y), Dvd(z, y)), _Eu)

# ================================================================ 3.9 模数两两互素
def _Cop(D, n, i, j):
    def f(h1, h2, h3, h4):
        def g(e, he):
            s = S(e)
            Eq = trans(cong(lambda t: mu(D, t), sym(he)), ring(mu(D, S(i) + e), mu(D, i) + s * D))
            def core(z, a, b):
                d1 = use(v4(z, mu(D, i), s * D), a, rw(lambda t: Dvd(z, t), Eq, b))
                d1 = rw(lambda t: Dvd(z, t), a9(s, D), d1)
                cpzD = alls(1, lambda w: imps([Dvd(w, z), Dvd(w, D)], lambda c, d: use(v5(w), use(
                    v4(w, S(i) * D, ONE), use(v2(w, D, S(i)), d),
                    rw(lambda t: Dvd(w, t), sym(a13(S(i) * D)), use(v3(w, z, mu(D, i)), c, a))))))
                z1 = use(v6(z, mu(D, i)), a, one_le_S(S(i) * D))
                zs = use(Eu(z, D, s), z1, h1, cpzD, d1)
                sj = exi(lambda t: EQ(s + t, j), i, trans(ring(s + i, S(i) + e), he))
                sD = use(h2, s, one_le_S(e), use(o2(s, j, n), sj, h4))
                return use(cpzD, z, v1b(z), use(v3(z, s, D), zs, sD))
            return alls(1, lambda z: imps([Dvd(z, mu(D, i)), Dvd(z, mu(D, j))], lambda a, b: core(z, a, b)))
        return exe(h3, g)
    return imps([Le(ONE, D), AllDvd(n, D), Lt(i, j), Le(j, n)], f)
Cop = lemma('Cop', 4, lambda D, n, i, j: IMP(Le(ONE, D), AllDvd(n, D), Lt(i, j), Le(j, n), Cp(mu(D, i), mu(D, j))), _Cop)

# ================================================================ 3.10 中国剩余定理的一步
def _CRT(P, m, r, c0):
    def f(h1, h2, h3):
        hm = use(o2(ONE, S(r), m), one_le_S(r), h3)
        def g(x, u, hu, r0, hr0, q, hq, e, he):
            t = x * (r + e)
            K = q + (r + e) * u
            E = trans(cong(lambda y: y + t * P, sym(hq)), ring((q * m + r0) + t * P, (q * m + r0) + (r + e) * (x * P)),
                      cong(lambda y: (q * m + r0) + (r + e) * y, hu),
                      ring((q * m + r0) + (r + e) * (u * m + ONE), (K * m + (r0 + e)) + r),
                      cong(lambda y: (K * m + y) + r, he), ring((K * m + m) + r, S(K) * m + r))
            return exi(lambda t: Rem(c0 + t * P, m, r), t, conj(h3, exi(lambda k: EQ(k * m + r, c0 + t * P), S(K), sym(E))))
        return exe(use(Bez(P, m), h1, hm, h2), lambda x, hx: exe(hx, lambda u, hu: exe(use(D1(m, c0), hm), lambda r0, hr0: exe(
            andR(hr0), lambda q, hq: exe(use(o4g(r0, m), andL(hr0)), lambda e, he: g(x, u, hu, r0, hr0, q, hq, e, he))))))
    return imps([Le(ONE, P), Cp(P, m), Lt(r, m)], f)
CRT = lemma('CRT', 4, lambda P, m, r, c0: IMP(Le(ONE, P), Cp(P, m), Lt(r, m), EX(lambda t: Rem(c0 + t * P, m, r))), _CRT)

# ================================================================ 3.11 β 延长引理
def SE_stmt(c, d, k, w):
    return EX(lambda c1, d1: AND(
        ALL(lambda i: IMP(Le(i, k), ALL(lambda v: IMP(Bt(c, d, i, v), Bt(c1, d1, i, v))))), Bt(c1, d1, S(k), w)), 2)
def _SE(c, d, k, w):
    val = lambda i, v: OR(AND(Le(i, k), Bt(c, d, i, v)), AND(EQ(i, S(k)), EQ(v, w)))
    # 第 1 步：val 在 i ≤ Sk 上是有界函数
    v_ex = alls(1, lambda i: imp(Le(i, S(k)), lambda h: ore(
        use(o4s(i, k), h),
        lambda l: exe(use(D1(mu(d, i), c), one_le_S(S(i) * d)), lambda v, hv: exi(lambda v: val(i, v), v, orL(conj(l, hv), AND(EQ(i, S(k)), EQ(v, w))))),
        lambda e: exi(lambda v: val(i, v), w, orR(AND(Le(i, k), Bt(c, d, i, w)), conj(e, refl(w)))))))
    def un(i, v, v1):
        G = EQ(v, v1)
        clash = lambda p, q: exfalso(G, use(o5a(k), rw(lambda t: Le(t, k), andL(q), andL(p))))
        return imps([val(i, v), val(i, v1)], lambda a, b: ore(
            a, lambda p: ore(b, lambda p1: use(D2(c, mu(d, i), v, v1), andR(p), andR(p1)), lambda q1: clash(p, q1)),
            lambda q: ore(b, lambda p1: clash(p1, q), lambda q1: trans(andR(q), sym(andR(q1))))))
    v_un = alls(3, un)
    v_bd = alls(2, lambda i, v: imp(val(i, v), lambda a: ore(
        a, lambda p: use(o2(v, c, c + w), use(D3(c, mu(d, i), v), andR(p)), le_add(c, w)),
        lambda q: exi(lambda t: EQ(v + t, c + w), c, trans(cong(lambda t: t + c, andR(q)), a3(w, c))))))
    # 第 2 步：取 D
    def with_D(D0, hD0):
        B = S(c + w)
        D = D0 * B
        Dj = alls(1, lambda j: imps([Le(ONE, j), Le(j, S(k))], lambda a, b: use(v2r(j, D0, B), use(andR(hD0), j, a, b))))
        BD = use(o8(B, D0), andL(hD0))
        D1_ = use(o2(ONE, B, D), one_le_S(c + w), BD)
        small = alls(2, lambda i, v: imp(Le(v, c + w), lambda h: use(o2(S(v), B, mu(D, i)), use(o3f(v, c + w), h), use(
            o2(B, D, mu(D, i)), BD, use(o2(D, S(i) * D, mu(D, i)), use(o8(D, S(i)), one_le_S(i)), le_S(S(i) * D))))))
        cop = alls(2, lambda i, l: imps([Lt(i, l), Le(l, S(k))], lambda a, b: use(Cop(D, S(k), i, l), D1_, Dj, a, b)))
        # 第 3 步：对 j 归纳
        def E1(j, C, P): return ALL(lambda i: IMP(Lt(i, j), AND(Dvd(mu(D, i), P), ALL(lambda v: IMP(val(i, v), Rem(C, mu(D, i), v))))))
        def E2(j, P): return ALL(lambda l: IMP(Le(j, l), Le(l, S(k)), Cp(P, mu(D, l))))
        def Inv(j, C, P): return AND(Le(ONE, P), E1(j, C, P), E2(j, P))
        def eps(j): return IMP(Le(j, S(S(k))), EX(lambda C, P: Inv(j, C, P), 2))
        def give(j, C, P, th): return exi(lambda C: EX(lambda P: Inv(j, C, P)), C, exi(lambda P: Inv(j, C, P), P, th))
        base = imp(Le(Z, S(S(k))), lambda _: give(Z, Z, ONE, conj(
            le_refl(ONE),
            alls(1, lambda i: imp(Lt(i, Z), lambda h: exfalso(AND(Dvd(mu(D, i), ONE), ALL(lambda v: IMP(val(i, v), Rem(Z, mu(D, i), v)))), use(o5b(i), h)))),
            alls(1, lambda l: imps([Le(Z, l), Le(l, S(k))], lambda _1, _2: alls(1, lambda z: imps(
                [Dvd(z, ONE), Dvd(z, mu(D, l))], lambda a, _3: use(v5(z), a))))))))
        def step(j, ih):
            def f(h):
                jk = use(o3b(j, S(k)), h)
                old = use(ih, use(o4g(j, S(S(k))), h))
                def g(C, P, hP, vj, hvj):
                    p1, e1, e2 = parts(hP, 3)
                    M = mu(D, j)
                    vlt = use(small, j, vj, use(v_bd, j, vj, hvj))
                    cpj = use(e2, j, le_refl(j), jk)
                    def k_(t, ht):
                        C1, P1 = C + t * P, P * M
                        n1 = use(o8b(P, M), p1, one_le_S(S(j) * D))
                        body = lambda i: AND(Dvd(mu(D, i), P1), ALL(lambda v: IMP(val(i, v), Rem(C1, mu(D, i), v))))
                        def lt_case(i, l):
                            o = use(e1, i, l)
                            return conj(use(v2r(mu(D, i), P, M), andL(o)), alls(1, lambda v: imp(val(i, v), lambda hv: use(
                                D4(C, mu(D, i), v, t * P), use(andR(o), v, hv), use(v2(mu(D, i), P, t), andL(o))))))
                        at_j = conj(v1c(M, P), alls(1, lambda v: imp(val(j, v), lambda hv: rw(
                            lambda x: Rem(C1, M, x), use(v_un, j, vj, v, hvj, hv), ht))))
                        nE1 = alls(1, lambda i: imp(Lt(i, S(j)), lambda hi: ore(
                            use(o4f(i, j), use(o3b(i, j), hi)), lambda l: lt_case(i, l), lambda e: rw(body, sym(e), at_j))))
                        def e2_core(l, a, b, z, zp, zl):
                            cpl = use(e2, l, use(o4g(j, l), a), b)
                            czP = alls(1, lambda y: imps([Dvd(y, z), Dvd(y, P)], lambda yz, yP: use(cpl, y, yP, use(v3(y, z, mu(D, l)), yz, zl))))
                            z1 = use(v6(z, P1), zp, n1)
                            return use(cop, j, l, a, b, z, use(Eu(z, P, M), z1, p1, czP, zp), zl)
                        nE2 = alls(1, lambda l: imps([Le(S(j), l), Le(l, S(k))], lambda a, b: alls(1, lambda z: imps(
                            [Dvd(z, P1), Dvd(z, mu(D, l))], lambda zp, zl: e2_core(l, a, b, z, zp, zl)))))
                        return give(S(j), C1, P1, conj(n1, nE1, nE2))
                    return exe(use(CRT(P, M, vj, C), p1, cpj, vlt), k_)
                return exe(old, lambda C, hC: exe(hC, lambda P, hP: exe(use(v_ex, j, jk), lambda vj, hvj: g(C, P, hP, vj, hvj))))
            return imp(Le(S(j), S(S(k))), f)
        # 第 4 步
        def last(C, P, hP):
            e1 = parts(hP, 3)[1]
            keep = alls(1, lambda i: imp(Le(i, k), lambda h: alls(1, lambda v: imp(Bt(c, d, i, v), lambda b: use(
                andR(use(e1, i, use(o3f(i, S(k)), use(o2(i, k, S(k)), h, le_S(k))))), v, orL(conj(h, b), AND(EQ(i, S(k)), EQ(v, w))))))))
            new = use(andR(use(e1, S(k), le_refl(S(S(k))))), w, orR(AND(Le(S(k), k), Bt(c, d, S(k), w)), conj(refl(S(k)), refl(w))))
            F = lambda c1, d1: AND(ALL(lambda i: IMP(Le(i, k), ALL(lambda v: IMP(Bt(c, d, i, v), Bt(c1, d1, i, v))))), Bt(c1, d1, S(k), w))
            return exi(lambda c1: EX(lambda d1: F(c1, d1)), C, exi(lambda d1: F(C, d1), D, conj(keep, new)))
        return exe(use(induct(eps, base, step), S(S(k)), le_refl(S(S(k)))), lambda C, hC: exe(hC, lambda P, hP: last(C, P, hP)))
    return exe(CM(S(k)), with_D)
SE = lemma('SE', 4, SE_stmt, _SE)

# ================================================================ 3.12 初值与延长（g0 是任意项，St 是任意公式）
def INI(g0, St):
    """⊢ Gr(0, g0)"""
    m = mu(g0, Z)
    b = conj(rw(lambda t: Le(S(g0), t), ring(S(g0), m), le_refl(S(g0))), exi(lambda q: EQ(q * m + g0, g0), Z, ring(Z * m + g0, g0)))
    T = lambda c, d, u: ALL(lambda w, w1: IMP(Bt(c, d, u, w), Bt(c, d, S(u), w1), St(u, w, w1)), 2)
    third = alls(1, lambda u: imp(Lt(u, Z), lambda h: exfalso(T(g0, g0, u), use(o5b(u), h))))
    F = lambda c, d: AND(Bt(c, d, Z, g0), Bt(c, d, Z, g0), ALL(lambda u: IMP(Lt(u, Z), T(c, d, u))))
    return exi(lambda c: EX(lambda d: F(c, d)), g0, exi(lambda d: F(g0, d), g0, conj(b, b, third)))
def EXT(g0, St, u, v, v1):
    """⊢ Gr(u,v) → St(u,v,v') → Gr(Su,v')"""
    def f(h, hst):
        def g(c, d, hd, c2, d2, h3):
            b0, bu, stp = parts(hd, 3)
            keep, new = andL(h3), andR(h3)
            def back(i, x, hi, hb):       # (†)：i ≤ u，Bt(c',d',i,x) 推出 Bt(c,d,i,x)
                return exe(use(D1(mu(d, i), c), one_le_S(S(i) * d)), lambda x0, hx0: rw(
                    lambda t: Bt(c, d, i, t), sym(use(D2(c2, mu(d2, i), x, x0), hb, use(keep, i, hi, x0, hx0))), hx0))
            def third(i, hi, x, x1, hx, hx1):
                iu = use(o3b(i, u), hi)
                bx = back(i, x, iu, hx)
                def eq_case(e):
                    ex_ = use(D2(c, mu(d, u), x, v), rw(lambda t: Bt(c, d, t, x), e, bx), bu)              # x = v
                    ex1 = use(D2(c2, mu(d2, S(u)), x1, v1), rw(lambda t: Bt(c2, d2, S(t), x1), e, hx1), new)  # x' = v'
                    r = rw(lambda t: St(t, v, v1), sym(e), hst)
                    r = rw(lambda t: St(i, t, v1), sym(ex_), r)
                    return rw(lambda t: St(i, x, t), sym(ex1), r)
                return ore(use(o4f(i, u), iu), lambda l: use(stp, i, l, x, x1, bx, back(S(i), x1, l, hx1)), eq_case)
            F = lambda c, d: AND(Bt(c, d, Z, g0), Bt(c, d, S(u), v1), ALL(lambda i: IMP(Lt(i, S(u)), ALL(lambda w, w1: IMP(
                Bt(c, d, i, w), Bt(c, d, S(i), w1), St(i, w, w1)), 2))))
            t3 = alls(1, lambda i: imp(Lt(i, S(u)), lambda hi: alls(2, lambda x, x1: imps(
                [Bt(c2, d2, i, x), Bt(c2, d2, S(i), x1)], lambda hx, hx1: third(i, hi, x, x1, hx, hx1)))))
            return exi(lambda c: EX(lambda d: F(c, d)), c2, exi(lambda d: F(c2, d), d2, conj(use(keep, Z, zero_le(u), g0, b0), new, t3)))
        return exe(h, lambda c, hc: exe(hc, lambda d, hd: exe(SE(c, d, u, v1), lambda c2, h2: exe(h2, lambda d2, h3: g(c, d, hd, c2, d2, h3)))))
    return imps([GrAr(g0, St, u, v), St(u, v, v1)], f)
_ini = lemma('INI', 1, lambda g: GrAr(g, StAny, Z, g), lambda g: INI(g, StAny))
_ext = lemma('EXT', 4, lambda g, u, v, v1: IMP(GrAr(g, StAny, u, v), StAny(u, v, v1), GrAr(g, StAny, S(u), v1)),
             lambda g, u, v, v1: EXT(g, StAny, u, v, v1))

# ================================================================ 3.13 配对单射
def _PairA(a, b, a1_, b1_):
    def f(h, l):
        def g(e, he):
            s = a + b
            rho = ((a + (b + b)) + ((s * e + s * e) + ((e + e) + e * e))) + a1_
            E = trans(cong(lambda t: t * t + a1_, sym(he)), ring((S(s) + e) * (S(s) + e) + a1_, pair(a, b) + S(rho)))
            return mp(PA1(rho), use(a5(pair(a, b), Z, S(rho)), trans(PA3(pair(a, b)), h, E)))
        return exe(l, g)
    return imps([EQ(pair(a, b), pair(a1_, b1_)), Lt(a + b, a1_ + b1_)], f)
PairA = lemma('Pair.a', 4, lambda a, b, c, d: IMP(EQ(pair(a, b), pair(c, d)), Lt(a + b, c + d), BOT), _PairA)
def _Pair(a, b, c, d):
    G = AND(EQ(a, c), EQ(b, d))
    def f(h):
        def same(e):
            e1 = use(a5((c + d) * (c + d), a, c), trans(cong(lambda t: t * t + a, sym(e)), h))
            return conj(e1, use(a5(c, b, d), trans(cong(lambda t: t + b, sym(e1)), e)))
        return ore(tri(a + b, c + d), lambda l: exfalso(G, use(PairA(a, b, c, d), h, l)), lambda o: ore(
            o, same, lambda l: exfalso(G, use(PairA(c, d, a, b), sym(h), l))))
    return imp(EQ(pair(a, b), pair(c, d)), f)
Pair = lemma('Pair', 4, lambda a, b, c, d: IMP(EQ(pair(a, b), pair(c, d)), AND(EQ(a, c), EQ(b, d))), _Pair)

if __name__ == '__main__':
    print('name            nodes  PA axioms used')
    for n, t in LEMMAS.items():
        assert is_PA_theorem(t), n
        print('%-14s %6d  %s' % (n, count(t), ' '.join(sorted(t.ax))))
    print('lemmas:', len(LEMMAS), ' semiring identities expanded:', RING[0])
    print('SE :', show(LEMMAS['SE'].concl)[:120], '...')
    # 反例试验：错误的步骤必须被拒绝
    x, y = mk('v', 'x'), mk('v', 'y')
    bad = [
        ('∀-intro over a variable of an open hypothesis', lambda: allI(x, hyp(EQ(x, Z)))),
        ('∃-elim with the witness in the conclusion', lambda: exE(exi(lambda t: EQ(t, Z), Z, refl(Z)), x, hyp(EQ(x, Z)))),
        ('induction with the variable free in a side hypothesis', lambda: ind(abstr(EQ(x, Z), x), x, refl(Z), rw(lambda t: EQ(S(x), t), hyp(EQ(S(x), Z)), refl(S(x))))),
        ('modus ponens with a wrong premise', lambda: mp(PA1(x), refl(x))),
        ('false semiring identity', lambda: ring((x + y) * (x + y), x * x + y * y)),
        ('(D2) with one bound dropped', lambda: lemma('bad', 3, lambda q, m, w: EQ(w, w + m), lambda q, m, w: refl(w))),
        ('theorem object built by hand', lambda: Thm(None, NOH, BOT, 'cheat')),
        ('induction on a formula with Lv0', lambda: ind(abstr(Nat(x), x), x, T2a0(), mp(T2aS(x), hyp(Nat(x))))),
    ]
    r = 0
    for name, f in bad:
        try:
            f(); print('NOT REJECTED:', name)
        except ProofError:
            r += 1
    print('negative tests: %d of %d rejected' % (r, len(bad)))
