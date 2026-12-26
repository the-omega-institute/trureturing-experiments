"""Rψ 的 L0 定义（照 rh-sentence-zero-axiom-interpretation.md 第 9.1 节）与布尔函数的引理。"""
from arith import *

NB = arr(Nat, Bool)
cndN = Def('r_cnd', lamN(Bool, Nat, Nat, lambda b, x, y: boolrec(lambda _: Nat, y, x, b)))
andb = Def('r_band', lamN(Bool, Bool, lambda x, y: boolrec(lambda _: Bool, ff, y, x)))
orb = Def('r_bor', lamN(Bool, Bool, lambda x, y: boolrec(lambda _: Bool, y, tt, x)))
isZ = Def('r_isZero', lam(Nat, lambda n: natrec(lambda _: Bool, tt, lambda k, _: ff, n)))
eqn = Def('r_eqb', lam(Nat, lambda a: natrec(lambda _: NB, lam(Nat, lambda b: natrec(lambda _: Bool, tt, lambda k, _: ff, b)), lambda a, i: lam(Nat, lambda b: natrec(lambda _: Bool, ff, lambda k, _: i(k), b)), a)))
leb = Def('r_leb', lam(Nat, lambda a: natrec(lambda _: NB, lam(Nat, lambda b: tt), lambda a, i: lam(Nat, lambda b: natrec(lambda _: Bool, ff, lambda k, _: i(k), b)), a)))
anyU = Def('r_any', lamN(NB, Nat, lambda Q, n: natrec(lambda _: Bool, Q(Z), lambda k, i: orb(i, Q(su(k))), n)))
allU = Def('r_all', lamN(NB, Nat, lambda Q, n: natrec(lambda _: Bool, Q(Z), lambda k, i: andb(i, Q(su(k))), n)))
dvdb = Def('r_dvdb', lamN(Nat, Nat, lambda j, l: anyU(lam(Nat, lambda q: eqn(mu(q, j), l)), l)))
pw = Def('r_pw', lamN(Nat, Nat, lambda a, k: natrec(lambda _: Nat, one, lambda k, i: mu(i, a), k)))
fact = Def('r_fact', lam(Nat, lambda k: natrec(lambda _: Nat, one, lambda k, i: mu(i, su(k)), k)))
rhsA = Def('r_rhsA', lamN(Nat, Nat, lambda e, k: natrec(lambda _: Nat, one, lambda k, i: ad(mu(su(k), i), pw(e, su(k))), k)))
isq = Def('r_isq', lam(Nat, lambda k: natrec(lambda _: Nat, Z, lambda k, i: cndN(leb(mu(su(i), su(i)), su(k)), su(i), i), k)))
bl = Def('r_bl', lam(Nat, lambda k: natrec(lambda _: Nat, Z, lambda k, i: cndN(leb(pw(two, i), su(k)), su(i), i), k)))
cmb = Def('r_cmb', lamN(Nat, Nat, lambda m, l: allU(lam(Nat, lambda j: orb(isZ(j), dvdb(j, l))), m)))
def body_(m, f, r): return lam(Nat, lambda l: andb(leb(one, l), andb(cmb(m, l), leb(mu(f, l), r))))
def core_(m, e): return anyU(body_(m, fact(ad(e, e)), rhsA(e, ad(e, e))), rhsA(e, ad(e, e)))
core = Def('r_core', lam(Nat, lambda m: core_(m, ad(m, mu(isq(m), mu(bl(m), bl(m)))))))
Rpsi = Def('Rpsi', lam(Nat, lambda n: natrec(lambda _: Bool, tt, lambda m, _: core(su(m)), n)))
# --- 引理 ---
def it(b): return eq(b, tt)
ff_tt = lambda h, g: bot(tf(sym(h)), g)          # false = true 矛盾
andI = ThmN('r_andI', Bool, Bool, lambda x, y: it(x), lambda x, y, h: it(y), lambda x, y, h, k: it(andb(x, y)), lambda x, y, h, k: tr(sym(h), lambda w: it(andb(w, y)), k))
orI1 = ThmN('r_orI1', Bool, Bool, lambda x, y: it(x), lambda x, y, h: it(orb(x, y)), lambda x, y, h: tr(sym(h), lambda w: it(orb(w, y)), rfl(tt)))
orI2 = ThmN('r_orI2', Bool, Bool, lambda x, y: it(y), lambda x, y, h: it(orb(x, y)), lambda x, y, h: boolrec(lambda x: it(orb(x, y)), h, rfl(tt), x))
lebF = ThmN('r_S1f', Nat, lambda a: pi(Nat, lambda b: arr(it(leb(a, b)), LE(a, b))), lambda a: natrec(lambda a: pi(Nat, lambda b: arr(it(leb(a, b)), LE(a, b))),
    lam(Nat, lambda b: lam(it(leb(Z, b)), lambda _: leI(Z, b, b, n2(b)))), lambda a, i: lam(Nat, lambda b: natrec(lambda b: arr(it(leb(su(a), b)), LE(su(a), b)),
        lam(it(leb(su(a), Z)), lambda h: ff_tt(ascribe(h, eq(ff, tt)), LE(su(a), Z))), lambda k, _: lam(it(leb(su(a), su(k))), lambda h: lss(a, k, i(k, ascribe(h, it(leb(a, k)))))), b)), a))
lebB = ThmN('r_S1b', Nat, lambda a: pi(Nat, lambda b: arr(LE(a, b), it(leb(a, b)))), lambda a: natrec(lambda a: pi(Nat, lambda b: arr(LE(a, b), it(leb(a, b)))),
    lam(Nat, lambda b: lam(LE(Z, b), lambda _: rfl(tt))), lambda a, i: lam(Nat, lambda b: natrec(lambda b: arr(LE(su(a), b), it(leb(su(a), b))),
        lam(LE(su(a), Z), lambda h: bot(succ_ne_zero(a, o5(su(a), h)), it(leb(su(a), Z)))), lambda k, _: lam(LE(su(a), su(k)), lambda h: ascribe(i(k, lss2(a, k, h)), it(leb(su(a), su(k))))), b)), a))
eqnR = ThmN('r_S2', Nat, lambda a: it(eqn(a, a)), lambda a: natrec(lambda a: it(eqn(a, a)), rfl(tt), lambda a, i: ascribe(i, it(eqn(su(a), su(a)))), a))
def _s3(Q, l, q, n):
    M = lambda n: arr(LE(l, n), it(anyU(Q, n)))
    def st(k, i): return lam(LE(l, su(k)), lambda h: orE(o4(l, k, h), it(anyU(Q, su(k))), lambda h2: orI1(anyU(Q, k), Q(su(k)), i(h2)), lambda e: orI2(anyU(Q, k), Q(su(k)), tr(e, lambda w: it(Q(w)), q))))
    return natrec(M, lam(LE(l, Z), lambda h: ascribe(tr(o5(l, h), lambda w: it(Q(w)), q), it(anyU(Q, Z)))), st, n)
anyI = ThmN('r_S3b', NB, Nat, lambda Q, l: it(Q(l)), Nat, lambda Q, l, q, n: arr(LE(l, n), it(anyU(Q, n))), _s3)
def _s4(Q, n):
    M = lambda n: arr(pi(Nat, lambda j: arr(LE(j, n), it(Q(j)))), it(allU(Q, n)))
    def st(k, i): return lam(pi(Nat, lambda j: arr(LE(j, su(k)), it(Q(j)))), lambda h: andI(allU(Q, k), Q(su(k)), i(lam(Nat, lambda j: lam(LE(j, k), lambda hj: h(j, lsr(j, k, hj))))), h(su(k), lrf(su(k)))))
    return natrec(M, lam(pi(Nat, lambda j: arr(LE(j, Z), it(Q(j)))), lambda h: ascribe(h(Z, lrf(Z)), it(allU(Q, Z)))), st, n)
allI = ThmN('r_S4b', NB, Nat, lambda Q, n: arr(pi(Nat, lambda j: arr(LE(j, n), it(Q(j)))), it(allU(Q, n))), _s4)
def _s5(j, l, q, h, e):
    Q = lam(Nat, lambda q: eqn(mu(q, j), l))
    return ascribe(anyI(Q, q, ascribe(tr(e, lambda w: it(eqn(mu(q, j), w)), eqnR(mu(q, j))), it(Q(q))), l, tr(e, lambda w: LE(q, w), o10b(j, q, h))), it(dvdb(j, l)))
dvdI = ThmN('r_S5b', Nat, Nat, Nat, lambda j, l, q: LE(one, j), lambda j, l, q, h: eq(mu(q, j), l), lambda j, l, q, h, e: it(dvdb(j, l)), _s5)
fact1 = ThmN('r_S6', Nat, lambda n: LE(one, fact(n)), lambda n: natrec(lambda n: LE(one, fact(n)), lrf(one), lambda k, i:
    ascribe(ltr(one, fact(k), ad(mu(fact(k), k), fact(k)), i, tr(n4(fact(k), mu(fact(k), k)), lambda w: LE(fact(k), w), lad(fact(k), mu(fact(k), k)))), LE(one, fact(su(k)))), n))
# --- 由各部分的值得到 core m = true ---
def _co(m, l, h1, h2, h3):
    e = ad(m, mu(isq(m), mu(bl(m), bl(m)))); f, r = fact(ad(e, e)), rhsA(e, ad(e, e)); B = body_(m, f, r)
    hl = ltr(l, mu(f, l), r, o10a(f, l, fact1(ad(e, e))), lebF(mu(f, l), r, h3))
    return ascribe(anyI(B, l, ascribe(andI(leb(one, l), andb(cmb(m, l), leb(mu(f, l), r)), h1, andI(cmb(m, l), leb(mu(f, l), r), h2, h3)), it(B(l))), r, hl), it(core(m)))
def _E(m): return ad(m, mu(isq(m), mu(bl(m), bl(m))))
coreI = ThmN('r_coreI', Nat, Nat, lambda m, l: it(leb(one, l)), lambda m, l, h: it(cmb(m, l)), lambda m, l, h, k: it(leb(mu(fact(ad(_E(m), _E(m))), l), rhsA(_E(m), ad(_E(m), _E(m))))), lambda m, l, *r: it(core(m)), _co)
def numeral(k): return Z if k == 0 else su(numeral(k - 1))
if __name__ == '__main__':                       # 用检查器的归约算小值，与直接的整数计算对照
    import sys
    from math import isqrt, factorial
    def val_(t):
        n = 0; t = whnf(t)
        while spine(t)[0].a == 'succ': n += 1; t = whnf(spine(t)[1][0])
        return n
    yes = lambda t: whnf(t) is tt; n_ = numeral; bad, cnt = [], 0
    def same(name, a, b):
        global cnt
        cnt += 1
        if a != b: bad.append((name, a, b))
    for k in range(12): same('isqrt %d' % k, val_(isq(n_(k))), isqrt(k)); same('bitlen %d' % k, val_(bl(n_(k))), k.bit_length())
    for e in range(3):
        for n in range(4): same('rhsA %d %d' % (e, n), val_(rhsA(n_(e), n_(n))), sum(e ** j * factorial(n) // factorial(j) for j in range(n + 1)))
    for a in range(5):
        for b in range(5): same('leb %d %d' % (a, b), yes(leb(n_(a), n_(b))), a <= b); same('eqb %d %d' % (a, b), yes(eqn(n_(a), n_(b))), a == b)
    for j in range(1, 5):
        for l in range(9): same('dvdb %d %d' % (j, l), yes(dvdb(n_(j), n_(l))), l % j == 0)
    same('Rpsi 0', yes(Rpsi(Z)), True); same('core 0', yes(core(Z)), True)
    print('小值核对', cnt, '个，不符', len(bad), bad[:5]); print('RESULT: FAILED' if bad else 'RESULT: as stated'); sys.exit(1 if bad else 0)
