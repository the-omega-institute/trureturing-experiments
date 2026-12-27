"""末步：塔一侧的同样四条归约（层 0 的对象就是数，层 1 的对象就是 Nat 上的稳定谓词）。"""
from axioms import *
NP = arr(Nat, Prop)
def STN(P_): return pi(Nat, lambda k: arr(nn(P_(k)), P_(k)))
sc1 = ascribe(hp1, Sc(one))
def onD(P_): return lam(D, lambda a: P_(toNat(a)))
def stD(P_, hs): return lamN(D, lambda a: SD(a), lambda a, s: nn(P_(toNat(a))), lambda a, s, h: hs(toNat(a), h))
def rpD(P_): return lamN(D, D, lambda a, b: SD(a), lambda a, b, s: SD(b), lambda a, b, s, s2: eqv(a, b), lambda a, b, s, s2, e: P_(toNat(a)), lambda a, b, s, s2, e, h: tr(toNat_cong(a, b, e), lambda n: P_(n), h))
setD = Def('setD', lam(NP, lambda P_: compD(one, sc1, onD(P_))))
setD_SD = ThmN('setD_SD', NP, lambda P_: STN(P_), lambda P_, hs: SD(setD(P_)), lambda P_, hs: compD_SD(one, sc1, onD(P_), stD(P_, hs), rpD(P_)))
P_eq = ThmN('P_eq', Nat, Nat, lambda m, n: Iff(eqv(natD(m), natD(n)), eq(m, n)), lambda m, n: iffI(eqv(natD(m), natD(n)), eq(m, n), lambda h: toNat_cong(natD(m), natD(n), h), lambda h: natI(natD(m), natD(n), h)))
P_mem = ThmN('P_mem', NP, Nat, lambda P_, k: Iff(mem(natD(k), setD(P_)), P_(k)), lambda P_, k: iffI(mem(natD(k), setD(P_)), P_(k), lambda h: pr2(pr2(mp(compD_mem(one, sc1, onD(P_), natD(k)), h))),
    lambda h: mpr(compD_mem(one, sc1, onD(P_), natD(k)), conj(ascribe(sym(N3c), eq(f1(natD(k)), pd(one))), conj(triv, ascribe(h, onD(P_)(natD(k))))))))
P_num = ThmN('P_num', PD, lambda A_: Iff(fan(lambda x: A_(x)), pi(Nat, lambda n: A_(natD(n)))), lambda A_: iffI(fan(lambda x: A_(x)), pi(Nat, lambda n: A_(natD(n))),
    lambda h: lam(Nat, lambda n: h(natD(n), triv, natI1(natD(n), rfl(Z)))), lambda h: lamN(D, lambda x: SD(x), lambda x, s: natP(x), lambda x, s, hn: tr(nat_norm(x, pr2(hn)), lambda w: A_(w), h(toNat(x))))))
def _Pset(B_, hi):
    l = fa(lambda X: arr(Lv(X, oneD), B_(X))); r = pi(NP, lambda P_: arr(STN(P_), B_(setD(P_))))
    f = lambda h: lamN(NP, lambda P_: STN(P_), lambda P_, hs: h(setD(P_), setD_SD(P_, hs), lvI(setD(P_), oneD, rfl(Z), rfl(one))))
    def g(h):
        def body(X, sX, hX):
            P_ = lam(Nat, lambda k: mem(natD(k), X)); hs = lam(Nat, lambda k: lam(nn(mem(natD(k), X)), lambda n: mem_stab(natD(k), X, triv, sX, n))); Y = setD(P_); sY = setD_SD(P_, hs)
            def both(z, sz):                     # z ∈ setD P ↔ z ∈ X
                a, b = mem(z, Y), mem(z, X); cm = compD_mem(one, sc1, onD(P_), z)
                nz = lambda e: tr(nat_norm(z, trans(e, N3c)), lambda w: Iff(mem(natD(toNat(z)), X), mem(w, X)), iff_rfl(mem(natD(toNat(z)), X)))
                def fw(m): c = mp(cm, m); return mp(nz(pr1(c)), ascribe(pr2(pr2(c)), mem(natD(toNat(z)), X)))
                def bw(m): return memE(ascribe(m, MEM(z, X)), a, lambda hp, e, _: (lambda e1: mpr(cm, conj(e1, conj(sz, ascribe(mpr(nz(e1), m), onD(P_)(z))))))(trans(e, cong(lambda p: pd(p), pr2(hX)))))
                return conj(lam(a, fw), lam(b, bw))
            e = T6(oneD, triv, Y, sY, X, sX, conj(mpr(R3s(oneD), sc1), conj(lvI(Y, oneD, rfl(Z), rfl(one)), conj(hX, lamN(D, lambda z: SD(z), both)))))
            return hi(Y, X, sY, sX, e, h(P_, hs))
        return lamN(D, lambda X: SD(X), lambda X, s: Lv(X, oneD), body)
    return iffI(l, r, f, g)
P_set = ThmN('P_set', PD, REP, lambda B_, hi: Iff(fa(lambda X: arr(Lv(X, oneD), B_(X))), pi(NP, lambda P_: arr(STN(P_), B_(setD(P_))))), _Pset)
