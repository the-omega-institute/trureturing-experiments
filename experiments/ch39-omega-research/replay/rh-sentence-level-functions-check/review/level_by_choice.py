"""热点 1 的另一种证书：不添层变元，用选择定义的层函数。
记 P(D,N) := forall j a, exists b : Type<rk a + N>, Rep (D j) a b，L(D) := eps (fun N => P(D,N))，eps 是选择给出的那一个（没有时随便取一个数）。
把假设标成 forall j a, exists b : Type<rk a + L(D)>, Rep (D j) a b。L(D) 对全体 j 是同一个数，只写在级里，所以陈述只加了标注。
归纳步照原文造出见证 b x E(B j)，得到 P(D',N')，N' 写明；再插一步 eps_spec : P(D',N') -> P(D',L(D'))，然后用归纳假设。
插的这一步擦掉标注以后是 X -> X，不改变数学，但证明的文字多了一步，所以它不属于说明的命题 5.2 说的“只加标注”。

eps 与 eps_spec 写成局部假设；它们由 Classical.choice 推出（库里的 Classical.epsilon、epsilon_spec，源码 TestEnvelope.lean 50、53 行就用到），在解释里成立。
核对：
  甲  包络引理照抄 atlas（带层变元 s），归纳里的 v 换成 L(D)：通过；去掉插的那一步：拒绝。擦掉标注与插的那一步以后，与 atlas 逐字相同。
  乙  一个层变元也不用（包络引理的族标成有界族，级写 rk R）：通过。环写成裸类型与打包的结构各查一遍。
      这里把 R 先起名再用（多一个 beta 可约式），只是为了让检查器看出 E (R (some j)) 的级；按写出的规则，由 (T-≡) 与 (E-App) 不起名也推得出。
  丙  对照：L 按每个 j 分别取（没有公共的界）：拒绝；N' 里漏掉 rk R：拒绝。
  丁  两种写法的陈述互相推出：forall v D, P(D,v) -> Q  与  forall D, P(D,L(D)) -> Q。
  戊  照 atlas_full 写全（r 与 Cech 次数 m），连同下游三种用法：通过。每处造出相对仿射的地方都插一步。
骨架里“相对仿射”是当场展开的。源码的 IsRelAffine 是一条定义，要么在陈述里展开它，要么给定义添一个可擦去的层参数。
用法：python3 -B level_by_choice.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import hotspots as H                                             # noqa: E402
from hotspots import *                                           # noqa: E402,F401,F403

RESULTS.clear()


def base_decls(e, kit):
    OB = kit.ob
    LV(e)
    kit.declare(e)
    e.axiom('T', OB)
    e.axiom('PF', Ty(w(2)))
    e.axiom('Rep', arrow(C('PF'), OB, OB, PROP))
    e.axiom('cov', arrow(C('PF'), OB, C('PF')))
    e.axiom('covRep', pi('D', C('PF'), lambda D: pi('e', OB, lambda E: pi('a', OB, lambda a: pi('b', OB, lambda b: arrow(
        app(C('Rep'), D, a, b), app(C('Rep'), app(C('cov'), D, E), a, tensor(kit, b, E))))))))
    fam = lambda J: arrow(J, C('PF'))
    e.axiom('Q', pi('J', FIN, lambda J: arrow(NAT, fam(J), PROP)))
    Q = lambda J, n, D: app(C('Q'), J, n, D)
    e.axiom('Q0', pi('J', FIN, lambda J: pi('D', fam(J), lambda D: Q(J, zero, D))))
    e.axiom('Qstep', pi('J', FIN, lambda J: pi('n', NAT, lambda n: pi('D', fam(J), lambda D: pi("D'", fam(J), lambda D2: arrow(
        OB, Q(J, n, D2), Q(J, app(succ, n), D)))))))
    e.inductive(Ind('Option', [lambda ps: T], [], BIG, [Ctor('Option.none'), Ctor('Option.some', [lambda ps, ys: ps[0]])]))
    return fam, Q


def eps_decls(e, kit, fam, per_j=False):
    """eps、eps_spec、P、L。per_j：L 按每个 D j 分别取。"""
    OB = kit.ob
    e.axiom('eps', arrow(arrow(NAT, PROP), NAT))
    e.axiom('eps_spec', pi('p', arrow(NAT, PROP), lambda p: pi('N', NAT, lambda N: arrow(app(p, N), app(p, app(C('eps'), p))))))
    at = lambda X, N: pi('a', OB, lambda a: exq(kit.le(L(0, rk(a), N)), lambda b: app(C('Rep'), X, a, b)))
    P = lambda J, D: lam('N', NAT, lambda N: pi('j', J, lambda j: at(app(D, j), N)))
    if per_j:
        e.define('L1', arrow(C('PF'), NAT), lam('X', C('PF'), lambda X: app(C('eps'), lam('N', NAT, lambda N: at(X, N)))))
        return P, (lambda J, D: (lambda j: app(C('L1'), app(D, j)))), at
    e.define('L', pi('J', FIN, lambda J: arrow(fam(J), NAT)), lam('J', FIN, lambda J: lam('D', fam(J), lambda D: app(C('eps'), P(J, D)))))
    return P, (lambda J, D: (lambda j: app(C('L'), J, D))), at


def with_s(insert=True, kit=Bare):
    """甲：照抄 hotspots.atlas 的文字，v 换成 L(D)。包络引理仍用他的带层变元 s 的那一条。"""
    OB = kit.ob

    def build(e):
        fam, Q = base_decls(e, kit)
        P, Lv, at = eps_decls(e, kit, fam)
        EE, good = level_envelope(e, kit)
        sys_ = lambda J, D: pi('j', J, lambda j: at(app(D, j), Lv(J, D)(j)))

        def step(J, n, ih):
            def body(D, d):
                goal, Tt, v = Q(J, app(succ, n), D), C('T'), Lv(J, D)(None)
                G = kit.le(L(0, rk(Tt), v))
                Bj = lambda j: pick(G, lambda b: app(C('Rep'), app(D, j), Tt, b), app(d, j, Tt))
                B = lam('j', J, Bj)
                s = add(rk(J), add(rk(Tt), v))
                Ss = kit.le(L(1, s))
                Lc, I = colimit(kit, J, B), app(C('Option'), J)
                R = lam('o', I, lambda o: app(('rec', 'Option', T), J, lam('_', I, lambda _: Ss), Lc, B, o))
                N2 = add(v, add(s, num(3)))

                def use(E):
                    D2 = lam('j', J, lambda j: app(C('cov'), app(D, j), app(E, Bj(j))))

                    def d2(j, a):
                        W_, W2 = kit.le(L(0, rk(a), v)), kit.le(L(0, rk(a), N2))
                        rep = lambda b: app(C('Rep'), app(D, j), a, b)
                        rep2 = lambda b: app(C('Rep'), app(C('cov'), app(D, j), app(E, Bj(j))), a, b)
                        return exists_elim(W_, rep, exq(W2, rep2), lambda b, hb: exists_intro(
                            W2, rep2, tensor(kit, b, app(E, Bj(j))), app(C('covRep'), app(D, j), app(E, Bj(j)), a, b, hb)), app(d, j, a))
                    h2 = lam('j', J, lambda j: lam('a', OB, lambda a: d2(j, a)))
                    if insert:
                        h2 = app(C('eps_spec'), P(J, D2), N2, h2)
                    return app(C('Qstep'), J, n, D, D2, app(E, Lc), app(ih, D2, h2))
                return exists_elim(EE(s, I, R), good(s, I, R), goal, lambda E, _h: use(E), app(lapp(True, C('envelope'), s), I, R))
            return lam('D', fam(J), lambda D: lam('d', sys_(J, D), lambda d: body(D, d)))
        mot = lambda J: (lambda n: pi('D', fam(J), lambda D: arrow(sys_(J, D), Q(J, n, D))))
        z = lambda J: lam('D', fam(J), lambda D: lam('_', sys_(J, D), lambda _: app(C('Q0'), J, D)))
        e.define('of_atlas', pi('J', FIN, lambda J: pi('n', NAT, mot(J))), lam('J', FIN, lambda J: rec_prop(mot(J), z(J), lambda n, ih: step(J, n, ih))))
        # 丁：两种写法互相推出
        both_ = lambda J, n, D, N, X: arrow(app(P(J, D), N), Q(J, n, D))
        var = lambda J, n: pi('v', NAT, lambda v: pi('D', fam(J), lambda D: arrow(app(P(J, D), v), Q(J, n, D))))
        cho = lambda J, n: pi('D', fam(J), lambda D: arrow(sys_(J, D), Q(J, n, D)))
        e.define('var_to_choice', pi('J', FIN, lambda J: pi('n', NAT, lambda n: arrow(var(J, n), cho(J, n)))), lam('J', FIN, lambda J: lam(
            'n', NAT, lambda n: lam('H', var(J, n), lambda h: lam('D', fam(J), lambda D: lam('d', sys_(J, D), lambda d: app(h, Lv(J, D)(None), D, d)))))))
        e.define('choice_to_var', pi('J', FIN, lambda J: pi('n', NAT, lambda n: arrow(cho(J, n), var(J, n)))), lam('J', FIN, lambda J: lam(
            'n', NAT, lambda n: lam('H', cho(J, n), lambda h: lam('v', NAT, lambda v: lam('D', fam(J), lambda D: lam(
                'd', app(P(J, D), v), lambda d: app(h, D, app(C('eps_spec'), P(J, D), v, d)))))))))
    return build


def no_var(kit=Bare, insert=True, per_j=False, enough=True):
    """乙：一个层变元也不用。包络引理的族标成有界族，E : Type<rk R> -> Type<max(rk I + 1, rk R + 2)>；R 先起名再用（let），使 E (R (some j)) 的级看得出来。"""
    OB = kit.ob

    def build(e):
        fam, Q = base_decls(e, kit)
        P, Lv, at = eps_decls(e, kit, fam, per_j)
        up = 3 if kit is not Bare else 2
        EE, good = envelope(e, BF(kit), lambda v, I, R: kit.le(rkL(R)), lambda v, I, R: kit.le(lmax(rkL(I, 1), rkL(R, 2))), False, kit)
        sys_ = lambda J, D: pi('j', J, lambda j: at(app(D, j), Lv(J, D)(j)))

        def step(J, n, ih):
            def body(D, d):
                goal, Tt, v = Q(J, app(succ, n), D), C('T'), Lv(J, D)
                G = lambda j: kit.le(L(0, rk(Tt), v(j)))
                Bj = lambda j: pick(G(j), lambda b: app(C('Rep'), app(D, j), Tt, b), app(d, j, Tt))
                I = app(C('Option'), J)
                some, none = (lambda j: app(C('Option.some'), J, j)), app(C('Option.none'), J)
                Ss = OB if per_j else kit.le(L(1, add(add(rk(J), rk(Tt)), v(None))))
                R0 = lam('o', I, lambda o: app(('rec', 'Option', T), J, lam('_', I, lambda _: Ss), colimit(
                    kit, J, lam('j', J, Bj)), lam('j', J, Bj), o))
                fam_t = BF(kit)(None, I)

                def named(R):
                    N2 = (lambda j: add(v(j), add(rk(I), add(rk(R), num(2))))) if enough else (lambda j: add(v(j), add(rk(I), num(2))))

                    def use(E):
                        Ej = lambda j: app(E, app(R, some(j)))
                        D2 = lam('j', J, lambda j: app(C('cov'), app(D, j), Ej(j)))

                        def d2(j, a):
                            W_, W2 = kit.le(L(0, rk(a), v(j))), kit.le(L(0, rk(a), N2(j)))
                            rep = lambda b: app(C('Rep'), app(D, j), a, b)
                            rep2 = lambda b: app(C('Rep'), app(C('cov'), app(D, j), Ej(j)), a, b)
                            return exists_elim(W_, rep, exq(W2, rep2), lambda b, hb: exists_intro(
                                W2, rep2, tensor(kit, b, Ej(j)), app(C('covRep'), app(D, j), Ej(j), a, b, hb)), app(d, j, a))
                        h2 = lam('j', J, lambda j: lam('a', OB, lambda a: d2(j, a)))
                        if per_j:
                            h2 = lam('j', J, lambda j: app(C('eps_spec'), lam('N', NAT, lambda N: at(app(D2, j), N)), N2(j), app(h2, j)))
                        elif insert:
                            h2 = app(C('eps_spec'), P(J, D2), N2(None), h2)
                        return app(C('Qstep'), J, n, D, D2, app(E, app(R, none)), app(ih, D2, h2))
                    return exists_elim(EE(None, I, R), good(None, I, R), goal, lambda E, _h: use(E), app(C('envelope'), I, R))
                return app(lam('R', fam_t, named), R0)
            return lam('D', fam(J), lambda D: lam('d', sys_(J, D), lambda d: body(D, d)))
        mot = lambda J: (lambda n: pi('D', fam(J), lambda D: arrow(sys_(J, D), Q(J, n, D))))
        z = lambda J: lam('D', fam(J), lambda D: lam('_', sys_(J, D), lambda _: app(C('Q0'), J, D)))
        e.define('of_atlas', pi('J', FIN, lambda J: pi('n', NAT, mot(J))), lam('J', FIN, lambda J: rec_prop(mot(J), z(J), lambda n, ih: step(J, n, ih))))
    return build


def full(kit=Bare, insert=True, times=True, users=False):
    """戊：照 hotspots.atlas_full 写全（q 的可表示性 r，Cech 次数 m），一个层变元也不用。
    r 的代价 u 换成 Lq := eps (fun N => affq N)，它只依赖 q；v 换成 L(D)；第 m 次用归纳假设以前各插一步。
    包络引理的族标成有界族。users：下游的三种用法。"""
    OB = kit.ob
    O = lambda *xs: L(0, *xs)
    F = lambda *forms: kit.le(lmax(*forms))
    mul = lambda u, m: natrec(ONE_, lambda _: NAT, zero, lambda _n, ih: add(ih, u), m)
    c = lambda f, *xs: app(C(f), *xs)
    fam = lambda J: arrow(J, C('PF'))
    at = lambda D, N: pi('a', OB, lambda a: exq(F(O(rk(a), N)), lambda b: c('Rep', D, a, b)))
    affq = lambda u: pi('a', OB, lambda a: exq(F(O(rk(a), u)), lambda x: c('RepQ', a, x)))
    zT = lambda u, e, m, b: F(O(rk(b), mul(u, m)), O(rk(e), mul(u, m)))

    def build(e):
        LV(e)
        kit.declare(e)
        PF = C('PF')
        e.axiom('T', OB)
        e.axiom('PF', Ty(w(2)))
        e.axiom('Rep', arrow(PF, OB, OB, PROP))
        e.axiom('RepQ', arrow(OB, OB, PROP))
        e.axiom('RepP', arrow(PF, OB, OB, OB, PROP))
        e.axiom('RepC', arrow(PF, OB, NAT, OB, OB, PROP))
        e.axiom('cov', arrow(PF, OB, NAT, PF))
        DE = lambda f: pi('D', PF, lambda D: pi('e', OB, lambda E: f(D, E)))
        ob = lambda f: pi('b', OB, f)
        e.axiom('pRep', DE(lambda D, E: ob(lambda b: ob(lambda x: arrow(c('RepQ', b, x), c('RepP', D, E, b, tensor(kit, x, E)))))))
        e.axiom('cech0', DE(lambda D, E: ob(lambda b: c('RepC', D, E, zero, b, b))))
        e.axiom('cechS', DE(lambda D, E: pi('m', NAT, lambda m: ob(lambda b: ob(lambda y: ob(lambda z: arrow(
            c('RepP', D, E, b, y), c('RepC', D, E, m, y, z), c('RepC', D, E, app(succ, m), b, z))))))))
        e.axiom('covRep', DE(lambda D, E: pi('m', NAT, lambda m: ob(lambda a: ob(lambda b: ob(lambda y: ob(lambda z: arrow(
            c('Rep', D, a, b), c('RepP', D, E, b, y), c('RepC', D, E, m, y, z), c('Rep', c('cov', D, E, m), a, z)))))))))
        e.axiom('Q', pi('J', FIN, lambda J: arrow(NAT, fam(J), PROP)))
        Q = lambda J, n, D: c('Q', J, n, D)
        e.axiom('Q0', pi('J', FIN, lambda J: pi('D', fam(J), lambda D: Q(J, zero, D))))
        e.axiom('Qstep', pi('J', FIN, lambda J: pi('n', NAT, lambda n: pi('D', fam(J), lambda D: pi("D'", arrow(NAT, fam(J)), lambda D2: arrow(
            OB, pi('m', NAT, lambda m: Q(J, n, app(D2, m))), Q(J, app(succ, n), D)))))))
        e.inductive(Ind('Option', [lambda ps: T], [], BIG, [Ctor('Option.none'), Ctor('Option.some', [lambda ps, ys: ps[0]])]))
        P, Lv, _ = eps_decls(e, kit, fam)
        Pq = lam('N', NAT, affq)
        e.define('Lq', NAT, c('eps', Pq))
        u = C('Lq')
        EE, good = envelope(e, BF(kit), lambda v, I, R: kit.le(rkL(R)), lambda v, I, R: kit.le(lmax(rkL(I, 1), rkL(R, 2))), False, kit)
        sys_ = lambda J, D: pi('j', J, lambda j: at(app(D, j), Lv(J, D)(j)))

        def through(r, D, E, b, goal, k):
            return exists_elim(F(O(rk(b), u)), lambda x: c('RepQ', b, x), goal, lambda x, hx: k(
                tensor(kit, x, E), c('pRep', D, E, b, x, hx)), app(r, b))

        def proj_step(r, D, E, m, ih):
            def body(b):
                W_, p_ = zT(u, E, app(succ, m), b), lambda z: c('RepC', D, E, app(succ, m), b, z)
                return through(r, D, E, b, exq(W_, p_), lambda y, hy: exists_elim(
                    zT(u, E, m, y), lambda z: c('RepC', D, E, m, y, z), exq(W_, p_), lambda z, hz: exists_intro(
                        W_, p_, z, c('cechS', D, E, m, b, y, z, hy, hz)), app(ih, y)))
            return lam('b', OB, body)
        pm = lambda D, E: (lambda m: pi('b', OB, lambda b: exq(zT(u, E, m, b), lambda z: c('RepC', D, E, m, b, z))))
        e.define('proj', arrow(affq(u), DE(lambda D, E: pi('m', NAT, pm(D, E)))), lam('r', affq(u), lambda r: lam('D', PF, lambda D: lam(
            'e', OB, lambda E: rec_prop(pm(D, E), lam('b', OB, lambda b: exists_intro(zT(u, E, zero, b), lambda z: c('RepC', D, E, zero, b, z), b, c(
                'cech0', D, E, b))), lambda m, ih: proj_step(r, D, E, m, ih))))))

        def step(r, J, n, ih):
            def body(D, d):
                goal, Tt, v = Q(J, app(succ, n), D), C('T'), Lv(J, D)(None)
                G = F(O(rk(Tt), v))
                Bj = lambda j: pick(G, lambda b: c('Rep', app(D, j), Tt, b), app(d, j, Tt))
                I = app(C('Option'), J)
                some, none = (lambda j: app(C('Option.some'), J, j)), app(C('Option.none'), J)
                Ss = kit.le(L(1, add(add(rk(J), rk(Tt)), v)))
                R0 = lam('o', I, lambda o: app(('rec', 'Option', T), J, lam('_', I, lambda _: Ss), colimit(kit, J, lam('j', J, Bj)), lam('j', J, Bj), o))

                def named(R):
                    s = add(rk(I), add(rk(R), num(2)))

                    def use(E):
                        Ej = lambda j: app(E, app(R, some(j)))
                        D2 = lambda m: lam('j', J, lambda j: c('cov', app(D, j), Ej(j), m))
                        N2 = lambda m: add(add(v, add(u, mul(u, m)) if times else u), s)

                        def wit(m, j, a):
                            Dj, E1 = app(D, j), Ej(j)
                            W_, p_ = F(O(rk(a), N2(m))), lambda z: c('Rep', c('cov', Dj, E1, m), a, z)
                            return exists_elim(F(O(rk(a), v)), lambda b: c('Rep', Dj, a, b), exq(W_, p_), lambda b, hb: through(
                                r, Dj, E1, b, exq(W_, p_), lambda y, hy: exists_elim(
                                    zT(u, E1, m, y), lambda z: c('RepC', Dj, E1, m, y, z), exq(W_, p_), lambda z, hz: exists_intro(
                                        W_, p_, z, c('covRep', Dj, E1, m, a, b, y, z, hb, hy, hz)), app(C('proj'), r, Dj, E1, m, y))), app(d, j, a))

                        def ihm(m):
                            h2 = lam('j', J, lambda j: lam('a', OB, lambda a: wit(m, j, a)))
                            return app(ih, D2(m), c('eps_spec', P(J, D2(m)), N2(m), h2) if insert else h2)
                        return c('Qstep', J, n, D, lam('m', NAT, D2), app(E, app(R, none)), lam('m', NAT, ihm))
                    return exists_elim(EE(None, I, R), good(None, I, R), goal, lambda E, _h: use(E), app(C('envelope'), I, R))
                return app(lam('R', BF(kit)(None, I), named), R0)
            return lam('D', fam(J), lambda D: lam('d', sys_(J, D), lambda d: body(D, d)))
        mot = lambda J: (lambda n: pi('D', fam(J), lambda D: arrow(sys_(J, D), Q(J, n, D))))
        z0 = lambda J: lam('D', fam(J), lambda D: lam('_', sys_(J, D), lambda _: c('Q0', J, D)))
        e.define('of_atlas', arrow(affq(u), pi('J', FIN, lambda J: pi('n', NAT, mot(J)))), lam('r', affq(u), lambda r: lam(
            'J', FIN, lambda J: rec_prop(mot(J), z0(J), lambda n, ih: step(r, J, n, ih)))))
        if users:
            V = arrow(NAT, PF)
            # 71-77：一族子函子，见证的代价是同一个常数 1；插一步换成 L
            h1 = lambda V_: pi('i', NAT, lambda i: at(app(V_, i), num(1)))
            pick_D = lambda J, V_, dd: lam('j', J, lambda j: app(V_, app(dd, j)))

            def anti(r, V_, ht, J, dd, n):
                D = pick_D(J, V_, dd)
                bound = lam('j', J, lambda j: app(ht, app(dd, j)))
                return app(C('of_atlas'), r, J, n, D, c('eps_spec', P(J, D), num(1), bound))
            tail_ = lambda V_: pi('J', FIN, lambda J: pi('dd', arrow(J, NAT), lambda dd: pi('n', NAT, lambda n: Q(J, n, pick_D(J, V_, dd)))))
            prf = lambda r, V_, ht: lam('J', FIN, lambda J: lam('dd', arrow(J, NAT), lambda dd: lam('n', NAT, lambda n: anti(r, V_, ht, J, dd, n))))
            e.define('antitone', arrow(affq(u), pi('V', V, lambda V_: arrow(h1(V_), tail_(V_)))), lam('r', affq(u), lambda r: lam(
                'V', V, lambda V_: lam('ht', h1(V_), lambda ht: prf(r, V_, ht)))))
            # 63-64：与相对仿射的 q 复合，代价 Lq + L(D)，再插一步
            e.axiom('push', arrow(PF, PF))
            e.axiom('pushRep', pi('D', PF, lambda D: pi('a', OB, lambda a: pi('x', OB, lambda x: pi('b', OB, lambda b: arrow(
                c('RepQ', a, x), c('Rep', D, x, b), c('Rep', c('push', D), a, b)))))))
            pD = lambda J, D: lam('j', J, lambda j: c('push', app(D, j)))

            def comp(J, D, r, d):
                N, v = add(u, Lv(J, D)(None)), Lv(J, D)(None)

                def one(j, a):
                    W_, p_ = F(O(rk(a), N)), lambda b: c('Rep', c('push', app(D, j)), a, b)
                    return exists_elim(F(O(rk(a), u)), lambda x: c('RepQ', a, x), exq(W_, p_), lambda x, hx: exists_elim(
                        F(O(rk(x), v)), lambda b: c('Rep', app(D, j), x, b), exq(W_, p_), lambda b, hb: exists_intro(
                            W_, p_, b, c('pushRep', app(D, j), a, x, b, hx, hb)), app(d, j, x)), app(r, a))
                return c('eps_spec', P(J, pD(J, D)), N, lam('j', J, lambda j: lam('a', OB, lambda a: one(j, a))))
            e.define('comp', pi('J', FIN, lambda J: pi('D', fam(J), lambda D: arrow(affq(u), sys_(J, D), sys_(J, pD(J, D))))), lam(
                'J', FIN, lambda J: lam('D', fam(J), lambda D: lam('r', affq(u), lambda r: lam('d', sys_(J, D), lambda d: comp(J, D, r, d))))))
            # ValuativeDensity 559-572：一族见证的乘积回到站点，公共的界就是 L(D)
            e.define('affine_cover', pi('V', V, lambda V_: arrow(sys_(NAT, V_), OB)), lam('V', V, lambda V_: lam('r', sys_(NAT, V_), lambda r: pi_ring(
                kit, 'i', NAT, lambda i: pick(F(O(rk(C('T')), Lv(NAT, V_)(None))), lambda b: c('Rep', app(V_, i), C('T'), b), app(r, i, C('T')))))))
    return build


def drop_inserted(t):
    """把 eps_spec p N h 换成 h。"""
    k = t[0]
    if k == 'App':
        h, a = spine(t)
        if h == C('eps_spec') and len(a) == 3:
            return drop_inserted(a[2])
        return ('App', drop_inserted(t[1]), drop_inserted(t[2]))
    if k in ('Pi', 'Lam'):
        return (k, t[1], drop_inserted(t[2]), drop_inserted(t[3]))
    if k == 'Res':
        return ('Res', drop_inserted(t[1]), t[2])
    return t


def text(build, names):
    e = vbase()
    build(e)
    return {x: (H.erase(drop_inserted(e.types[x])), H.erase(drop_inserted(e.defs[x])) if x in e.defs else None) for x in names}


print('---- 甲：照抄 atlas，v 换成选择定义的 L(D) ----')
case('L(D) 当级，归纳步插一步 P(D\',N\') -> P(D\',L(D\'))', with_s(), True)
case('    去掉插的那一步（证明文字不变）', with_s(insert=False), False)
names = ['T', 'PF', 'Rep', 'cov', 'covRep', 'Q', 'Q0', 'Qstep', 'envelope', 'of_atlas']
a, b = text(with_s(), names), text(atlas(), names)
same = [x for x in names if a[x] == b[x]]
RESULTS.append(same == names)
print('%s  擦掉标注与插的那一步以后，与 atlas（添层变元的版本）逐字相同的声明：%d / %d' % ('ok  ' if same == names else 'FAIL', len(same), len(names)))
print('---- 乙：一个层变元也不用 ----')
case('环写成裸类型', no_var(), True)
case('    去掉插的那一步', no_var(insert=False), False)
case('环写成打包的结构', no_var(Alg), True)
case('    去掉插的那一步', no_var(Alg, insert=False), False)
st = text(no_var(), ['of_atlas'])['of_atlas'][0] == b['of_atlas'][0]
RESULTS.append(st)
print('%s  of_atlas 的陈述擦掉标注以后与 atlas 逐字相同：%s' % ('ok  ' if st else 'FAIL', st))
print('---- 丙：对照 ----')
case('L 按每个 j 分别取：见证各自有界，没有公共的界', no_var(per_j=True), False)
case("N' 里漏掉 rk R", no_var(enough=False), False)
print('---- 丁：见甲里的 var_to_choice、choice_to_var，两条都在通过的环境里 ----')
print('---- 戊：照 atlas_full 写全（r 与 Cech 次数 m），一个层变元也不用 ----')
case('环写成裸类型，连同下游三种用法', full(users=True), True)
case('    去掉插的那几步', full(insert=False), False)
case('    漏掉 m 倍的 Lq', full(times=False), False)
case('环写成打包的结构，连同下游三种用法', full(Alg, users=True), True)
case('    去掉插的那几步', full(Alg, insert=False), False)
names2 = ['T', 'PF', 'Rep', 'RepQ', 'RepP', 'RepC', 'cov', 'pRep', 'cech0', 'cechS', 'covRep', 'Q', 'Q0', 'Qstep', 'proj', 'of_atlas']
a2, b2 = text(full(), names2), text(atlas_full(True), names2)
same2 = [x for x in names2 if a2[x][0] == b2[x][0]]
RESULTS.append(same2 == names2)
print('%s  擦掉标注以后，陈述与 atlas_full 逐字相同的声明：%d / %d' % ('ok  ' if same2 == names2 else 'FAIL', len(same2), len(names2)))
finish('项核对')
