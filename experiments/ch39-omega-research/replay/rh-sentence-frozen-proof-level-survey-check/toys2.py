"""补充的骨架：上一位读者的三处改法按原文写成项；TestOver 的覆盖实例；库的一般余极限与有限乘积；
逐个数字展开次数。检查器与约定同 toys.py。只用标准库。
"""
import toys_core as K
from toys_core import *    # noqa: F401,F403

case = K.case


# ---------- 热点 1 的另外几种写法 ----------
def bounded_family(e, name, conclusion_only):
    """引理的结论直接带上界：forall J U C, exists U' C', True。证明里 E 是写明的。"""
    fam = lambda J, X: arrow(J, X, PROP)
    out = lambda J: (lambda X2: ex(fam(J, X2), lam("C'", fam(J, X2), lambda P2: TRUE)))

    def proof(J, X, P):
        Bj = lambda j: sub_t(X, lambda x: app(P, j, x))
        f = lambda j: env_set(Bj)(J, Bj(j))
        X2 = sigma(J, f)
        P2 = lam('j', J, lambda j: lam('x', X2, lambda x: eq(J, fst_sigma(J, f, x), j)))
        return exists_intro(Tc, out(J), X2, exists_intro(fam(J, X2), lambda _: TRUE, P2, TT))
    e.define(name, pi('J', Tj, lambda J: pi('U', Tc, lambda X: pi('C', fam(J, X), lambda P: ex(Tc, lam("U'", Tc, out(J)))))),
             lam('J', Tj, lambda J: lam('U', Tc, lambda X: lam('C', fam(J, X), lambda P: proof(J, X, P)))))
    return fam, out


def hot1_with_bound_in_lemma(e):
    fam, out = bounded_family(e, 'envelope', True)
    Q = e.axiom('Q', arrow(NAT, pi('J', Tj, lambda J: pi('U', Tc, lambda X: arrow(fam(J, X), PROP)))))
    e.axiom('Q0', pi('J', Tj, lambda J: pi('U', Tc, lambda X: pi('C', fam(J, X), lambda P: app(Q, zero, J, X, P)))))
    e.axiom('Qstep', pi('n', NAT, lambda n: pi('J', Tj, lambda J: pi('U', Tc, lambda X: pi('C', fam(J, X), lambda P: pi(
        "U'", Tc, lambda X2: pi("C'", fam(J, X2), lambda P2: arrow(
            Tc, app(Q, n, J, X2, P2), app(Q, app(succ, n), J, X, P)))))))))
    place_product(e)

    def step(n, ih):
        def body(J, X, P):
            S = sigma(J, lambda j: sub_t(X, lambda x: app(P, j, x)))
            L = app(C('Quot'), S, lam('x', S, lambda x: lam('y', S, lambda y: TRUE)))
            goal = app(Q, app(succ, n), J, X, P)
            return exists_elim(Tc, out(J), goal, lambda X2, h: exists_elim(
                fam(J, X2), lambda _: TRUE, goal, lambda P2, _h: app(C('Qstep'), n, J, X, P, X2, P2, L, app(ih, J, X2, P2)), h),
                app(C('envelope'), J, X, P))
        return lam('J', Tj, lambda J: lam('U', Tc, lambda X: lam('C', fam(J, X), lambda P: body(J, X, P))))
    motive = lambda n: pi('J', Tj, lambda J: pi('U', Tc, lambda X: pi('C', fam(J, X), lambda P: app(Q, n, J, X, P))))
    e.define('of_atlas', pi('n', NAT, motive), rec_prop(motive, C('Q0'), step))


print('== 热点 1 的补充 ==')
case('改法 A，引理的结论直接给出新的公共载体', hot1_with_bound_in_lemma, True, {'c': OMEGA})


def unrolled(steps):
    """次数是写出的数字：每一步用自己的级 c0、c1、……。"""
    def build(e):
        lv = lambda i: Ty('c%d' % i)
        fam = lambda i, J: arrow(J, lv(i))
        for i in range(steps + 1):
            e.axiom('Q%d' % i, pi('J', Tj, lambda J, i=i: arrow(fam(i, J), PROP)))
        e.axiom('Z', pi('J', Tj, lambda J: pi('B', fam(0, J), lambda B: app(C('Q0'), J, B))))
        prev = 'Z'
        for i in range(1, steps + 1):
            e.axiom('S%d' % i, pi('J', Tj, lambda J, i=i: pi('B', fam(i, J), lambda B: pi("B'", fam(i - 1, J), lambda B2: arrow(
                lv(i), app(C('Q%d' % (i - 1)), J, B2), app(C('Q%d' % i), J, B))))))
            E = lambda J, B, S: env_set(lambda o: app(B, o))(J, S)

            def body(J, B, i=i, prev=prev):
                B2 = lam('j', J, lambda j: E(J, B, app(B, j)))
                return app(C('S%d' % i), J, B, B2, colim(J, B), app(C(prev), J, B2))
            e.define('P%d' % i, pi('J', Tj, lambda J, i=i: pi('B', fam(i, J), lambda B: app(C('Q%d' % i), J, B))),
                     lam('J', Tj, lambda J, i=i: lam('B', fam(i, J), lambda B: body(J, B))))
            prev = 'P%d' % i
    return build


case('照原样，但次数是数字 1、2、3，逐个展开', unrolled(3), True)

# ---------- 库的一般余极限、有限乘积 ----------


def general_colimit(bounded, power=True):
    def build(e):
        if bounded:
            fam = lambda J, X: arrow(J, X, PROP)
            e.define('hasColimit', pi('J', Tj, lambda J: pi('U', Tc, lambda X: arrow(fam(J, X), Tc))), lam(
                'J', Tj, lambda J: lam('U', Tc, lambda X: lam('C', fam(J, X), lambda P: colim(J, lam(
                    'j', J, lambda j: sub_t(X, lambda x: app(P, j, x))))))))
        else:
            e.define('hasColimit', pi('J', Tj, lambda J: arrow(arrow(J, Tc), Tc)),
                     lam('J', Tj, lambda J: lam('B', arrow(J, Tc), lambda B: colim(J, B))))
        if power:
            place_product(e)
    return build


print('\n== 库的一般余极限与有限乘积 ==')
case('只有一般的小余极限', general_colimit(False, power=False), True)
case('一般的小余极限，加上赋值环的乘积', general_colimit(False), False, reason=CYC)
case('有界族的余极限，加上赋值环的乘积', general_colimit(True), True, {'c': OMEGA})
B2 = C('Bool')
two = arrow(B2, Tc)


def finite_product(rewrite):
    def build(e):
        val = (lambda B: prod(app(B, C('Bool.true')), app(B, C('Bool.false')))) if rewrite else (lambda B: pi('b', B2, lambda b: app(B, b)))
        e.define('product', arrow(two, Tc), lam('B', two, val))
        place_product(e)
    return build


case('两个环的乘积写成 forall b : Bool（不用 (X3)），加上赋值环的乘积', finite_product(False), False, reason=CYC)
case('两个环的乘积写成有序对，加上赋值环的乘积', finite_product(True), True, {'c': OMEGA})

# ---------- TestOver 的覆盖实例 ----------
Tg = Ty('g')
ONE = C('Unit')


def testover(kind):
    """forall B : Type g, exists c : Type g, B -> Nonempty c；c 是 E B，再对次数归纳。"""
    def build(e):
        p = lambda B: (lambda c: arrow(B, app(C('Nonempty'), c)))
        goal = lambda B: ex(Tg, lam('c', Tg, p(B)))
        if kind == 'family':                       # 引理对任意一族环陈述，用在只有一个成员的族上
            A, good = envelope_lemma(e)
            val = lambda B: exists_elim(A, good, goal(B), lambda E, h: exists_intro(Tg, p(B), app(E, B), app(h, B)),
                                        app(C('envelope'), ONE, lam('o', ONE, lambda o: B)))
        else:
            if kind == 'single':
                R = lambda B: (lambda o: B)
                I = ONE
            else:                                  # 把引理展开，但族仍是按下标分情形的 ![B]
                R = lambda B: (lambda o: app(('rec', 'Bool', T), lam('_', B2, lambda _: Tg), B, B, o))
                I = B2
            E = lambda B: env_set(R(B))(I, B)
            e.axiom('mem', pi('B', Tg, lambda B: arrow(B, app(C('Nonempty'), E(B)))))
            val = lambda B: exists_intro(Tg, p(B), E(B), app(C('mem'), B))
        e.define('cover', pi('B', Tg, goal), lam('B', Tg, val))
    return build


print('\n== TestOver 的覆盖实例（LerayHirschBasis:93-97）==')
case('照原样：用对任意一族环陈述的引理', testover('family'), False, reason=CYC)
case('把引理展开，族仍按下标分情形（不用 (X3)）', testover('cases'), False, reason=CYC)
case('改成只有一个环的引理', testover('single'), True, {'g': OMEGA})

# ---------- 热点 2：上一位读者的写法 ----------


def hot2_cut(e):
    """先把链上每个 B_t 切小成 F(a) 的商，再取乘积。归纳照旧。"""
    rel = lambda a: arrow(a, a, PROP)
    some = lambda a: (lambda B: app(C('Nonempty'), arrow(a, B)))
    F = lambda a: app(C('List'), app(C('Sum'), a, prod(a, a)))
    quo = lambda a, I: app(C('Quot'), F(a), lam('x', F(a), lambda x: lam('y', F(a), lambda y: arrow(app(I, x), app(I, y)))))
    good = lambda a: (lambda I: some(a)(quo(a, I)))
    PF = lambda a: arrow(F(a), PROP)
    e.axiom('cut', pi('a', Ta, lambda a: pi('B', Tf, lambda B: arrow(some(a)(B), ex(PF(a), lam('I', PF(a), good(a)))))))
    e.axiom('toBound', pi('a', Ta, lambda a: pi('B', Tf, lambda B: some(a)(B))))
    hyp = lambda a, k: pi('s', rel(a), lambda s: arrow(app(k, s), ex(Tf, lam('B', Tf, some(a)))))

    def bound(a, k, h):
        t = sub_t(rel(a), lambda s: app(k, s))
        pl = lam('s', rel(a), lambda s: app(k, s))

        def val(x):
            return app(('rec', 'Subtype', T), rel(a), pl, lam('_', t, lambda _: rel(a)),
                       lam('s', rel(a), lambda s: lam('m', app(k, s), lambda m: s)), x)

        def prf(x):
            return app(('rec', 'Subtype', PROP), rel(a), pl, lam('y', t, lambda y: app(k, val(y))),
                       lam('s', rel(a), lambda s: lam('m', app(k, s), lambda m: m)), x)
        cutq = lambda x: exists_elim(Tf, some(a), ex(PF(a), lam('I', PF(a), good(a))), lambda B, hB: app(C('cut'), a, B, hB),
                                     app(h, val(x), prf(x)))
        return pi('t', t, lambda x: quo(a, pick_type(PF(a), good(a), cutq(x))))
    lem = pi('a', Ta, lambda a: pi('k', arrow(rel(a), PROP), lambda k: arrow(hyp(a, k), ex(Tf, lam('B', Tf, some(a))))))
    e.define('chain_bound', lem, lam('a', Ta, lambda a: lam('k', arrow(rel(a), PROP), lambda k: lam(
        'h', hyp(a, k), lambda h: exists_intro(Tf, some(a), bound(a, k, h), app(C('toBound'), a, bound(a, k, h)))))))
    G = e.axiom('G', arrow(NAT, Ta, PROP))
    e.axiom('G0', pi('a', Ta, lambda a: app(G, zero, a)))
    e.axiom('Gstep', pi('n', NAT, lambda n: pi('a', Ta, lambda a: arrow(
        pi('B', Tf, lambda B: arrow(some(a)(B), app(G, n, B))), app(G, app(succ, n), a)))))
    motive = lambda n: pi('a', Ta, lambda a: app(G, n, a))
    e.define('isCover', pi('n', NAT, motive), rec_prop(motive, C('G0'), lambda n, ih: lam('a', Ta, lambda a: app(
        C('Gstep'), n, a, lam('B', Tf, lambda B: lam('_', some(a)(B), lambda _: app(ih, B)))))))


print('\n== 热点 2、3：上一位读者的改法 ==')
case('热点 2：先切小成固定环的商，再取乘积', hot2_cut, True, {'e': OMEGA, 'f': OMEGA})


def hot3_quotients(e):
    """测试环的字段换成一个环 R 与一族理想 I i，胞腔是 R / I i。"""
    Ti, Tw, Tr3, Tb = Ty('i'), Ty('w'), Ty('g'), Ty('b')
    S = C('Test')
    fields = [lambda ps, ys: Ti, lambda ps, ys: Tw, lambda ps, ys: arrow(ys[0], ys[1], PROP)]
    e.inductive(Ind('Test', [], [], Ty('t'), [Ctor('Test.mk', fields)]))
    types = {0: lambda x: Ti, 1: lambda x: Tw, 2: lambda x: arrow(proj(x, 0), proj(x, 1), PROP)}

    def proj(c, k):
        def minor(ys, fs):
            return ys[k] if not fs else lam('y', fs[0]([], ys), lambda y: minor(ys + [y], fs[1:]))
        return app(('rec', 'Test', T), lam('x', S, types[k]), minor([], fields), c)
    quo = lambda B, q: app(C('Quot'), B, lam('x', B, lambda x: lam('y', B, lambda y: arrow(app(q, x), app(q, y)))))
    Ring = e.define('Ring', arrow(S, Tr3), lam('c', S, lambda c: pi(
        'i', proj(c, 0), lambda i: quo(proj(c, 1), app(proj(c, 2), i)))))
    good = lambda B: (lambda c: app(C('Nonempty'), arrow(B, app(Ring, c))))
    e.axiom('coverGood', pi('B', Tb, lambda B: pi('c', S, lambda c: good(B)(c))))
    cover = lambda B: app(C('Test.mk'), pow_(B), B, lam('q', pow_(B), lambda q: q))
    e.define('exists_cover', pi('B', Tb, lambda B: ex(S, lam('c', S, good(B)))),
             lam('B', Tb, lambda B: exists_intro(S, good(B), cover(B), app(C('coverGood'), B, cover(B)))))
    e.define('same', arrow(Tb, Tr3), lam('B', Tb, lambda B: B))
    H = e.axiom('H', arrow(NAT, Tb, PROP))
    e.axiom('H0', pi('B', Tb, lambda B: app(H, zero, B)))
    e.axiom('Hstep', pi('n', NAT, lambda n: pi('B', Tb, lambda B: pi('D', Tb, lambda D: arrow(
        app(H, n, D), app(H, app(succ, n), B))))))
    motive = lambda n: pi('B', Tb, lambda B: app(H, n, B))

    def step(n, ih):
        def body(B):
            def use(c, _h):
                L = app(C('List'), app(Ring, c))
                D = app(C('Quot'), L, lam('x', L, lambda x: lam('y', L, lambda y: TRUE)))
                return app(C('Hstep'), n, B, D, app(ih, D))
            return exists_elim(S, good(B), app(H, app(succ, n), B), use, app(C('exists_cover'), B))
        return lam('B', Tb, body)
    e.define('devissage', pi('n', NAT, motive), rec_prop(motive, C('H0'), step))


case('热点 3：胞腔是一个环对一族理想的商', hot3_quotients, True, {'w': OMEGA, 'g': OMEGA, 'b': OMEGA})

# ---------- 通用的结构实例 ----------


def generic_instance(bounded):
    """结构类 Mag 只声明一次；Pi 的实例对任意族陈述；站点对象是 (X, Mag X)；覆盖取幂再取乘积，对次数归纳。"""
    def build(e):
        Tk, Tm, Tu, Tv = Ty('k'), Ty('m'), Ty('u'), Ty('v')
        Mag = e.inductive(Ind('Mag', [lambda ps: Tk], [], Tm, [Ctor('Mag.mk', [lambda ps, ys: arrow(ps[0], ps[0], ps[0])])]))
        op = lambda X, m: app(('rec', 'Mag', T), X, lam('_', app(Mag, X), lambda _: arrow(X, X, X)),
                              lam('f', arrow(X, X, X), lambda f: f), m)
        fam = lambda I: arrow(I, Tv)
        e.define('Pi.mag', pi('I', Tu, lambda I: pi('f', fam(I), lambda f: arrow(
            pi('i', I, lambda i: app(Mag, app(f, i))), app(Mag, pi('i', I, lambda i: app(f, i)))))),
            lam('I', Tu, lambda I: lam('f', fam(I), lambda f: lam('m', pi('i', I, lambda i: app(Mag, app(f, i))), lambda m: app(
                C('Mag.mk'), pi('i', I, lambda i: app(f, i)), lam('x', pi('i', I, lambda i: app(f, i)), lambda x: lam(
                    'y', pi('i', I, lambda i: app(f, i)), lambda y: lam('i', I, lambda i: app(
                        op(app(f, i), app(m, i)), app(x, i), app(y, i)))))))))
        )
        H = e.axiom('H', arrow(NAT, pi('X', Tc, lambda X: arrow(app(Mag, X), PROP))))
        e.axiom('H0', pi('X', Tc, lambda X: pi('m', app(Mag, X), lambda m: app(H, zero, X, m))))
        e.axiom('Hstep', pi('n', NAT, lambda n: pi('X', Tc, lambda X: pi('m', app(Mag, X), lambda m: pi(
            'Y', Tc, lambda Y: pi('l', app(Mag, Y), lambda l: arrow(app(H, n, Y, l), app(H, app(succ, n), X, m))))))))
        motive = lambda n: pi('X', Tc, lambda X: pi('m', app(Mag, X), lambda m: app(H, n, X, m)))

        def step(n, ih):
            def body(X, m):
                I = pow_(X)
                f = lam('q', I, lambda q: X)
                Y = pi('q', I, lambda q: X)
                inst = app(C('Pi.mag'), I, f, lam('q', I, lambda q: m))
                return app(C('Hstep'), n, X, m, Y, inst, app(ih, Y, inst))
            return lam('X', Tc, lambda X: lam('m', app(Mag, X), lambda m: body(X, m)))
        e.define('descent', pi('n', NAT, motive), rec_prop(motive, C('H0'), step))
    return build


print('\n== 库里对任意族陈述的结构实例，用在站点的级 w 上 ==')
case('类的副本统一标在高处，实例照用', generic_instance(True), True, {'c': OMEGA})

n = K.RESULTS.count(False)
print('\n%d 例，%d 例与预期不符' % (len(K.RESULTS), n))
print('RESULT: ' + ('FAILED' if n else 'as stated'))
raise SystemExit(1 if n else 0)
