"""三处热点的骨架写成项，交给判据附带的玩具检查器（../rh-sentence-lean-fragment-criterion-check/ 里归档的那一份）。
只用标准库。环结构、上同调、可表示性都换成局部假设；保留的只有类型层：哪个量词量在哪个 Type 上，
哪个类型由哪些类型造出，归纳假设用在什么对象上。通过与拒绝只说明这些骨架，不是对真实源码的检查。
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'rh-sentence-lean-fragment-criterion-check'))
sys.setrecursionlimit(6000)
from lib import *          # noqa: E402,F401,F403

RESULTS = []
TRUE, TT = C('True'), C('True.intro')


def case(name, build, expect, grades=None, reason=None):
    e, assign, why = base(), None, ''
    try:
        build(e)
        assign, why = solve(e)
    except Reject as r:
        why = str(r)
    ok = (assign is not None) is expect
    if assign is not None:
        shown = ', '.join('%s=%s' % (k, show_grade(v)) for k, v in sorted(assign.items()))
        ok = ok and all(assign.get(k, (0, 1)) == v for k, v in (grades or {}).items())
    else:
        shown = why.split('\n')[0]
        ok = ok and (reason is None or reason in why)
    RESULTS.append(ok)
    print('%s  %-62s %s' % ('ok  ' if ok else 'FAIL', name, '通过' if assign is not None else '拒绝'))
    print('        ' + shown[:210])


# ---------- 小工具 ----------
def exists_elim(A, p, goal, body, h):
    """h : exists x:A, p x；goal 是命题；body(x, hx) : goal。"""
    pl = lam('x', A, p)
    return app(('rec', 'Exists', PROP), A, pl, lam('_', ex(A, pl), lambda _: goal),
               lam('x', A, lambda x: lam('hx', app(pl, x), lambda hx: body(x, hx))), h)


def exists_intro(A, p, x, h):
    return app(C('Exists.intro'), A, lam('x', A, p), x, h)


def sub_t(A, p):
    return app(C('Subtype'), A, lam('x', A, p))


def fst_sigma(A, f, x):
    B = lam('x', A, f)
    return app(('rec', 'Sigma', T), A, B, lam('_', app(C('Sigma'), A, B), lambda _: A),
               lam('a', A, lambda a: lam('b', app(B, a), lambda b: a)), x)


def pick_type(G, p, h):
    """由 h : exists X : G, p X 用选择取出 X : G（G 是某个 Type<g>）。"""
    pl = lam('X', G, p)
    S = app(C('Subtype'), G, pl)
    ne = app(('rec', 'Exists', PROP), G, pl, lam('_', ex(G, pl), lambda _: app(C('Nonempty'), S)),
             lam('X', G, lambda X: lam('hX', app(pl, X), lambda hX: app(
                 C('Nonempty.intro'), S, app(C('Subtype.mk'), G, pl, X, hX)))), h)
    return app(('rec', 'Subtype', T), G, pl, lam('_', S, lambda _: G),
               lam('X', G, lambda X: lam('hX', app(pl, X), lambda hX: X)), app(C('choice'), S, ne))


def rec_prop(motive, z, s):
    """forall n, motive n；s(n, ih)。"""
    return lam('n', NAT, lambda n: natrec(PROP, motive, z, s, n))


CYC = '正圈'
Tc, Tj, Tr, Ts, Te = Ty('c'), Ty('j'), Ty('r'), Ty('s'), Ty('e')

# ====================== 热点 1 ======================


def env_set(R):
    """E S := Pi (o : I) (q : R o -> Prop) (f : S -> R o), R o。多项式环与它的商省去：它们只会让层数更高。"""
    return lambda I, S: pi('o', I, lambda o: arrow(pow_(R(o)), arrow(S, R(o)), R(o)))


def envelope_lemma(e):
    """forall (I : Type j) (R : I -> Type r), exists E : Type s -> Type e, forall S, S -> Nonempty (E S)。"""
    A = arrow(Ts, Te)

    def good(E):
        return pi('S', Ts, lambda S: arrow(S, app(C('Nonempty'), app(E, S))))

    def proof(I, R):
        E = lam('S', Ts, lambda S: env_set(lambda o: app(R, o))(I, S))
        h = lam('S', Ts, lambda S: lam('x', S, lambda x: app(C('Nonempty.intro'), app(E, S), lam(
            'o', I, lambda o: lam('q', pow_(app(R, o)), lambda q: lam('f', arrow(S, app(R, o)), lambda f: app(f, x)))))))
        return exists_intro(A, good, E, h)
    e.define('envelope', pi('I', Tj, lambda I: pi('R', arrow(I, Tr), lambda R: ex(A, lam('E', A, good)))),
             lam('I', Tj, lambda I: lam('R', arrow(I, Tr), lambda R: proof(I, R))))
    return A, good


def colim(J, B):
    S = sigma(J, lambda j: app(B, j))
    return app(C('Quot'), S, lam('x', S, lambda x: lam('y', S, lambda y: TRUE)))


def hot1(with_env=True, with_colim=True):
    """forall n J (B : J -> Type c), Q n J B。归纳步：把 B 换成 j |-> E (B j)，并在站点里用 colimit B。"""
    def build(e):
        fam = lambda J: arrow(J, Tc)
        Q = e.axiom('Q', arrow(NAT, pi('J', Tj, lambda J: arrow(fam(J), PROP))))
        e.axiom('Q0', pi('J', Tj, lambda J: pi('B', fam(J), lambda B: app(Q, zero, J, B))))
        # 归纳步的数学内容：给出站点里的 L 与新的族 B'，n 处的结论推出 n+1 处的结论
        e.axiom('Qstep', pi('n', NAT, lambda n: pi('J', Tj, lambda J: pi('B', fam(J), lambda B: pi(
            "B'", fam(J), lambda B2: arrow(Tc, app(Q, n, J, B2), app(Q, app(succ, n), J, B)))))))
        if with_env:
            A, good = envelope_lemma(e)

        def step(n, ih):
            def body(J, B):
                L = colim(J, B) if with_colim else NAT
                goal = app(Q, app(succ, n), J, B)
                if not with_env:
                    return app(C('Qstep'), n, J, B, B, L, app(ih, J, B))
                return exists_elim(A, good, goal, lambda E, _h: app(
                    C('Qstep'), n, J, B, lam('j', J, lambda j: app(E, app(B, j))), L,
                    app(ih, J, lam('j', J, lambda j: app(E, app(B, j))))), app(C('envelope'), J, B))
            return lam('J', Tj, lambda J: lam('B', fam(J), lambda B: body(J, B)))
        motive = lambda n: pi('J', Tj, lambda J: pi('B', fam(J), lambda B: app(Q, n, J, B)))
        e.define('of_atlas', pi('n', NAT, motive), rec_prop(motive, C('Q0'), step))
    return build


print('== 热点 1 的骨架 ==')
case('只看包络引理', lambda e: envelope_lemma(e) and None, True)
case('照原样：E 与 colimit 都用', hot1(), False, reason=CYC)
case('只留 E，不用 colimit', hot1(with_colim=False), False, reason=CYC)
case('只留 colimit，不用 E', hot1(with_env=False), True)


def place_product(e):
    """另一处独立的要求：对站点里的每个 T，Pi (q : T -> Prop), T/q 也在站点里（ValuativeDensity:80）。"""
    e.define('placeProd', arrow(Tc, Tc), lam('T', Tc, lambda X: pi('q', pow_(X), lambda q: app(
        C('Quot'), X, lam('x', X, lambda x: lam('y', X, lambda y: arrow(app(q, x), app(q, y))))))))


def both(e):
    hot1(with_env=False)(e)
    place_product(e)


case('只留 colimit，另加赋值环的乘积', both, False, reason=CYC)


def hot1_bounded(transparent, chain=True):
    """族装在公共载体里：B j = {x : U // C j x}。transparent：E 是写明的定义；否则 E 由“存在”取出。"""
    def build(e):
        fam = lambda J, X: arrow(J, X, PROP)
        Q = e.axiom('Q', arrow(NAT, pi('J', Tj, lambda J: pi('U', Tc, lambda X: arrow(fam(J, X), PROP)))))
        e.axiom('Q0', pi('J', Tj, lambda J: pi('U', Tc, lambda X: pi('C', fam(J, X), lambda P: app(Q, zero, J, X, P)))))
        e.axiom('Qstep', pi('n', NAT, lambda n: pi('J', Tj, lambda J: pi('U', Tc, lambda X: pi(
            'C', fam(J, X), lambda P: pi("U'", Tc, lambda X2: pi("C'", fam(J, X2), lambda P2: arrow(
                Tc, app(Q, n, J, X2, P2), app(Q, app(succ, n), J, X, P)))))))))
        place_product(e)
        if not transparent:
            A, good = envelope_lemma(e)

        def step(n, ih):
            def body(J, X, P):
                Bj = lambda j: sub_t(X, lambda x: app(P, j, x))
                S = sigma(J, Bj)
                L = app(C('Quot'), S, lam('x', S, lambda x: lam('y', S, lambda y: TRUE)))
                goal = app(Q, app(succ, n), J, X, P)

                def use(E):
                    f = lambda j: E(Bj(j))
                    X2 = sigma(J, f)
                    P2 = lam('j', J, lambda j: lam('x', X2, lambda x: eq(J, fst_sigma(J, f, x), j)))
                    return app(C('Qstep'), n, J, X, P, X2, P2, L, app(ih, J, X2, P2))
                if transparent:
                    return use(lambda S_: env_set(Bj)(J, S_))
                return exists_elim(A, good, goal, lambda E, _h: use(lambda S_: app(E, S_)),
                                   app(C('envelope'), J, lam('j', J, Bj)))
            return lam('J', Tj, lambda J: lam('U', Tc, lambda X: lam('C', fam(J, X), lambda P: body(J, X, P))))
        motive = lambda n: pi('J', Tj, lambda J: pi('U', Tc, lambda X: pi('C', fam(J, X), lambda P: app(Q, n, J, X, P))))
        e.define('of_atlas', pi('n', NAT, motive), rec_prop(motive, C('Q0'), step))
    return build


case('改法 A，E 写成公开的定义', hot1_bounded(True), True, {'c': OMEGA})
case('改法 A，但 E 仍由“存在 E”取出', hot1_bounded(False), False, reason=CYC)

# ====================== 热点 2 ======================
Ta, Tf, Tp = Ty('e'), Ty('f'), Ty('p')


def hot2(fixed, induct=True):
    """引理：链 k 里每个关系都来自某个 B : Type f，则有一个 B : Type f 压住整条链；再归纳。"""
    def build(e):
        rel = lambda a: arrow(a, a, PROP)
        some = lambda a: (lambda B: app(C('Nonempty'), arrow(a, B)))
        if fixed:
            e.axiom('eval', pi('a', Ta, lambda a: pi('P', Tp, lambda P: arrow(
                arrow(a, P), app(C('List'), app(C('Sum'), a, prod(a, a))), P))))
            e.axiom('proj', pi('a', Ta, lambda a: pi('P', Tp, lambda P: arrow(a, P))))
        # 链上每个成员给出 B
        hyp = lambda a, k: pi('s', rel(a), lambda s: arrow(app(k, s), ex(Tf, lam('B', Tf, some(a)))))
        e.axiom('toBound', pi('a', Ta, lambda a: pi('B', Tf, lambda B: app(C('Nonempty'), arrow(a, B)))))

        def bound(a, k, h):
            t = sub_t(rel(a), lambda s: app(k, s))

            def val(x):
                return app(('rec', 'Subtype', T), rel(a), lam('s', rel(a), lambda s: app(k, s)), lam('_', t, lambda _: rel(a)),
                           lam('s', rel(a), lambda s: lam('m', app(k, s), lambda m: s)), x)

            def prf(x):
                return app(('rec', 'Subtype', PROP), rel(a), lam('s', rel(a), lambda s: app(k, s)),
                           lam('y', t, lambda y: app(k, val(y))),
                           lam('s', rel(a), lambda s: lam('m', app(k, s), lambda m: m)), x)
            P = pi('t', t, lambda x: pick_type(Tf, some(a), app(h, val(x), prf(x))))
            if not fixed:
                return P
            F = app(C('List'), app(C('Sum'), a, prod(a, a)))
            ev = lambda x: app(C('eval'), a, P, app(C('proj'), a, P), x)
            return app(C('Quot'), F, lam('x', F, lambda x: lam('y', F, lambda y: eq(P, ev(x), ev(y)))))
        lem = pi('a', Ta, lambda a: pi('k', arrow(rel(a), PROP), lambda k: arrow(hyp(a, k), ex(Tf, lam('B', Tf, some(a))))))
        e.define('chain_bound', lem, lam('a', Ta, lambda a: lam('k', arrow(rel(a), PROP), lambda k: lam(
            'h', hyp(a, k), lambda h: exists_intro(Tf, some(a), bound(a, k, h), app(C('toBound'), a, bound(a, k, h)))))))
        if not induct:
            return
        G = e.axiom('G', arrow(NAT, Ta, PROP))
        e.axiom('G0', pi('a', Ta, lambda a: app(G, zero, a)))
        e.axiom('Gstep', pi('n', NAT, lambda n: pi('a', Ta, lambda a: arrow(
            pi('B', Tf, lambda B: arrow(some(a)(B), app(G, n, B))), app(G, app(succ, n), a)))))
        motive = lambda n: pi('a', Ta, lambda a: app(G, n, a))
        e.define('isCover', pi('n', NAT, motive), rec_prop(motive, C('G0'), lambda n, ih: lam('a', Ta, lambda a: app(
            C('Gstep'), n, a, lam('B', Tf, lambda B: lam('_', some(a)(B), lambda _: app(ih, B)))))))
    return build


print('\n== 热点 2 的骨架 ==')
case('只看引理', hot2(False, induct=False), True)
case('照原样：引理加归纳', hot2(False), False, reason=CYC)
case('改后：上界取生成的子代数', hot2(True), True)

# ====================== 热点 3 ======================


def hot3(bounded, induct=True, same=True):
    """Test = (Index, Cell)；Ring c = Pi i, Cell i；每个 B 有覆盖 Test；归纳：结论对 Ring c 成立推出对 B 成立。"""
    def build(e):
        Ti, Tw, Tg, Tb = Ty('i'), Ty('w'), Ty('g'), Ty('b')
        S = C('Test')
        fields = [lambda ps, ys: Ti] + ([lambda ps, ys: Tw, lambda ps, ys: arrow(ys[0], ys[1], PROP)] if bounded else [
            lambda ps, ys: arrow(ys[0], Tw)])
        e.inductive(Ind('Test', [], [], Ty('t'), [Ctor('Test.mk', fields)]))

        def proj(c, k, out):
            """第 k 个字段；out(ys) 不用，返回类型由动机给出。"""
            def mot(k):
                return {0: lambda x: Ti, 1: (lambda x: Tw) if bounded else (lambda x: arrow(proj(x, 0, None), Tw)),
                        2: lambda x: arrow(proj(x, 0, None), proj(x, 1, None), PROP)}[k]

            def minor(ys, fs):
                if not fs:
                    return ys[k]
                return lam('y', fs[0]([], ys), lambda y: minor(ys + [y], fs[1:]))
            return app(('rec', 'Test', T), lam('x', S, mot(k)), minor([], fields), c)
        cell = (lambda c, i: sub_t(proj(c, 1, None), lambda x: app(proj(c, 2, None), i, x))) if bounded else (
            lambda c, i: app(proj(c, 1, None), i))
        Ring = e.define('Ring', arrow(S, Tg), lam('c', S, lambda c: pi('i', proj(c, 0, None), lambda i: cell(c, i))))

        # 覆盖：指标是 B 的子集，胞腔是 B 的商
        quo = lambda B, q: app(C('Quot'), B, lam('x', B, lambda x: lam('y', B, lambda y: arrow(app(q, x), app(q, y)))))
        good = lambda B: (lambda c: app(C('Nonempty'), arrow(B, app(Ring, c))))
        e.axiom('coverGood', pi('B', Tb, lambda B: pi('c', S, lambda c: good(B)(c))))

        def cover(B):
            I = pow_(B)
            if not bounded:
                return app(C('Test.mk'), I, lam('q', I, lambda q: quo(B, q)))
            f = lambda q: quo(B, q)
            X = sigma(I, f)
            return app(C('Test.mk'), I, X, lam('q', I, lambda q: lam('x', X, lambda x: eq(I, fst_sigma(I, f, x), q))))
        e.define('exists_cover', pi('B', Tb, lambda B: ex(S, lam('c', S, good(B)))),
                 lam('B', Tb, lambda B: exists_intro(S, good(B), cover(B), app(C('coverGood'), B, cover(B)))))
        if same:                      # B 也是值域范畴里的对象
            e.define('same', arrow(Tb, Tg), lam('B', Tb, lambda B: B))
        if not induct:
            return
        H = e.axiom('H', arrow(NAT, Tb, PROP))
        e.axiom('H0', pi('B', Tb, lambda B: app(H, zero, B)))
        e.axiom('Hstep', pi('n', NAT, lambda n: pi('B', Tb, lambda B: pi('D', Tb, lambda D: arrow(
            app(H, n, D), app(H, app(succ, n), B))))))
        motive = lambda n: pi('B', Tb, lambda B: app(H, n, B))

        def step(n, ih):
            def body(B):
                goal = app(H, app(succ, n), B)

                def use(c, _h):
                    R = app(Ring, c)
                    D = app(C('Quot'), app(C('List'), R), lam('x', app(C('List'), R), lambda x: lam(
                        'y', app(C('List'), R), lambda y: TRUE)))
                    return app(C('Hstep'), n, B, D, app(ih, D))
                return exists_elim(S, good(B), goal, use, app(C('exists_cover'), B))
            return lam('B', Tb, body)
        e.define('devissage', pi('n', NAT, motive), rec_prop(motive, C('H0'), step))
    return build


print('\n== 热点 3 的骨架 ==')
case('只看覆盖实例，B 的级可以低于值域', hot3(False, induct=False), True)
case('照原样：覆盖加归纳', hot3(False), False, reason=CYC)
case('改后：胞腔是公共载体的子集', hot3(True), True, {'w': OMEGA, 'g': OMEGA, 'b': OMEGA})

n = RESULTS.count(False)
print('\n%d 例，%d 例与预期不符' % (len(RESULTS), n))
print('RESULT: ' + ('FAILED' if n else 'as stated'))
raise SystemExit(1 if n else 0)
