"""几个反例共用的部分：三条公理与 Quot 的字面陈述，常用的消去，排中律，按命题取值的函数，一条康托尔引理。
排中律由三条公理推出（选择给出两个取值，propext 与由 Quot.sound 推出的函数外延性使它们在 p 成立时相等），没有另加假设。
"""
from standard_list import *

LIB = base()
REL = lambda A: arrow(A, A, PROP)
TYPE1, TYPE2 = Ty((0, 1)), Ty((0, 2))


def quot(A, r):
    return app(C('Quot'), A, r)


def mk(A, r, a):
    return app(C('Quot.mk'), A, r, a)


SOUND = pi('A', T, lambda A: pi('r', REL(A), lambda r: pi('a', A, lambda a: pi('b', A, lambda b: arrow(
    app(r, a, b), eq(quot(A, r), mk(A, r, a), mk(A, r, b)))))))
PROPEXT = pi('a', PROP, lambda a: pi('b', PROP, lambda b: arrow(app(C('Iff'), a, b), eq(PROP, a, b))))
CHOICE = pi('A', T, lambda A: arrow(app(C('Nonempty'), A), A))


def add_axioms(e):
    for n in ('Sigma', 'Subtype'):
        e.inductive(LIB.inds[n])
    for n in ('Quot', 'Quot.mk', 'Quot.lift'):
        e.axiom(n, LIB.types[n])
    e.axiom('propext', PROPEXT)
    e.axiom('Quot.sound', SOUND)
    e.axiom('Classical.choice', CHOICE)


# ---------- 消去 ----------
def neg(p):
    return arrow(p, FALSE)


def absurd(goal, h):
    return app(('rec', 'False', PROP), lam('_', FALSE, lambda _: goal), h)


def disj(a, b):
    return app(C('Or'), a, b)


def conj(a, b):
    return app(C('And'), a, b)


def inl(a, b, h):
    return app(C('Or.inl'), a, b, h)


def inr(a, b, h):
    return app(C('Or.inr'), a, b, h)


def cases(a, b, goal, h, f, g):
    return app(('rec', 'Or', PROP), a, b, lam('_', disj(a, b), lambda _: goal), lam('h', a, f), lam('h', b, g), h)


def pair(a, b, x, y):
    return app(C('And.intro'), a, b, x, y)


def left(a, b, h):
    return app(('rec', 'And', PROP), a, b, lam('_', conj(a, b), lambda _: a), lams(('x', a), ('y', b), lambda x, y: x), h)


def right(a, b, h):
    return app(('rec', 'And', PROP), a, b, lam('_', conj(a, b), lambda _: b), lams(('x', a), ('y', b), lambda x, y: y), h)


def ex_intro(A, p, w, h):
    return app(C('Exists.intro'), A, p, w, h)


def ex_elim(A, p, goal, h, f):
    return app(('rec', 'Exists', PROP), A, p, lam('_', ex(A, p), lambda _: goal),
               lam('w', A, lambda w: lam('hw', app(p, w), lambda hw: f(w, hw))), h)


def rewrite(sort, A, a, motive, proof, b, h):
    """由 h : a = b 与 proof : motive a 得到 motive b。"""
    return app(('rec', 'Eq', sort), A, a, lam('b', A, lambda x: lam('_', eq(A, a, x), lambda _: motive(x))), proof, b, h)


def symm(A, a, b, h):
    return rewrite(PROP, A, a, lambda x: eq(A, x, a), refl(A, a), b, h)


def sub(A, p):
    return app(C('Subtype'), A, p)


def fst(A, p, s):
    return app(('rec', 'Subtype', T), A, p, lam('_', sub(A, p), lambda _: A),
               lam('x', A, lambda x: lam('h', app(p, x), lambda h: x)), s)


def snd(A, p, s):
    return app(('rec', 'Subtype', PROP), A, p, lam('s', sub(A, p), lambda s: app(p, fst(A, p, s))),
               lam('x', A, lambda x: lam('h', app(p, x), lambda h: h)), s)


def some(A, a):
    return app(C('Nonempty.intro'), A, a)


def choose(A, h):
    return app(C('Classical.choice'), A, h)


# ---------- 排中律 ----------
def add_em(e):
    X = arrow(B, PROP)
    E = lams(('f', X), ('g', X), lambda f, g: pi('x', B, lambda x: eq(PROP, app(f, x), app(g, x))))

    def at(q, x):
        return app(C('Quot.lift'), X, E, PROP, lam('f', X, lambda f: app(f, x)), lams(
            ('f', X), ('g', X), lambda f, g: lam('h', app(E, f, g), lambda h: app(h, x))), q)

    def funext_body(f, g, h):
        return rewrite(PROP, quot(X, E), mk(X, E, f), lambda q: eq(X, f, lam('x', B, lambda x: at(q, x))),
                       refl(X, f), mk(X, E, g), app(C('Quot.sound'), X, E, f, g, h))

    e.define('funext_bool', pi('f', X, lambda f: pi('g', X, lambda g: arrow(app(E, f, g), eq(X, f, g)))),
             lams(('f', X), ('g', X), lambda f, g: lam('h', app(E, f, g), lambda h: funext_body(f, g, h))))

    def body(p):
        at_t, at_f = (lambda x: eq(B, x, tt)), (lambda x: eq(B, x, ff))
        U, V = lam('x', B, lambda x: disj(at_t(x), p)), lam('x', B, lambda x: disj(at_f(x), p))
        nU = some(sub(B, U), app(C('Subtype.mk'), B, U, tt, inl(at_t(tt), p, refl(B, tt))))
        nV = some(sub(B, V), app(C('Subtype.mk'), B, V, ff, inl(at_f(ff), p, refl(B, ff))))
        su, sv = choose(sub(B, U), nU), choose(sub(B, V), nV)
        u, v = fst(B, U, su), fst(B, V, sv)

        def same_set(hp):
            return app(C('funext_bool'), U, V, lam('x', B, lambda x: app(
                C('propext'), disj(at_t(x), p), disj(at_f(x), p), app(
                    C('Iff.intro'), disj(at_t(x), p), disj(at_f(x), p),
                    lam('_', disj(at_t(x), p), lambda _: inr(at_f(x), p, hp)),
                    lam('_', disj(at_f(x), p), lambda _: inr(at_t(x), p, hp))))))

        def same_value(hp):                          # p 成立时 U = V，选出的元素相同
            goal_at = lambda W: pi('n', app(C('Nonempty'), sub(B, W)), lambda n: eq(B, u, fst(B, W, choose(sub(B, W), n))))
            start = lam('n', app(C('Nonempty'), sub(B, U)), lambda n: refl(B, u))
            return app(rewrite(PROP, X, U, goal_at, start, V, same_set(hp)), nV)

        def clash(hu, hv, hp):                       # u = true，v = false，u = v
            u_f = rewrite(PROP, B, v, lambda x: at_f(x), hv, u, symm(B, u, v, same_value(hp)))
            t_f = rewrite(PROP, B, u, lambda x: at_f(x), u_f, tt, hu)
            is_t = lambda x: app(('rec', 'Bool', T), lam('_', B, lambda _: PROP), FALSE, TRUE, x)
            return rewrite(PROP, B, tt, is_t, C('True.intro'), ff, t_f)

        goal_ = disj(p, neg(p))
        yes = lambda hp: inl(p, neg(p), hp)
        return cases(at_t(u), p, goal_, snd(B, U, su), lambda hu: cases(
            at_f(v), p, goal_, snd(B, V, sv),
            lambda hv: inr(p, neg(p), lam('hp', p, lambda hp: clash(hu, hv, hp))), yes), yes)

    e.define('em', pi('p', PROP, lambda p: disj(p, neg(p))), lam('p', PROP, body))


# ---------- 按命题取值：ite P a b ----------
def add_ite(e):
    spec = lambda P, a, b: lam('n', N, lambda n: conj(arrow(P, eq(N, n, a)), arrow(neg(P), eq(N, n, b))))

    def chosen(P, a, b):
        S, S0 = sub(N, spec(P, a, b)), spec(P, a, b)
        ne = lambda x, l, r: some(S, app(C('Subtype.mk'), N, S0, x, pair(
            arrow(P, eq(N, x, a)), arrow(neg(P), eq(N, x, b)), l, r)))
        return choose(S, cases(P, neg(P), app(C('Nonempty'), S), app(C('em'), P),
                               lambda hp: ne(a, lam('_', P, lambda _: refl(N, a)),
                                             lam('hn', neg(P), lambda hn: absurd(eq(N, a, b), app(hn, hp)))),
                               lambda hn: ne(b, lam('hp', P, lambda hp: absurd(eq(N, b, a), app(hn, hp))),
                                             lam('_', neg(P), lambda _: refl(N, b)))))

    e.define('ite', arrow(PROP, N, N, N), lams(('P', PROP), ('a', N), ('b', N), lambda P, a, b: fst(
        N, spec(P, a, b), chosen(P, a, b))))
    val = lambda P, a, b: app(C('ite'), P, a, b)
    both = lambda P, a, b: snd(N, spec(P, a, b), chosen(P, a, b))
    pos = lambda P, a, b: arrow(P, eq(N, val(P, a, b), a))
    neg_ = lambda P, a, b: arrow(neg(P), eq(N, val(P, a, b), b))
    three = lambda f: pi('P', PROP, lambda P: pi('a', N, lambda a: pi('b', N, lambda b: f(P, a, b))))
    e.define('ite_pos', three(pos), lams(('P', PROP), ('a', N), ('b', N), lambda P, a, b: left(
        pos(P, a, b), neg_(P, a, b), both(P, a, b))))
    e.define('ite_neg', three(neg_), lams(('P', PROP), ('a', N), ('b', N), lambda P, a, b: right(
        pos(P, a, b), neg_(P, a, b), both(P, a, b))))


# ---------- 康托尔引理：U : Type⟨1⟩ 的族 el 不能既取到 T → Prop（T = Σ u, el u）的像 ----------
def add_cantor(e):
    """cantor : ∀ (U : Type⟨1⟩) (el : U → Type⟨1⟩) (u : U) (g : el u → (Σ u, el u) → Prop), (∀ S, ∃ y, g y = S) → False"""
    fam = lambda U: arrow(U, TYPE1)

    def stmt(U, el, u):
        P = arrow(app(C('Sigma'), U, el), PROP)
        return pi('g', arrow(app(el, u), P), lambda g: arrow(
            pi('S', P, lambda S: ex(app(el, u), lam('y', app(el, u), lambda y: eq(P, app(g, y), S)))), FALSE))

    def proof(U, el, u, g, hg):
        Sg = app(C('Sigma'), U, el)
        P = arrow(Sg, PROP)
        cast = lambda a, v, p: rewrite(TYPE1, U, a, lambda w: app(el, w), v, u, p)
        diag = lam('t', Sg, lambda t: app(
            ('rec', 'Sigma', T), U, el, lam('_', Sg, lambda _: PROP), lam('a', U, lambda a: lam('v', app(el, a), lambda v: pi(
                'p', eq(U, a, u), lambda p: neg(app(g, cast(a, v, p), app(C('Sigma.mk'), U, el, a, v)))))), t))

        def finish(y, hy):                           # g y = diag；在 t = ⟨u, y⟩ 处得到 Q ↔ ¬Q
            t = app(C('Sigma.mk'), U, el, u, y)
            Q = app(g, y, t)
            no = lam('q', Q, lambda q: app(rewrite(PROP, P, app(g, y), lambda S: app(S, t), q, diag, hy), refl(U, u), q))
            back = rewrite(PROP, P, app(g, y), lambda S: arrow(app(S, t), Q), lam('q', Q, lambda q: q), diag, hy)
            return app(no, app(back, lam('_', eq(U, u, u), lambda _: no)))

        hyp = lam('y', app(el, u), lambda y: eq(P, app(g, y), diag))
        return ex_elim(app(el, u), hyp, FALSE, app(hg, diag), finish)

    def full(U, el, u):
        P = arrow(app(C('Sigma'), U, el), PROP)
        return lam('g', arrow(app(el, u), P), lambda g: lam('hg', pi('S', P, lambda S: ex(
            app(el, u), lam('y', app(el, u), lambda y: eq(P, app(g, y), S)))), lambda hg: proof(U, el, u, g, hg)))

    e.define('cantor', pi('U', TYPE1, lambda U: pi('el', fam(U), lambda el: pi('u', U, lambda u: stmt(U, el, u)))),
             lam('U', TYPE1, lambda U: lam('el', fam(U), lambda el: lam('u', U, lambda u: full(U, el, u)))))
    return stmt


def positive(x):
    """Nat.rec 到 Prop：0 读成 False，后继读成 True。"""
    return natrec(T, lambda _: PROP, FALSE, lambda _n, _h: TRUE, x)
