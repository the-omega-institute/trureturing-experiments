"""补充的骨架：把取出对象的引理或实例就地展开（消去切割），能不能避开矛盾。
检查器与约定同 toys.py。只用标准库。
  热点 1：E 写成公开的式子，族仍任意；
  热点 2：引理里的 B 由链上的假设给出，没有可以展开的东西，不在这里重做；
  热点 3：覆盖用的测试环写成公开的，余积有两种取法：在值域范畴里用“存在”取出，或写成显式的商。
"""
import toys_core as K
from toys_core import *    # noqa: F401,F403

case = K.case


def hot1_inline(e):
    fam = lambda J: arrow(J, Tc)
    Q = e.axiom('Q', arrow(NAT, pi('J', Tj, lambda J: arrow(fam(J), PROP))))
    e.axiom('Q0', pi('J', Tj, lambda J: pi('B', fam(J), lambda B: app(Q, zero, J, B))))
    e.axiom('Qstep', pi('n', NAT, lambda n: pi('J', Tj, lambda J: pi('B', fam(J), lambda B: pi(
        "B'", fam(J), lambda B2: arrow(app(Q, n, J, B2), app(Q, app(succ, n), J, B)))))))

    def step(n, ih):
        def body(J, B):
            B2 = lam('j', J, lambda j: env_set(lambda o: app(B, o))(J, app(B, j)))
            return app(C('Qstep'), n, J, B, B2, app(ih, J, B2))
        return lam('J', Tj, lambda J: lam('B', fam(J), lambda B: body(J, B)))
    motive = lambda n: pi('J', Tj, lambda J: pi('B', fam(J), lambda B: app(Q, n, J, B)))
    e.define('of_atlas', pi('n', NAT, motive), rec_prop(motive, C('Q0'), step))


def hot3_inline(opaque):
    """Test = (Index, Cell) 照原样；覆盖 B 的测试环是写明的；D 是余积的商。"""
    def build(e):
        Ti, Tw, Tg, Tb = Ty('i'), Ty('w'), Ty('g'), Ty('b')
        S = C('Test')
        fields = [lambda ps, ys: Ti, lambda ps, ys: arrow(ys[0], Tw)]
        e.inductive(Ind('Test', [], [], Ty('t'), [Ctor('Test.mk', fields)]))
        types = {0: lambda x: Ti, 1: lambda x: arrow(proj(x, 0), Tw)}

        def proj(c, k):
            def minor(ys, fs):
                return ys[k] if not fs else lam('y', fs[0]([], ys), lambda y: minor(ys + [y], fs[1:]))
            return app(('rec', 'Test', T), lam('x', S, types[k]), minor([], fields), c)
        Ring = e.define('Ring', arrow(S, Tg), lam('c', S, lambda c: pi('i', proj(c, 0), lambda i: app(proj(c, 1), i))))
        quo = lambda B, q: app(C('Quot'), B, lam('x', B, lambda x: lam('y', B, lambda y: arrow(app(q, x), app(q, y)))))
        cover = lambda B: app(C('Test.mk'), pow_(B), lam('q', pow_(B), lambda q: quo(B, q)))
        e.define('same', arrow(Tb, Tg), lam('B', Tb, lambda B: B))
        H = e.axiom('H', arrow(NAT, Tb, PROP))
        e.axiom('H0', pi('B', Tb, lambda B: app(H, zero, B)))
        e.axiom('Hstep', pi('n', NAT, lambda n: pi('B', Tb, lambda B: pi('D', Tb, lambda D: arrow(
            app(H, n, D), app(H, app(succ, n), B))))))
        good = lambda c: (lambda D: app(C('Nonempty'), arrow(app(Ring, c), D)))
        if opaque:
            e.axiom('coprod', pi('c', S, lambda c: ex(Tg, lam('D', Tg, good(c)))))
        motive = lambda n: pi('B', Tb, lambda B: app(H, n, B))

        def step(n, ih):
            def body(B):
                c = cover(B)
                goal = app(H, app(succ, n), B)
                if opaque:
                    return exists_elim(Tg, good(c), goal, lambda D, _h: app(C('Hstep'), n, B, D, app(ih, D)), app(C('coprod'), c))
                L = app(C('List'), app(Ring, c))
                D = app(C('Quot'), L, lam('x', L, lambda x: lam('y', L, lambda y: TRUE)))
                return app(C('Hstep'), n, B, D, app(ih, D))
            return lam('B', Tb, body)
        e.define('devissage', pi('n', NAT, motive), rec_prop(motive, C('H0'), step))
    return build


print('== 把取出对象的引理就地展开 ==')
case('热点 1：E 写成公开的式子，族仍任意', hot1_inline, False, reason=CYC)
case('热点 3：覆盖的测试环公开，余积在值域范畴里用“存在”取出', hot3_inline(True), False, reason=CYC)
case('热点 3：覆盖的测试环公开，余积写成显式的商', hot3_inline(False), True, {'b': OMEGA, 'g': (1, 2)})

n = K.RESULTS.count(False)
print('\n%d 例，%d 例与预期不符' % (len(K.RESULTS), n))
print('RESULT: ' + ('FAILED' if n else 'as stated'))
raise SystemExit(1 if n else 0)
