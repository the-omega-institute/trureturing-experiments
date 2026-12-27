"""判据第 8.3 至 8.5 节的例 (a)(b)(c)，加上新规则以后逐个再查。
每个例子把其中的 Type 换成一格一格的层函数、常数级与限制类型，全部要拒绝；从 Nat 出发的对照要通过。
这里只查有限多种标法。对一切标法的证明见 rh-sentence-level-functions.md 第 4 节。
"""
from vlib import *

GRID = {}
for a in range(4):
    for c in range(1, 7):
        GRID['%dn+%d' % (a, c)] = lambda n, a=a, c=c: L(c, (n, a)) if a else L(c)
for j in range(7):
    GRID[show_grade(w(j))] = lambda n, j=j: w(j)
GRID['rk(Nat->Prop)+n'] = lambda n: L(0, rk(pow_(NAT)), n)
CONST = {show_grade(g): g for g in [(0, k) for k in range(1, 6)] + [w(j) for j in range(6)]}


def grid(name, builds, expect=()):
    """builds: {标法: build}。expect 是应当通过的标法，其余都要拒绝。"""
    good = [k for k, b in builds.items() if run(b)[0] is not None]
    ok = sorted(good) == sorted(expect)
    RESULTS.append(ok)
    print('%s  %-64s %3d 种标法，通过 %d%s' % ('ok  ' if ok else 'FAIL', name, len(builds), len(good), (
        '：' + '、'.join(good[:6]) + ('……' if len(good) > 6 else '')) if good else ''))


def tower(ell, start_M0, step=pow_, wrap=lambda T_: T_):
    """M : forall n, Type<ell n>，从 M0（或 Nat）出发，每步 step；再取 Sigma n, M n。"""
    def build(e):
        with_M0(e)
        e.define('M', pi('n', NAT, lambda n: wrap(Ty(ell(n)))), lam('k', NAT, lambda k: natrec(
            T, lambda n: wrap(Ty(ell(n))), C('M0') if start_M0 else NAT, lambda n, X: step(X), k)))
        e.define('B', Ty('B'), sigma(NAT, lambda n: app(C('M'), n)))
    return build


GROW = [k for k in GRID if k[0] in '123'] + ['w', 'rk(Nat->Prop)+n']
print('== (a) M n = 从 Sigma j, N j 出发取 n 次幂 ==')
grid('(a) 从 M0 出发，X |-> (X -> Prop)', {k: tower(f, True) for k, f in GRID.items()})
grid('    同上，动机取限制类型 Type<l>|<w>', {k: tower(f, True, wrap=Res) for k, f in GRID.items()})
grid('    X |-> (X -> X)', {k: tower(f, True, lambda X: arrow(X, X)) for k, f in GRID.items()})
grid('    X |-> X + (X -> Prop)', {k: tower(f, True, lambda X: app(C('Sum'), X, pow_(X))) for k, f in GRID.items()})
grid('    对照：从 Nat 出发', {k: tower(f, False) for k, f in GRID.items()}, GROW)
grid('    对照：从 M0 出发，X |-> X * X', {k: tower(f, True, lambda X: prod(X, X)) for k, f in GRID.items()}, [
    'w+%d' % j for j in range(1, 7)])

print('\n== (b) iter 与 (CU) ==')


def iter_(g, h, start_M0, graded=None):
    """iter : forall (F : Type<g> -> Type<g>) (A : Type<g>), exists B : Type<h>, forall n, Nonempty (F^n A -> B)；
    graded = c 时 F : forall X : Type<w>, Type<rk X + c>，F^n A : Type<rk A + c n>。实例 F = (. -> Prop)。"""
    U, V = Ty(g), Ty(h)
    FT = pi('X', U, lambda X: Ty(L(graded, rk(X)))) if graded is not None else arrow(U, U)
    mot = (lambda A: lambda n: Ty(L(0, rk(A), (n, graded)))) if graded else (lambda A: lambda n: U)

    def build(e):
        with_M0(e)
        Fn = lambda F, A, n: natrec(T, mot(A), A, lambda _n, X: app(F, X), n)
        body = lambda F, A: lam('B', V, lambda B: pi('n', NAT, lambda n: app(C('Nonempty'), arrow(Fn(F, A, n), B))))

        def proof(F, A):
            fam = lam('n', NAT, lambda n: Fn(F, A, n))
            B = app(C('Sigma'), NAT, fam)
            return app(C('Exists.intro'), V, body(F, A), B, lam('n', NAT, lambda n: app(C('Nonempty.intro'), arrow(
                Fn(F, A, n), B), lam('x', Fn(F, A, n), lambda x: app(C('Sigma.mk'), NAT, fam, n, x)))))
        e.define('iter', pi('F', FT, lambda F: pi('A', U, lambda A: ex(V, body(F, A)))),
                 lam('F', FT, lambda F: lam('A', U, lambda A: proof(F, A))))
        A, F = (C('M0') if start_M0 else NAT), lam('X', U, pow_)
        e.define('use', ex(V, body(F, A)), app(C('iter'), F, A))
    return build


pairs = [(a, b) for a in CONST for b in CONST]
grid('(b) iter 用在 A = M0', {'g=%s,h=%s' % p: iter_(CONST[p[0]], CONST[p[1]], True) for p in pairs})
grid('    带层函数的 iter 用在 A = M0', {'c=%d,h=%s' % (c, h): iter_(OMEGA, CONST[h], True, c) for c in (1, 2, 3) for h in CONST})
grid('    对照：带层函数的 iter 用在 A = Nat', {'c=%d,h=%s' % (c, h): iter_(OMEGA, CONST[h], False, c) for c in (1, 2, 3) for h in CONST},
     ['c=%d,h=w+%d' % (c, j) for c in (1, 2, 3) for j in range(1, 6)])


def cu(U, FAM, tower_=False):
    """U 对幂封闭，对类型是 FAM 的族的 Sigma 封闭；tower_：再由两条封闭性在 U 里造塔。"""
    def build(e):
        with_M0(e)
        e.define('N1', pi('n', NAT, lambda n: Ty(L(1, n))), lam('k', NAT, lambda k: natrec(
            T, lambda n: Ty(L(1, n)), NAT, lambda n, X: pow_(X), k)))
        e.define('p', arrow(U, U), lam('X', U, pow_))
        e.define('s', arrow(FAM, U), lam('F', FAM, lambda F: sigma(NAT, lambda n: app(F, n))))
        if tower_:
            e.define('M', arrow(NAT, U), lam('k', NAT, lambda k: natrec(
                T, lambda _: U, app(C('s'), lam('j', NAT, lambda j: app(C('N1'), j))), lambda _n, X: app(C('p'), X), k)))
    return build


grid('(CU) U = Type<g>，对幂与一切 Nat -> U 的族封闭', {k: cu(Ty(g), arrow(NAT, Ty(g))) for k, g in CONST.items()})
grid('(CU) 同上，族只要求有界：(Nat -> U)|<w>', {k: cu(Ty(g), Res(arrow(NAT, Ty(g)))) for k, g in CONST.items()}, ['w'])
grid('     有界的 (CU) 也造不出塔', {k: cu(Ty(g), Res(arrow(NAT, Ty(g))), True) for k, g in CONST.items()})

print('\n== (c1) 命题里归纳，再用选择取出类型 ==')


def c1(ell, start_M0):
    def build(e):
        with_M0(e)
        A, G = (C('M0') if start_M0 else NAT), lambda n: Ty(ell(n))
        s_ = lambda n: app(succ, n)
        R = lambda n, X: app(natrec(T, lambda n: arrow(G(n), PROP), lam('X', G(zero), lambda X: eq(G(zero), X, A)), lambda n, ih: lam(
            'X', G(s_(n)), lambda X: exq(G(n), lambda Y: app(C('And'), app(ih, Y), eq(G(s_(n)), X, pow_(Y))))), n), X)
        S = lambda n: exq(G(n), lambda X: R(n, X))

        def step(n, ih):
            inner = lambda Z, Y: app(C('And'), R(n, Z), eq(G(s_(n)), pow_(Y), pow_(Z)))
            return exists_elim(G(n), lambda X: R(n, X), S(s_(n)), lambda Y, h: exists_intro(
                G(s_(n)), lambda X: R(s_(n), X), pow_(Y), exists_intro(G(n), lambda Z: inner(Z, Y), Y, app(
                    C('And.intro'), R(n, Y), eq(G(s_(n)), pow_(Y), pow_(Y)), h, refl(G(s_(n)), pow_(Y))))), ih)
        e.define('tower_exists', pi('n', NAT, S), rec_prop(S, exists_intro(
            G(zero), lambda X: R(zero, X), A, refl(G(zero), A)), step))
        e.define('pick', pi('n', NAT, G), lam('n', NAT, lambda n: pick(G(n), lambda X: R(n, X), app(C('tower_exists'), n))))
        e.define('B', Ty('B'), sigma(NAT, lambda n: app(C('pick'), n)))
    return build


grid('(c1) 从 M0 出发', {k: c1(f, True) for k, f in GRID.items()})
grid('     对照：从 Nat 出发', {k: c1(f, False) for k, f in GRID.items()}, GROW)

print('\n== (c2) 动机是打包的结构体 ==')


def c2(ell, start_M0, step=pow_):
    """Str v 的载体在 Type<ell v>；Seq : forall n, Str n。"""
    def build(e):
        with_M0(e)
        e.inductive(Ind('Str', [lambda ps: NAT], [], BIG, [Ctor('Str.mk', [
            lambda ps, ys: Ty(ell(ps[0])), lambda ps, ys: arrow(ys[0], NAT, PROP)])]))
        S = lambda n: app(C('Str'), n)
        car = lambda n, x: app(('rec', 'Str', T), n, lam('_', S(n), lambda _: Ty(ell(n))), lam('X', Ty(ell(n)), lambda X: lam(
            'r', arrow(X, NAT, PROP), lambda r: X)), x)
        mk = lambda n, X: app(C('Str.mk'), n, X, lam('x', X, lambda x: lam('n', NAT, lambda n: TRUE)))
        e.define('Seq', pi('n', NAT, S), lam('n', NAT, lambda n: natrec(
            T, S, mk(zero, C('M0') if start_M0 else NAT), lambda n, x: mk(app(succ, n), step(car(n, x))), n)))
        e.define('B', Ty('B'), sigma(NAT, lambda n: car(n, app(C('Seq'), n))))
    return build


grid('(c2) 从 M0 出发', {k: c2(f, True) for k, f in GRID.items()})
grid('     对照：从 Nat 出发', {k: c2(f, False) for k, f in GRID.items()}, GROW)

print('\n== (c3)(c4) 基数 ==')


def card(e):
    """Card v := Quot Type<ell v>；out 用选择取代表。ell 由外面给。"""
    e.axiom('Quot.ind', pi('A', T, lambda A: pi('r', arrow(A, A, PROP), lambda r: pi(
        'P', arrow(app(C('Quot'), A, r), PROP), lambda P: arrow(
            pi('a', A, lambda a: app(P, app(C('Quot.mk'), A, r, a))), pi('q', app(C('Quot'), A, r), lambda q: app(P, q)))))))


RQ = lambda G: lam('X', G, lambda X: lam('Y', G, lambda Y: app(C('Nonempty'), arrow(X, Y))))
KK = lambda G: app(C('Quot'), G, RQ(G))
MK = lambda G, X: app(C('Quot.mk'), G, RQ(G), X)


def out(G, c):
    fib = lambda c: app(C('Subtype'), G, lam('X', G, lambda X: eq(KK(G), MK(G, X), c)))
    ne = app(C('Quot.ind'), G, RQ(G), lam('c', KK(G), lambda c: app(C('Nonempty'), fib(c))), lam('X', G, lambda X: app(
        C('Nonempty.intro'), fib(MK(G, X)), app(C('Subtype.mk'), G, lam('Y', G, lambda Y: eq(KK(G), MK(G, Y), MK(G, X))), X, refl(
            KK(G), MK(G, X))))), c)
    return app(('rec', 'Subtype', T), G, lam('X', G, lambda X: eq(KK(G), MK(G, X), c)), lam('_', fib(c), lambda _: G),
               lam('X', G, lambda X: lam('h', eq(KK(G), MK(G, X), c), lambda h: X)), app(C('choice'), fib(c), ne))


def card_ops(G, H, FAM, I):
    """两种运算：c |-> 2^c 从 Card G 到 Card H；族 FAM = (I -> Card G) 或它的限制，和落在 Card H。"""
    def build(e):
        with_M0(e)
        card(e)
        e.define('pw', arrow(KK(G), KK(H)), lam('c', KK(G), lambda c: MK(H, pow_(out(G, c)))))
        e.define('sm', arrow(FAM(KK(G)), KK(H)), lam('f', FAM(KK(G)), lambda f: MK(H, sigma(I, lambda i: out(G, app(f, i))))))
    return build


fam_all, fam_bd = (lambda K: arrow(NAT, K)), (lambda K: Res(arrow(NAT, K)))
grid('(c3) 同一个 Card<g> 对 2^c 与一切族的和封闭', {k: card_ops(Ty(g), Ty(g), fam_all, NAT) for k, g in CONST.items()})
grid('(c3) 同上，族只取有界的', {k: card_ops(Ty(g), Ty(g), fam_bd, NAT) for k, g in CONST.items()})
grid('     对照：Card<v> 到 Card<v+1>（v 是层变元）', {'v+%d' % c: (lambda e, c=c: (
    with_M0(e), card(e), e.define('pw', pi('v', NAT, lambda v: arrow(KK(Ty(L(1, v))), KK(Ty(L(c, v))))), lam('v', NAT, lambda v: lam(
        'c', KK(Ty(L(1, v))), lambda c_: MK(Ty(L(c, v)), pow_(out(Ty(L(1, v)), c_)))))))) for c in (1, 2, 3)}, ['v+2', 'v+3'])


def c4(G, FAM, vparam=False):
    """g : s -> Card G 是满射（s : Type<2>）；取 x 使 g x = 2^(Sigma g)，要求 2^(Sigma g) 也在 Card G 里。"""
    def build(e):
        with_M0(e)
        card(e)
        e.axiom('sg', TWO_)
        lv = [NAT] if vparam else []
        Gv = (lambda xs: G(xs[0])) if vparam else (lambda xs: G)
        e.axiom('gg', tele('Pi', [lambda ps: NAT] * len(lv), lambda xs: FAM(KK(Gv(xs)))))
        at = lambda xs: app(C('gg'), *xs)
        two_s = lambda xs: MK(Gv(xs), pow_(sigma(C('sg'), lambda i: out(Gv(xs), app(at(xs), i)))))
        e.axiom('surj', tele('Pi', [lambda ps: NAT] * len(lv), lambda xs: pi('c', KK(Gv(xs)), lambda c: exq(
            C('sg'), lambda x: eq(KK(Gv(xs)), app(at(xs), x), c)))))
        e.define('x0', tele('Pi', [lambda ps: NAT] * len(lv), lambda xs: exq(C('sg'), lambda x: eq(
            KK(Gv(xs)), app(at(xs), x), two_s(xs)))), tele('Lam', [lambda ps: NAT] * len(lv), lambda xs: app(C('surj'), *xs, two_s(xs))))
    return build


sgK, sgB = (lambda K: arrow(C('sg'), K)), (lambda K: Res(arrow(C('sg'), K)))
grid('(c4) 满射 s -> Card<g> 的矛盾', {k: c4(Ty(g), sgK) for k, g in CONST.items()})
grid('     同上，g 取有界族', {k: c4(Ty(g), sgB) for k, g in CONST.items()})
grid('     同上，层是变元：Card<v+c>', {'v+%d' % c: c4(lambda v, c=c: Ty(L(c, v)), sgK, True) for c in range(1, 7)})

print('\n== (c5) Acc.rec 造出的类型族 ==')


def c5(ell, kind):
    """F x = Nat + Sigma y (h : r y x), (F y -> Prop)；r 是一般的关系，或 Nat 上的 <。"""
    def build(e):
        with_M0(e)
        if kind == 'any':
            e.axiom('r', arrow(NAT, NAT, PROP))
        r = (lambda y, x: app(C('r'), y, x)) if kind == 'any' else Lt
        rl = lam('y', NAT, lambda y: lam('x', NAT, lambda x: r(y, x)))
        acc = lambda x: app(C('Acc'), NAT, rl, x)
        B = below(e, 'Below', NAT, r)
        G = lambda x: Ty(ell(x))
        minor = lam('x', NAT, lambda x: lam('h', pi('y', NAT, lambda y: arrow(app(rl, y, x), acc(y))), lambda _h: lam(
            'ih', pi('y', NAT, lambda y: arrow(app(rl, y, x), G(y))), lambda ih: app(
                C('Sum'), NAT, B(x, lambda y, h: pow_(app(ih, y, h)))))))
        e.define('F', pi('x', NAT, lambda x: arrow(acc(x), G(x))), app(
            ('rec', 'Acc', T), NAT, rl, lam('x', NAT, lambda x: lam('_', acc(x), lambda _: G(x))), minor))
    return build


grid('(c5) 一般的关系 r', {k: c5(f, 'any') for k, f in GRID.items()})
grid('     对照：r 是 Nat 上的 <', {k: c5(f, 'lt') for k, f in GRID.items()}, [k for k in GROW if k != 'w'])
finish('行')
