"""把新规则逐条放宽一点。每种放宽都接受一个造出 Tow（判据引理 8.2）的环境，所以都不可靠；
正确的检查器拒绝同一个环境。最后四种是去掉“标准声明”这个附加条件，检查器不比对它，所以那里比的是换成标准声明以后的环境。
每个环境都含：
  N1，从 Nat 出发每步取幂；M0 = Sigma n, N1 n；M，从 M0 出发每步取幂；B = Sigma k, M k。
检查器先归约再算层数，所以“藏起来”的一步用 exists 加选择来写：low X 是由 exists Y : Type<1>, Y = X 选出的 Y，不再归约。
"""
import checker
from vlib import *

CK = checker.Checker
ORIG = {k: getattr(CK, k) for k in ('sup', 'finite_term', '_check', 'sub', '_as_le', 'elt', '_conv_struct', 'major')}
r_succ0 = checker.r_succ
BF = Res(arrow(NAT, TYW))
same = lambda X: (lambda Y: eq(TYW, Y, X))                   # 命题 Y = X


def seq(e, name, G, start, step, sort=NAT, ind='Nat'):
    """name : Nat -> G := fun k => Nat.rec start (fun _ X => step X) k"""
    e.define(name, arrow(sort, G), lam('k', sort, lambda k: app(('rec', ind, T), lam('_', sort, lambda _: G), start, lam(
        'n', sort, lambda n: lam('X', G, lambda X: step(X))), k)))


def towers(e, G, out, step=pow_, first=True, sort=NAT, ind='Nat'):
    """全部放在 Type G 里：N1、M0、M；B 放在 out。"""
    S_ = lambda f: app(C('Sigma'), sort, lam('n', sort, lambda n: app(C(f), n)))
    if first:
        seq(e, 'N1', G, NAT if ind == 'Nat' else sort, step, sort, ind)
        e.define('M0', G, S_('N1'))
    seq(e, 'M', G, C('M0'), step, sort, ind)
    e.define('B', out, S_('M'))


def low_step(e, proof):
    """proof X : exists Y : Type<1>, Y = X，X : Type<2>。每步取幂以后换成等于它的 Type<1> 里的类型。"""
    e.define('low', pi('X', TWO_, lambda X: exq(ONE_, same(X))), lam('X', TWO_, proof))
    return lambda X: pick(ONE_, same(pow_(X)), app(C('low'), pow_(X)))


# ---- 一、上确界不跳到 w ----
def env_sup(e):
    towers(e, TYW, Ty(w(1)))


# ---- 二、rk 用在层数无限的类型上 ----
def rk_check(self, ctx, t, T_):
    U = self.whnf(T_)
    if U[0] == 'Type' and is_lv(U[1]):
        self.rank(ctx, t)
        if self.le(ctx, self.rk_of(ctx, t), U[1]):
            return
    return ORIG['_check'](self, ctx, t, T_)


def env_rk(e):
    with_M0(e)
    G = lambda n: Ty(L(0, rk(C('M0')), n))
    e.define('M', pi('n', NAT, G), lam('k', NAT, lambda k: natrec(T, G, C('M0'), lambda _n, X: pow_(X), k)))
    e.define('B', Ty(w(1)), sigma(NAT, lambda n: app(C('M'), n)))


# ---- 三、有界族的引入不查界。这就是收集：每个成员层数有限，就说它们有公共的上界 ----
def res_any(self, ctx, t, T_):
    U = self.whnf(T_)
    return self.check(ctx, t, U[1]) if U[0] == 'Res' else ORIG['_check'](self, ctx, t, T_)


def sub_any(self, ctx, T_, U, why):
    U1 = self.whnf(U)
    return self.sub(ctx, T_, U1[1], why) if U1[0] == 'Res' else ORIG['sub'](self, ctx, T_, U, why)


def env_res(family):
    def build(e):
        W5 = Ty(w(5))
        sm = lambda F: sigma(NAT, lambda n: app(F, n))
        is_sm = lambda F: (lambda Y: eq(W5, Y, sm(F)))
        e.define('s', pi('F', BF, lambda F: exq(TYW, is_sm(F))), lam('F', BF, lambda F: exists_intro(
            TYW, is_sm(F), sm(F), refl(W5, sm(F)))))
        seq(e, 'N1', TYW, NAT, pow_)
        A = arrow(C('Unit'), arrow(NAT, TYW))
        e.define('up', arrow(A, arrow(C('Unit'), BF)), lam('h', A, lambda h: h if family else lam(
            'u', C('Unit'), lambda u: app(h, u))))
        F = app(C('up'), lam('_', C('Unit'), lambda _: C('N1')), C('Unit.star'))
        e.define('M0', TYW, pick(TYW, is_sm(F), app(C('s'), F)))
        towers(e, TYW, Ty(w(1)), first=False)
    return build


# ---- 四、把假设 m <= n 当作 m < n ----
def hyp_weak(self, T_):
    r = ORIG['_as_le'](self, T_)
    return r and ((r[0][0] + 1, r[0][1]), r[1])


def env_hyp(e):
    G = lambda n, c: Ty(L(c, n))
    e.define('dn', pi('n', NAT, lambda n: arrow(Le(n, n), pi('X', G(n, 2), lambda X: exq(G(n, 1), same(X))))), lam(
        'n', NAT, lambda n: lam('h', Le(n, n), lambda h: lam('X', G(n, 2), lambda X: exists_intro(
            G(n, 1), same(X), X, refl(TYW, X))))))
    p = lam('d', NAT, lambda d: eq(NAT, add(zero, d), zero))
    towers(e, ONE_, ONE_, low_step(e, lambda X: app(
        C('dn'), zero, app(C('Exists.intro'), NAT, p, zero, refl(NAT, zero)), X)))


# ---- 五、元素的层数少算一 ----
def elt_off(self, e):
    return ORIG['elt'](self, ORIG['elt'](self, e)) if e[0] != 'w' else ORIG['elt'](self, e)


def env_elt(e):
    F1 = Res(arrow(C('Unit'), TYW), L(1))
    at = lambda F: app(F, C('Unit.star'))
    e.define('dn', pi('F', F1, lambda F: exq(ONE_, same(at(F)))), lam('F', F1, lambda F: exists_intro(
        ONE_, same(at(F)), at(F), refl(TYW, at(F)))))
    towers(e, ONE_, ONE_, low_step(e, lambda X: app(C('dn'), lam('u', C('Unit'), lambda _: X))))


# ---- 六、层函数不同的 Type 也当作相等 ----
def conv_lv(self, ctx, t, u):
    if t[0] == u[0] == 'Type' and is_lv(t[1]) and is_lv(u[1]):
        return []
    return ORIG['_conv_struct'](self, ctx, t, u)


def env_conv(e):
    G = lambda n, c: Ty(L(c, n))
    e.define('id', pi('n', NAT, lambda n: pi('X', G(n, 1), lambda X: exq(G(n, 1), same(X)))), lam('n', NAT, lambda n: lam(
        'X', G(n, 1), lambda X: exists_intro(G(n, 1), same(X), X, refl(TYW, X)))))
    e.define('dn', pi('n', NAT, lambda n: pi('X', G(n, 2), lambda X: exq(G(n, 1), same(X)))), lam('n', NAT, lambda n: app(C('id'), n)))
    towers(e, ONE_, ONE_, low_step(e, lambda X: app(C('dn'), zero, X)))


# ---- 七、Pi 的代价在层函数上算成 0 ----
def succ_free(e):
    return e if e[0] == 'lv' else r_succ0(e)


def env_succ(e):
    G = lambda v: Ty(L(1, v))
    rec_ = lambda v, a: lam('k', NAT, lambda k: natrec(T, lambda _: G(v), a, lambda _n, X: pow_(X), k))
    e.define('N1', pi('v', NAT, lambda v: arrow(NAT, G(v))), lam('v', NAT, lambda v: rec_(v, NAT)))
    e.define('M0', pi('v', NAT, G), lam('v', NAT, lambda v: sigma(NAT, lambda n: app(C('N1'), v, n))))
    e.define('M', pi('v', NAT, lambda v: arrow(NAT, G(v))), lam('v', NAT, lambda v: rec_(v, app(C('M0'), v))))
    e.define('B', pi('v', NAT, G), lam('v', NAT, lambda v: sigma(NAT, lambda n: app(C('M'), v, n))))


# ---- 八、不查小前提，把一切作用到结构上的递归子都当作投影 ----
def major_any(self, t):
    h, args = spine(t)
    ind = self.env.inds[h[1]] if h[0] == 'rec' else None
    return args[-1] if ind and not ind.indices and len(ind.ctors) == 1 and len(args) == len(ind.params) + 3 else ORIG['major'](self, t)


def env_proj(e):
    """Box 只有一个字段 X : Type<w>。Box.rec (fun X => X -> Prop) b 可以比 b 高一层；X (N1 (n+1)) 等于 X (N1 n) -> Prop。"""
    e.inductive(Ind('Box', [], [], Ty('b'), [Ctor('Box.mk', [lambda ps, ys: TYW])]))
    el = lambda f, b: app(('rec', 'Box', T), lam('_', C('Box'), lambda _: TYW), lam('X', TYW, f), b)
    mk = lambda X: app(C('Box.mk'), X)
    G, sm = Res(C('Box'), L(1)), lambda f: sigma(NAT, lambda n: el(lambda X: X, app(C(f), n)))
    seq(e, 'N1', G, mk(NAT), lambda b: mk(el(pow_, b)))
    e.define('M0', G, mk(sm('N1')))
    seq(e, 'M', G, C('M0'), lambda b: mk(el(pow_, b)))
    e.define('B', ONE_, sm('M'))


# ---- 九、Nat 不是标准声明：把它声明在 Prop 里 ----
def base_prop_nat():
    e = vbase()
    e.inds['Nat'].sort, e.types['Nat'] = PROP, PROP
    e.order.remove(('def', 'Nat.add')), e.defs.pop('Nat.add'), e.types.pop('Nat.add')
    for x in ('Le', 'Lt'):
        e.order.remove(('def', x))
    e.inductive(Ind('Num', [], [], ONE_, [Ctor('Num.zero'), Ctor('Num.succ', recs=[([], lambda ps, ys, zs: [])])]))
    return e


def env_nat(e):
    """Q 是变元时，证明无关给出 Q 0 与 Q 1 相等；代入 Q := fun n => Type<n+1>，就从 Type<2> 到了 Type<1>。"""
    z, o = zero, app(succ, zero)
    QT = arrow(NAT, TYW)
    ET = lambda Q: pi('n', NAT, lambda n: arrow(app(Q, n), app(Q, o), PROP))
    stmt = lambda Q, E: pi('x', app(Q, o), lambda x: exq(app(Q, z), lambda y: app(E, z, y, x)))
    rT = lambda Q, E: pi('x', app(Q, o), lambda x: app(E, o, x, x))
    e.define('mv', pi('Q', QT, lambda Q: pi('E', ET(Q), lambda E: arrow(rT(Q, E), stmt(Q, E)))), lam('Q', QT, lambda Q: lam(
        'E', ET(Q), lambda E: lam('r', rT(Q, E), lambda r: lam('x', app(Q, o), lambda x: exists_intro(
            app(Q, z), lambda y: app(E, z, y, x), x, app(r, x)))))))
    Q0 = lam('n', NAT, lambda n: Ty(L(1, n)))
    E0 = lam('n', NAT, lambda n: lam('Y', Ty(L(1, n)), lambda Y: lam('X', TWO_, lambda X: eq(TYW, Y, X))))
    r0 = lam('X', TWO_, lambda X: refl(TYW, X))
    towers(e, ONE_, ONE_, low_step(e, lambda X: app(C('mv'), Q0, E0, r0, X)), sort=C('Num'), ind='Num')


# ---- 十至十二、(O2) 读到的 Exists、Eq、Nat.add 不是标准声明。真的相等另叫 Id，真的存在用 Nonempty 与 Subtype 写 ----
def base_fake(which):
    e = base()
    for x in ('Exists', 'Eq'):
        e.inds.pop(x), e.types.pop(x), e.order.remove(('ind', x))
        for c in [c for c in e.ctors if c.startswith(x + '.')]:
            e.ctors.pop(c), e.types.pop(c)
    for x in ('Quot.lift', 'propext'):                     # 它们的陈述提到 Eq，这里用不到
        e.types.pop(x), e.order.remove(('ax', x))
    eq_ = lambda name, fake: Ind(name, [lambda ps: T, lambda ps: ps[0]], [lambda ps, is_: ps[0]], PROP, [
        Ctor(name + '.refl', [lambda ps, ys: ps[0]] if fake else [], result=lambda ps, ys: [ys[0] if fake else ps[1]])])
    e.inductive(eq_('Id', False))
    e.inductive(eq_('Eq', which == 'Eq'))
    e.inductive(Ind('Exists', [lambda ps: T, lambda ps: arrow(ps[0], PROP)], [], PROP, [Ctor(
        'Exists.intro', [] if which == 'Exists' else [lambda ps, ys: ps[0], lambda ps, ys: app(ps[1], ys[0])])]))
    e.define('Nat.add', arrow(NAT, NAT, NAT), lam('m', NAT, lambda m: lam('n', NAT, lambda n: zero if which == 'Nat.add' else natrec(
        ONE_, lambda _: NAT, m, lambda _n, ih: app(succ, ih), n))))
    return e


def env_std(which):
    """dn：由 m <= n 把 Type<m+1> 里的类型看作 Type<n+1> 里的，本来是对的；假的声明给出 1 <= 0 的证明。which 为空时声明都是标准的。"""
    leq = lambda a, b: lam('d', NAT, lambda d: eq(NAT, add(a, d), b))
    G = lambda n: Ty(L(1, n))
    idp = lambda S_, X: lam('Y', S_, lambda Y: app(C('Id'), TYW, Y, X))
    box = lambda S_, X: app(C('Subtype'), S_, idp(S_, X))

    def build(e):
        e.define('dn', pi('m', NAT, lambda m: pi('n', NAT, lambda n: arrow(ex(NAT, leq(m, n)), pi(
            'X', G(m), lambda X: app(C('Nonempty'), box(G(n), X)))))), lam('m', NAT, lambda m: lam('n', NAT, lambda n: lam(
                'h', ex(NAT, leq(m, n)), lambda h: lam('X', G(m), lambda X: app(C('Nonempty.intro'), box(G(n), X), app(
                    C('Subtype.mk'), G(n), idp(G(n), X), X, app(C('Id.refl'), TYW, X))))))))
        one, p = num(1), leq(num(1), zero)
        rfl = {'Eq': app(C('Eq.refl'), NAT, add(one, zero), zero), 'Exists': None}.get(which, refl(NAT, zero))
        h = app(C('Exists.intro'), NAT, p) if rfl is None else app(C('Exists.intro'), NAT, p, zero, rfl)
        e.define('low', pi('X', TWO_, lambda X: app(C('Nonempty'), box(ONE_, X))), lam('X', TWO_, lambda X: app(
            C('dn'), one, zero, h, X)))

        def step(X):
            S_ = box(ONE_, pow_(X))
            return app(('rec', 'Subtype', T), ONE_, idp(ONE_, pow_(X)), lam('_', S_, lambda _: ONE_), lam('Y', ONE_, lambda Y: lam(
                'hY', app(idp(ONE_, pow_(X)), Y), lambda _: Y)), app(C('choice'), S_, app(C('low'), pow_(X))))
        towers(e, ONE_, ONE_, step)
    return build


def attempt(build, base_=vbase):
    e = base_()
    try:
        build(e)
        return solve(e)
    except Reject as r:
        return None, str(r)


CASES = [
    ('sup-keep', '对变元取上界时不跳到 w', {'sup': lambda self, ctx, e, names: e}, env_sup),
    ('rk-any', 'rk 与 t : Type<rk t> 用在层数无限的类型上', {'finite_term': lambda self, ctx, t: True, '_check': rk_check}, env_rk),
    ('res-any', '有界族的引入不查界（收集）', {'_check': res_any}, env_res(False)),
    ('res-sub', '一切族的类型当作有界族的子类型', {'sub': sub_any}, env_res(True)),
    ('hyp-weak', '假设 m <= n 用成 m < n', {'_as_le': hyp_weak}, env_hyp),
    ('elt-off', '元素的层数少算一', {'elt': elt_off}, env_elt),
    ('conv-lv', '层函数不同的 Type 当作相等', {'_conv_struct': conv_lv}, env_conv),
    ('pi-free', '幂的代价在层函数上算成 0', {'r_succ': succ_free}, env_succ),
    ('proj-any', '结构上的递归子都当作投影', {'major': major_any}, env_proj),
]
for name, what, patch, build in CASES:
    good, why = attempt(build)
    for k, f in patch.items():
        if k == 'r_succ':
            checker.r_succ = f
        else:
            setattr(CK, k, f)
    bad, why2 = attempt(build)
    checker.r_succ = r_succ0
    for k in ORIG:
        setattr(CK, k, ORIG[k])
    ok = good is None and bad is not None
    RESULTS.append(ok)
    print('%s  %-9s %s：正确的规则%s，放宽以后%s' % (
        'ok  ' if ok else 'FAIL', name, what, '接受' if good is not None else '拒绝', '接受 Tow' if bad is not None else '拒绝'))
    print('        ' + (why or '').split('\n')[0][:170] + ('' if bad is not None else ' // ' + why2[:200]))
bad, why = attempt(env_nat, base_prop_nat)
RESULTS.append(bad is not None)
print('%s  %-9s Nat 声明在 Prop 里（检查器不比对标准声明，这是规则的附加条件）：%s' % (
    'ok  ' if bad is not None else 'FAIL', 'nat-prop', '接受 Tow' if bad is not None else '拒绝：' + why[:200]))
good, why = attempt(env_std(''), lambda: base_fake(''))
for x, what in (('Exists', '构造子不带见证'), ('Eq', '任何两个都相等'), ('Nat.add', '恒为零')):
    bad, why2 = attempt(env_std(x), lambda: base_fake(x))
    ok = good is None and bad is not None
    RESULTS.append(ok)
    print('%s  %-9s %s 不是标准声明，%s（同上，是附加条件）：标准的%s，假的%s' % (
        'ok  ' if ok else 'FAIL', 'std-' + x, x, what, '接受' if good is not None else '拒绝',
        '接受 Tow' if bad is not None else '拒绝：' + why2[:200]))
    print('        ' + why.split('\n')[0][:170])
finish('种放宽')
