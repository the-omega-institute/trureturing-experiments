"""带级演算的玩具检查器：类型检查 + 层数计算 + 级变元的最小解。只用标准库。

章节号指 rh-sentence-lean-fragment-criterion.md。
第 3 节的规则：rank 实现 (R-*)；check 对 Type<g> 用 (T-S)(T-Sω)；conv 是带标注的等式检查；
block 是 (R-I) 的前提：字段、分支、指标在加入这个归纳类型以前就要通过，所以它不能提到自己（严格正性）；
known 保证声明只用到前面的声明；typed 保证先查类型、再归约。
solve 是命题 7.1 的单调迭代（从最小值起，越界就跳到 omega，再越界就拒绝）。
没有实现：互递归与嵌套归纳类型、投影与结构 η、字面量、固定清单的比对、(X1)–(X4)。
Env.axiom 不查是不是三条公理之一：测试用它写局部假设。
这是说明规则用的玩具，不能拿来检查真实的证明。

由归档的 rh-sentence-lean-fragment-criterion-check/checker.py 改成，改动处标 [新]。加进来的是 rh-sentence-level-functions.md 第 2 节的规则：
  层函数 Type<l>：level、nf、le（线性式比较，加上语境里 m <= n 形的假设与 rk 的上界），sup 先设法消去变元、再跳到 w；
  层数 rk：finite_term、term_ranks（(E-*) 各条，项自己的层数），rk_of；
  限制类型 A|<g>：whnf、sub、check、rank、infer 里各一支。
Nat、Nat.add、Eq、Exists 按标准声明读（nf 与 hyps 用到），检查器不比对，和原来一样。
复核查出两处没有照规则做的地方，归档时补上，标 [补]：层函数的系数必须是自然数（level）；限制类型 A|<g> 里面的 A 先查类型再归约（typed）。
Checker 的两个开关 NAT_COEFFICIENTS、TYPED_INSIDE_RES 默认打开；review/ 里的程序把它们关掉，重现补之前的行为。
"""
from terms import *

MEMO = True


class Reject(Exception):
    """与级无关的错误，或常数级之间的矛盾。"""


class Need(Exception):
    """级变元 var 至少要取 value。"""

    def __init__(self, var, value, why):
        Exception.__init__(self, var, value, why)
        self.var, self.value, self.why = var, value, why


class Ctor:
    def __init__(self, name, fields=(), recs=(), result=lambda ps, ys: []):
        self.name, self.fields, self.recs, self.result = name, list(fields), list(recs), result


class Ind:
    """归纳类型。params: [ps -> 类型]；indices: [(ps, is) -> 类型]；sort: 项 Prop 或 Type g。
    构造子字段: [(ps, ys) -> 类型]；递归字段: ([ (ps, ys, zs) -> 分支类型 ], (ps, ys, zs) -> 指标表)。"""

    def __init__(self, name, params, indices, sort, ctors):
        self.name, self.params, self.indices, self.sort, self.ctors = name, list(params), list(indices), sort, ctors


def tele(kind, fs, body, prefix=()):
    """按 fs（已有变元表 -> 类型）逐个约束，最后接 body(变元表)。"""
    prefix = list(prefix)
    if not fs:
        return body(prefix)
    return _b(kind, fs[0](prefix), lambda x: tele(kind, fs[1:], body, prefix + [x]))


def _b(kind, A, f):
    return pi('x', A, f) if kind == 'Pi' else lam('x', A, f)


class Env:
    def __init__(self):
        self.defs, self.types, self.inds, self.ctors, self.order = {}, {}, {}, {}, []

    # ---- 声明 ----
    def _new(self, name):
        if name in self.types:
            raise Reject('%s 已经声明过' % name)

    def define(self, name, typ, val):
        self._new(name)
        self.types[name], self.defs[name] = typ, val
        self.order.append(('def', name))
        return C(name)

    def axiom(self, name, typ):
        self._new(name)
        self.types[name] = typ
        self.order.append(('ax', name))
        return C(name)

    def inductive(self, ind):
        names = [ind.name] + [c.name for c in ind.ctors]
        for x in names:
            self._new(x)
        if len(set(names)) < len(names):
            raise Reject('%s 的构造子重名' % ind.name)
        if ind.sort[0] not in ('Prop', 'Type'):
            raise Reject('%s 不取值在 Prop 或 Type 中' % ind.name)
        self.inds[ind.name] = ind
        self.types[ind.name] = tele('Pi', ind.params, lambda ps: tele(
            'Pi', [lambda is_, f=f: f(ps, is_) for f in ind.indices], lambda is_: ind.sort))
        for k, c in enumerate(ind.ctors):
            self.ctors[c.name] = (ind, k)
            self.types[c.name] = tele('Pi', ind.params, lambda ps, c=c: self._ctor_type(ind, c, ps))
        self.order.append(('ind', ind.name))
        return C(ind.name)

    def _rec_field(self, ind, ps, ys, r):
        zfs, idx = r
        return tele('Pi', [lambda zs, f=f: f(ps, ys, zs) for f in zfs],
                    lambda zs: app(C(ind.name), *ps, *idx(ps, ys, zs)))

    def _ctor_type(self, ind, c, ps):
        return tele('Pi', [lambda ys, f=f: f(ps, ys) for f in c.fields], lambda ys: tele(
            'Pi', [lambda xs, r=r: self._rec_field(ind, ps, ys, r) for r in c.recs],
            lambda xs: app(C(ind.name), *ps, *c.result(ps, ys))))

    # ---- 递归子的类型 ----
    def rec_type(self, ind, sort):
        def with_params(ps):
            motive = tele('Pi', [lambda is_, f=f: f(ps, is_) for f in ind.indices], lambda is_:
                          arrow(app(C(ind.name), *ps, *is_), sort))
            return pi('C', motive, lambda Cm: with_motive(ps, Cm))

        def minor(ps, Cm, c):
            def ihs(ys, xs):
                fs = []
                for x, (zfs, idx) in zip(xs, c.recs):
                    fs.append(lambda _hs, x=x, zfs=zfs, idx=idx: tele(
                        'Pi', [lambda zs, f=f: f(ps, ys, zs) for f in zfs],
                        lambda zs: app(Cm, *idx(ps, ys, zs), app(x, *zs))))
                return tele('Pi', fs, lambda hs: app(Cm, *c.result(ps, ys), app(C(c.name), *ps, *ys, *xs)))
            return tele('Pi', [lambda ys, f=f: f(ps, ys) for f in c.fields], lambda ys: tele(
                'Pi', [lambda xs, r=r: self._rec_field(ind, ps, ys, r) for r in c.recs],
                lambda xs: ihs(ys, xs)))

        def with_motive(ps, Cm):
            return tele('Pi', [lambda ms, c=c: minor(ps, Cm, c) for c in ind.ctors], lambda ms: tele(
                'Pi', [lambda is_, f=f: f(ps, is_) for f in ind.indices], lambda is_: pi(
                    't', app(C(ind.name), *ps, *is_), lambda t: app(Cm, *is_, t))))

        return tele('Pi', ind.params, with_params)

    def large_elim_ok(self, ind):
        """归纳谓词能否消去到 Type：至多一个构造子，每个非递归字段是证明或原样出现在结果指标里。"""
        if ind.sort != PROP:
            return True
        if len(ind.ctors) == 0:
            return True
        if len(ind.ctors) > 1:
            return False
        c = ind.ctors[0]
        ck = Checker(self, {})
        ctx, ps = {}, []
        for f in ind.params:
            x = fresh('p'); ctx[x[1]] = f(ps); ps.append(x)
        ys = []
        for f in c.fields:
            y = fresh('y'); ctx[y[1]] = f(ps, ys); ys.append(y)
        res = c.result(ps, ys)
        return all(ck.is_prop(ctx, ctx[y[1]]) or y in res for y in ys)


class Checker:
    def __init__(self, env, assign):
        self.env, self.assign, self.where = env, assign, ''
        self.visible = None                      # 已经检查过的声明；None 表示不限制

        self.opaque = frozenset()                # [新] 归约时不展开的定义（只在 lin 里用）
        self.avoid = frozenset()                 # [新] 外层还要取上界的变元（只影响 rk_of 选哪个上界）
        self._hyp, self._memo, self._ranks = {}, {}, {}

    def under(self, names, f, *args):
        """[新] 在约束变元 names 之内算 f(*args)。"""
        old, self.avoid = self.avoid, self.avoid | set(names) if names is not None else frozenset()
        try:
            return f(*args)
        finally:
            self.avoid = old

    def g(self, g):
        return self.assign.get(g, (0, 1)) if isinstance(g, str) else g

    # ---- [新] 层函数 ----
    def lin(self, u):
        """Nat 项的线性式。Nat.add 按标准定义读作加法。"""
        if u[0] == 'rk':
            return lin_make(0, [(('rk', self.whnf(u[1])), 1)])
        h, args = spine(u)
        if h == ('c', 'Nat.add') and len(args) == 2:
            return lin_add(self.lin(args[0]), self.lin(args[1]))
        if h == ('c', 'Nat.zero') and not args:
            return (0, ())
        if h == ('c', 'Nat.succ') and len(args) == 1:
            return lin_add(self.lin(args[0]), (1, ()))
        old, self.opaque = self.opaque, frozenset(['Nat.add'])
        v = self.whnf(u)
        self.opaque = old
        return lin_make(0, [(v, 1)]) if v == u else self.lin(v)

    def nf(self, g):
        """层函数的规范形：每个 Nat 项换成线性式。"""
        out = []
        for c, atoms in g[1]:
            x = (c, ())
            for t, k in atoms:
                x = lin_add(x, self.lin(t), k)
            out.append(x)
        return lv(*out)

    NAT_COEFFICIENTS = True       # [补] 层函数的系数必须是自然数（规则第 2.1 节）
    TYPED_INSIDE_RES = True       # [补] 限制类型里面的项先查类型再归约

    def level(self, ctx, g):
        """层函数的形成条件：各项是 Nat 项，系数是自然数 [补]，值总不小于 1。返回层数式。"""
        if self.NAT_COEFFICIENTS and any(k < 0 for _, atoms in g[1] for _t, k in atoms):
            raise Reject('%s: 层函数的系数是负数' % self.where)
        for _, atoms in g[1]:
            for t, _k in atoms:
                self.check(ctx, t, ('c', 'Nat'))
        n = self.nf(g)
        if not any(lin_low(x) >= 1 for x in n[1]):
            raise Reject('%s: 层函数 %s 可能取 0' % (self.where, show_lv(n)))
        return r_lv(n)

    def hyps(self, ctx):
        """语境里的假设 a <= b，即类型归约成 Exists Nat (fun d => Eq Nat (Nat.add a d) b) 的变元。返回线性式的对。"""
        out = []
        for T in ctx.values():
            if T not in self._hyp:
                self._hyp[T] = self._as_le(T)
            if self._hyp[T]:
                out.append(self._hyp[T])
        return out

    def _as_le(self, T):
        nat = ('c', 'Nat')
        if T[0] not in ('App', 'c'):
            return None
        h, args = spine(self.whnf(T))
        if h != ('c', 'Exists') or len(args) != 2 or args[0] != nat or args[1][0] != 'Lam':
            return None
        d = fresh('d')
        h, eqargs = spine(instantiate(args[1][3], d))
        if h != ('c', 'Eq') or len(eqargs) != 3 or eqargs[0] != nat:
            return None
        h, s = spine(eqargs[1])
        if h != ('c', 'Nat.add') or len(s) != 2 or s[1] != d or d[1] in fv(s[0]) | fv(eqargs[2]):
            return None
        return self.lin(s[0]), self.lin(eqargs[2])

    def uppers(self, ctx, t):
        """Nat 项 t 的上界，每个是线性式的表（读作最大值）。"""
        if t[0] == 'rk':
            for e in self.term_ranks(ctx, t[1]):
                if e[0] in ('k', 'lv') and r_forms(e) != ((0, ((t, 1),)),):
                    yield r_forms(e)
            return
        for a, b in self.hyps(ctx):
            if dict(a[1]).get(t):                          # t + 其余 + c <= b，其余的项不小于 0
                yield ((b[0] - a[0], b[1]),)

    def le_form(self, ctx, x, H, depth):
        if any(lin_dom(x, y) for y in H):
            return True
        if any(self._dom_conv(ctx, x, y) for y in H):
            return True
        if depth == 0:
            return False
        for t, k in x[1]:
            rest = lin_add(x, (0, ((t, k),)), -1)
            for ub in self.uppers(ctx, t):
                if all(self.le_form(ctx, lin_add(rest, u, k), H, depth - 1) for u in ub):
                    return True
        return False

    def _dom_conv(self, ctx, x, y):
        """同 lin_dom，但各项按定义等式比较。"""
        d = dict(y[1])
        for t, k in x[1]:
            for u in d:
                if d[u] >= k and (t == u or (t[0] == 'rk') == (u[0] == 'rk') and self.conv(ctx, t, u) == []):
                    d[u] -= k
                    break
            else:
                return False
        return x[0] <= y[0] + sum(k for t, k in d.items() if t[0] == 'rk')

    def le(self, ctx, e, h, depth=4):
        """有限层数式 e 不超过层函数 h（两边先化规范形）。e 是 phi 时不可比。"""
        if e[0] not in ('k', 'lv'):
            return False
        H = self.nf(h)[1]
        E = self.nf(e)[1] if e[0] == 'lv' else r_forms(e)
        return all(self.le_form(ctx, x, H, depth) for x in E)

    def _drop(self, ctx, x, names, depth):
        """把线性式 x 里含 names 的项换成不含它们的上界；做不到就返回 None。"""
        for t, k in x[1]:
            if fv(t) & names:
                if depth == 0:
                    return None
                rest = lin_add(x, (0, ((t, k),)), -1)
                for ub in self.uppers(ctx, t):
                    out = []
                    for u in ub:
                        y = self._drop(ctx, lin_add(rest, u, k), names, depth - 1)
                        if y is None:
                            break
                        out += y
                    else:
                        return out
                return None
        return [(max(x[0], 0), x[1])]

    def sup(self, ctx, e, names):
        """对变元取上界：先看能不能换成不含这些变元的层函数（弱化以后再取），不能就照 r_sup 跳到 w。"""
        if e[0] == 'lv' and r_fv(e) & set(names):
            out = []
            for x in self.nf(e)[1]:
                y = self._drop(ctx, x, frozenset(names), 4)
                if y is None:
                    return r_sup(e, names)
                out += y
            return r_max(r_lv(lv(*out)))
        return r_sup(e, names)

    # ---- [新] 项的层数 ----
    def finite_term(self, ctx, t):
        """t 的值是否总在 V_w 中：由它的类型看；t 自己是类型时也可以看它的层数。"""
        U = self.whnf(self.infer(ctx, t))
        if U[0] == 'Res':
            return True
        if U[0] == 'Type':
            g = self.g(U[1])
            return is_lv(g) or g <= OMEGA or r_finite(self.rank(ctx, t))
        e = self.rank(ctx, U)
        return e[0] != 'w' or e[1] <= 1

    def prefix(self, ctx, t):
        """t = h a1 .. an 的最短的、层数有限、不含 self.avoid 的真前段。由 (E-App)，t 的层数不超过它的层数。"""
        h, args = spine(t)
        first = 0
        if h[0] == 'rec':                                  # 递归子要先作用到主项
            ind = self.env.inds[h[1]]
            first = len(ind.params) + 1 + len(ind.ctors) + len(ind.indices) + 1
        for i in range(first, len(args)):
            p = app(h, *args[:i])
            if fv(p) & self.avoid:
                return None
            if self.finite_term(ctx, p):
                return p
        return None

    def rk_of(self, ctx, t):
        p = self.prefix(ctx, t) if t[0] == 'App' and fv(t) & self.avoid else None
        return ('lv', ((0, ((('rk', p or t), 1),)),))

    def elt(self, e):
        """(E-Elt)：类型的层数是 e，它的元素的层数。('w', 0) 表示各自有限、没有公共上界。"""
        if e[0] == 'w':
            return r_w(e[1] - 1)
        return r_max(r_k(1), lplus(e, -1)) if e[0] == 'lv' else r_k(max(1, e[1] - 1))

    def major(self, t):
        """t 是结构的投影时返回被投影的项，否则 None。投影写成递归子：一个构造子、没有递归字段，小前提原样交出一个字段。"""
        h, args = spine(t)
        if h[0] != 'rec':
            return None
        ind = self.env.inds[h[1]]
        k = len(ind.params) + 2
        if ind.sort == PROP or ind.indices or len(ind.ctors) != 1 or ind.ctors[0].recs or len(args) != k + 1:
            return None
        ys = [fresh('y') for _ in ind.ctors[0].fields]
        return args[k] if self.whnf(app(args[k - 1], *ys)) in ys else None

    def term_ranks(self, ctx, t):
        """项 t 的层数的几个上界（层数式），(E-*) 各条。"""
        T = self.infer(ctx, t)
        if self.is_prop(ctx, T):
            return [r_k(1)]
        U = self.whnf(T)
        if U == PROP or U[0] == 'Type':
            e, u = self.rank(ctx, t), self.whnf(t)
            p = self.prefix(ctx, u) if u[0] == 'App' and e[0] == 'lv' else None
            m = self.major(u)
            return [e] + ([self.rk_of(ctx, p)] if p else []) + (self.term_ranks(ctx, m) if m else [])     # (E-App)、(E-Proj)
        t, out = self.whnf(t), []
        if U[0] == 'Res' and is_lv(U[2]):                  # (B-E)：写明的界放在最前，取上界时先用它
            out.append(r_lv(self.nf(U[2])))
        if t[0] == 'Lam':                                  # (E-Lam)
            a, x = self.rank(ctx, t[2]), fresh(t[1])
            ctx2 = {**ctx, x[1]: t[2]}
            for b in self.under([x[1]], self.term_ranks, ctx2, instantiate(t[3], x)):
                out.append(r_max(a, r_sigma(self.sup(ctx2, b, [x[1]]))))
        h, args = spine(t)
        if h[0] == 'c' and h[1] in self.env.ctors:         # (E-Mk)：没有递归字段的构造子
            ind, k = self.env.ctors[h[1]]
            n = len(ind.params)
            if not ind.ctors[k].recs and len(args) == n + len(ind.ctors[k].fields):
                out.append(r_max(*[self.term_ranks(ctx, y)[0] for y in args[n:]]))
        if t[0] == 'App':                                  # (E-App)
            p = self.prefix(ctx, t)
            if p:
                out.append(self.rk_of(ctx, p))
            m = self.major(t)
            if m:                                          # (E-Proj)
                out += self.term_ranks(ctx, m)
        if U[0] == 'Res':                                  # (B-E)
            out.append(self.rk_of(ctx, t))
        e = self.elt(self.rank(ctx, T))
        out.append(self.rk_of(ctx, t) if e == r_w(0) else e)
        return sorted(out, key=lambda r: (not r_finite(r), bool(r_fv(r) & self.avoid), r_key(r)))

    # ---- 归约 ----
    def whnf(self, t):
        while True:
            if t[0] == 'Res':                    # [新] Type<g>|<l>：V_g 与 V_l 之交
                A = self.whnf(t[1])
                if A[0] == 'Type':
                    g, l = self.g(A[1]), t[2]
                    if l == OMEGA:
                        return ('Type', OMEGA) if not is_lv(g) and g > OMEGA else A
                    if not is_lv(g) and g >= OMEGA:
                        return ('Type', l)
                return ('Res', A, t[2])
            h, args = spine(t)
            if h[0] == 'Lam' and args:
                t = app(instantiate(h[3], args[0]), *args[1:])
                continue
            if h[0] == 'c' and h[1] in self.env.defs and h[1] not in self.opaque:
                t = app(self.env.defs[h[1]], *args)
                continue
            if h[0] == 'rec':
                t2 = self._iota(h, args)
                if t2 is not None:
                    t = t2
                    continue
            if h == ('c', 'Quot.lift') and len(args) >= 6:
                q, qa = spine(self.whnf(args[5]))
                if q == ('c', 'Quot.mk') and len(qa) == 3:
                    t = app(args[3], qa[2], *args[6:])
                    continue
            return t

    def _iota(self, h, args):
        ind = self.env.inds[h[1]]
        np, nc, ni = len(ind.params), len(ind.ctors), len(ind.indices)
        n = np + 1 + nc + ni + 1
        if len(args) < n:
            return None
        ps, Cm, ms = args[:np], args[np], args[np + 1:np + 1 + nc]
        is_, major, extra = args[np + 1 + nc:n - 1], args[n - 1], args[n:]
        m, margs = spine(self.whnf(major))
        if m[0] == 'c' and m[1] in self.env.ctors and self.env.ctors[m[1]][0] is ind:
            k = self.env.ctors[m[1]][1]
            c = ind.ctors[k]
            ys, xs = margs[np:np + len(c.fields)], margs[np + len(c.fields):]
        elif ind.sort == PROP and nc == 1 and not ind.ctors[0].fields and not ind.ctors[0].recs:
            k, c, ys, xs = 0, ind.ctors[0], [], []        # K 规则
            res = c.result(ps, [])
            if any(self.conv({}, a, b) != [] for a, b in zip(res, is_)):
                return None
        else:
            return None
        hs = []
        for x, (zfs, idx) in zip(xs, c.recs):
            hs.append(tele('Lam', [lambda zs, f=f: f(ps, ys, zs) for f in zfs], lambda zs, x=x, idx=idx: app(
                h, *ps, Cm, *ms, *idx(ps, ys, zs), app(x, *zs))))
        return app(ms[k], *ys, *xs, *hs, *extra)

    # ---- 等式：返回要求相等的级的表，None 表示不相等 ----
    def conv(self, ctx, t, u):
        if t == u:
            return []
        t, u = self.whnf(t), self.whnf(u)
        if t == u:
            return []
        r = self._conv_struct(ctx, t, u)
        if r is not None:
            return r
        try:
            T, U = self.infer(ctx, t), self.infer(ctx, u)
        except Reject:
            return None
        if self.is_prop(ctx, T) and self.is_prop(ctx, U):       # 证明无关
            return self.conv(ctx, T, U)
        return None

    def _conv_struct(self, ctx, t, u):
        if t[0] == 'Type' and u[0] == 'Type':
            if is_lv(t[1]) or is_lv(u[1]):       # [新] 层函数：两边都要 <=；级变元是常数，只能等于值为常数的层函数
                a, b = (self.nf(x[1]) if is_lv(x[1]) else x[1] for x in (t, u))
                ca, cb = ((0, lv_const(x)) if is_lv(x) and lv_const(x) is not None else x for x in (a, b))
                if is_lv(ca) and is_lv(cb):
                    return [] if self.le(ctx, r_lv(a), b) and self.le(ctx, r_lv(b), a) else None
                if is_lv(ca) or is_lv(cb):
                    return None
                return [] if self.g(ca) == self.g(cb) else [(ca, cb)]
            return [] if self.g(t[1]) == self.g(u[1]) else [(t[1], u[1])]
        if t[0] == 'Res' or u[0] == 'Res':       # [新]
            if t[0] != u[0] or not self.same_bound(ctx, t[2], u[2]):
                return None
            return self.conv(ctx, t[1], u[1])
        if t[0] == 'rk' and u[0] == 'rk':        # [新]
            return self.conv(ctx, t[1], u[1])
        if t[0] == u[0] and t[0] in ('Pi', 'Lam'):
            r1 = self.conv(ctx, t[2], u[2])
            if r1 is None:
                return None
            x = fresh(t[1])
            r2 = self.conv({**ctx, x[1]: t[2]}, instantiate(t[3], x), instantiate(u[3], x))
            return None if r2 is None else r1 + r2
        if t[0] == 'Lam' or u[0] == 'Lam':                       # 函数 η：定义域也要相等
            if u[0] == 'Lam':
                t, u = u, t
            if u[0] in ('Pi', 'Type', 'Prop'):
                return None
            try:
                U = self.whnf(self.infer(ctx, u))
            except Reject:
                return None
            r1 = self.conv(ctx, t[2], U[2]) if U[0] == 'Pi' else None
            if r1 is None:
                return None
            x = fresh(t[1])
            r2 = self.conv({**ctx, x[1]: t[2]}, instantiate(t[3], x), app(u, x))
            return None if r2 is None else r1 + r2
        (h, a), (k, b) = spine(t), spine(u)
        if len(a) != len(b) or not a and h != k:
            return None
        if h[0] == 'rec' and k[0] == 'rec':
            if h[1] != k[1] or h[2][0] != k[2][0]:
                return None
            out = self.conv(ctx, h[2], k[2])
        elif h == k:
            out = []
        else:
            return None
        for x, y in zip(a, b):
            r = self.conv(ctx, x, y)
            if r is None:
                return None
            out = out + r
        return out

    def same_bound(self, ctx, l, m):
        return l == m if OMEGA in (l, m) else self.le(ctx, r_lv(l), m) and self.le(ctx, r_lv(m), l)

    # ---- 级的要求 ----
    def need(self, ctx, e, hi_g, why):
        """[新] 层数式 e <= 级 hi_g。hi_g 是层函数（或写定的有限级）时逐式比较；其余照旧，比较 r_floor。"""
        h = self.g(hi_g)
        if is_lv(h) or e[0] == 'lv' and h[0] == 0:
            n = self.nf(h) if is_lv(h) else lv((h[1], ()))
            if self.le(ctx, e, n):
                return
            if is_lv(h):
                raise Reject('%s: %s，但标注是层函数 %s' % (self.where, why, show_lv(n)))
        self.need_le(r_floor(e), hi_g, why)

    def need_le(self, lo, hi_g, why):
        """常数级 lo <= 级 hi_g，否则提高变元。"""
        if lo <= self.g(hi_g):
            return
        if isinstance(hi_g, str):
            raise Need(hi_g, lo, '%s: %s' % (self.where, why))
        raise Reject('%s: %s，但标注固定为 %s' % (self.where, why, show_grade(hi_g)))

    def need_eq(self, pairs, why):
        for a, b in pairs:
            x, y = self.g(a), self.g(b)
            if x < y:
                self.need_le(y, a, why)
            elif y < x:
                self.need_le(x, b, why)

    def sub(self, ctx, T, U, why):
        """T <= U；余域协变，定义域相等。"""
        T, U = self.whnf(T), self.whnf(U)
        if U[0] == 'Res':                        # [新] (B-S)：T 的元素的层数有界，或 T 自己是限制类型
            if not self.sub(ctx, T[1] if T[0] == 'Res' else T, U[1], why):
                return False
            if T[0] == 'Res' and (U[2] == OMEGA or T[2] != OMEGA and self.le(ctx, r_lv(T[2]), U[2])):
                return True
            e = self.elt(self.rank(ctx, T))
            return r_finite(e) or e == r_w(0) if U[2] == OMEGA else self.le(ctx, e, U[2])
        if T[0] == 'Res':
            T = self.whnf(T[1])
        if T[0] == 'Type' and U[0] == 'Type':
            lo = self.g(T[1])
            self.need(ctx, r_lv(self.nf(lo)) if is_lv(lo) else r_w(0) if lo == OMEGA else r_of_grade(lo), U[1], why)
            return True
        if T[0] == 'Pi' and U[0] == 'Pi':
            r = self.conv(ctx, T[2], U[2])
            if r is None:
                return False
            self.need_eq(r, why + '（定义域）')
            x = fresh(T[1])
            return self.sub({**ctx, x[1]: T[2]}, instantiate(T[3], x), instantiate(U[3], x), why)
        r = self.conv(ctx, T, U)
        if r is None:
            return False
        self.need_eq(r, why)
        return True

    # ---- 是否命题 ----
    def is_prop(self, ctx, T):
        T = self.whnf(T)
        while T[0] == 'Res':
            T = self.whnf(T[1])
        if T[0] in ('Prop', 'Type', 'Lam'):
            return False
        if T[0] == 'Pi':
            x = fresh(T[1])
            return self.is_prop({**ctx, x[1]: T[2]}, instantiate(T[3], x))
        h, args = spine(T)
        if h[0] == 'c' and h[1] in self.env.inds:
            return self.env.inds[h[1]].sort == PROP
        return self.whnf(self.infer(ctx, T)) == PROP

    # ---- 归约与使用以前的检查 ----
    def known(self, name):
        if self.visible is not None and name not in self.visible:
            raise Reject('%s: 用到还没有声明的 %s' % (self.where, name))

    def typed(self, ctx, T):
        """先查类型、再归约：没有类型的项归约以后可能看不出毛病。"""
        if self.TYPED_INSIDE_RES and T[0] == 'Res':
            self.typed(ctx, T[1])     # [补]
        if T[0] in ('App', 'c', 'rec'):
            self.infer(ctx, T)

    def arity(self, name, args, n):
        if len(args) != n:
            raise Reject('%s: %s 没有充分作用' % (self.where, name))

    # ---- 层数 ----
    def rank(self, ctx, T):
        """类型 T 的层数式。[新] 同 memo，只为省时间；结果还与 avoid 有关。"""
        if self.opaque or not MEMO:
            return self._rank(ctx, T)
        key = (T, tuple(ctx), self.avoid)
        if key not in self._ranks:
            self._ranks[key] = self._rank(ctx, T)
        return self._ranks[key]

    def _rank(self, ctx, T):
        self.typed(ctx, T)
        T = self.whnf(T)
        if T == PROP:
            return r_k(1)
        if T[0] == 'Type':
            g = self.g(T[1])
            if is_lv(g):                         # [新] (V-S)
                return r_succ(self.level(ctx, g))
            return r_succ(r_k(g[1]) if g[0] == 0 else r_w(g[1]))
        if T[0] == 'Res':                        # [新] (B-R)
            e = self.rank(ctx, T[1])
            b = r_w(1) if T[2] == OMEGA else r_succ(self.level(ctx, T[2]))
            return e if not r_finite(b) and (r_finite(e) or e[1] <= 1) or r_finite(e) and self.le(ctx, e, lv(*r_forms(b))) else b
        if T[0] == 'Pi':
            a = self.rank(ctx, T[2])
            x = fresh(T[1])
            ctx2, B = {**ctx, x[1]: T[2]}, instantiate(T[3], x)
            b = self.under([x[1]], self.rank, ctx2, B)
            if self.is_prop(ctx2, B):
                return r_k(1)
            return r_max(r_succ(a), r_sharp(self.sup(ctx2, b, [x[1]])))
        h, args = spine(T)
        if h[0] == 'c' and h[1] in self.env.inds:
            ind = self.env.inds[h[1]]
            self.arity(h[1], args, len(ind.params) + len(ind.indices))
            self.infer(ctx, T)
            if ind.sort == PROP:
                return r_k(1)
            return self.ind_rank(ctx, ind, args[:len(ind.params)])
        if h == ('c', 'Quot'):
            self.arity('Quot', args, 2)
            self.infer(ctx, T)
            return self.rank(ctx, args[0])
        S = self.whnf(self.infer(ctx, T))
        if S == PROP:
            return r_k(1)
        if S[0] != 'Type':
            raise Reject('%s: 不是类型：%s' % (self.where, show(T)))
        g = self.g(S[1])
        if is_lv(g):                             # [新] (V-E)
            return self.level(ctx, g)
        # [新] 原来是 r_phi(fv(T))，即 (R-Ew)；(K-E) 记得更细：层数就是 rk T，自由变元相同，取上界时一样跳到 w
        return self.rk_of(ctx, T) if g == OMEGA else r_of_grade(g)

    def ind_rank(self, ctx, ind, ps):
        """(R-I)：代入参数以后计算。"""
        ell, z, branching = r_k(1), r_k(1), False
        for c in ind.ctors:
            ctx2, ys, names = dict(ctx), [], []
            for f in c.fields:
                Y = f(ps, ys)
                ell = r_max(ell, self.sup(ctx2, self.under(names, self.rank, ctx2, Y), names))
                y = fresh('y')
                ctx2[y[1]] = Y
                ys.append(y)
                names.append(y[1])
            for zfs, _ in c.recs:
                ctx3, zs, names3 = dict(ctx2), [], list(names)
                for f in zfs:
                    branching = True
                    Z = f(ps, ys, zs)
                    z = r_max(z, self.sup(ctx3, self.under(names3, self.rank, ctx3, Z), names3))
                    x = fresh('z')
                    ctx3[x[1]] = Z
                    zs.append(x)
                    names3.append(x[1])
        if not branching:
            return r_sigma(ell)
        return r_max(r_k(2), r_succ(r_sigma(z)), r_sharp(ell))

    # ---- 类型 ----
    def memo(self, key, f, *args):
        """[新] 只为省时间：同一个项在同一个语境里只查一次。变元名不重复，名字就定下类型；只记成功的结果，级的赋值在一轮里不变。"""
        if self.opaque or not MEMO:
            return self.under(None, f, *args)
        if key not in self._memo:
            self._memo[key] = self.under(None, f, *args)
        return self._memo[key]

    def infer(self, ctx, t):
        return self.memo((t, tuple(ctx)), self._infer, ctx, t)

    def _infer(self, ctx, t):
        k = t[0]
        if k == 'v':
            if t[1] not in ctx:
                raise Reject('%s: 自由变元 %s 不在语境中' % (self.where, t[1]))
            return ctx[t[1]]
        if k == 'c':
            self.known(t[1])
            return self.env.types[t[1]]
        if k == 'rec':
            self.known(t[1])
            if t[2][0] not in ('Prop', 'Type'):
                raise Reject('%s: %s 的动机不取值在 Prop 或 Type 中' % (self.where, t[1]))
            ind = self.env.inds[t[1]]
            if t[2] != PROP and not self.env.large_elim_ok(ind):
                raise Reject('%s: %s 只能消去到 Prop' % (self.where, t[1]))
            return self.env.rec_type(ind, t[2])
        if k == 'rk':                            # [新] (K-F)
            if not self.finite_term(ctx, t[1]):
                raise Reject('%s: rk 只给层数有限的项：%s' % (self.where, show(t[1])))
            return ('c', 'Nat')
        if k == 'App':
            F = self.whnf(self.infer(ctx, t[1]))
            while F[0] == 'Res':                 # [新] (B-E)
                F = self.whnf(F[1])
            if F[0] != 'Pi':
                raise Reject('%s: 不是函数：%s' % (self.where, show(t[1])))
            self.check(ctx, t[2], F[2])
            return instantiate(F[3], t[2])
        if k == 'Lam':
            self.rank(ctx, t[2])
            x = fresh(t[1])
            B = self.infer({**ctx, x[1]: t[2]}, instantiate(t[3], x))
            return ('Pi', t[1], t[2], abstract(B, x[1]))
        if k in ('Prop', 'Type', 'Pi', 'Res'):
            e = self.rank(ctx, t)
            return PROP if k in ('Pi', 'Res') and self.is_prop(ctx, t) else Ty(e if e[0] == 'lv' else r_floor(e))
        raise Reject('infer: ' + repr(t))

    def is_type_term(self, t):
        t = self.whnf(t)
        h, _ = spine(t)
        return t[0] in ('Prop', 'Type', 'Pi', 'Res') or h == ('c', 'Quot') or h[0] == 'c' and h[1] in self.env.inds

    def check(self, ctx, t, T):
        return self.memo((t, T, tuple(ctx)), self._check, ctx, t, T)

    def _check(self, ctx, t, T):
        T = self.whnf(T)
        if T[0] == 'Type':                       # (T-S)、(T-Sω)
            e = self.rank(ctx, t)
            if is_lv(T[1]) and r_finite(e) and self.le(ctx, self.rk_of(ctx, t), T[1]):
                return                           # [新] (K-E)：t 的层数就是 rk t
            self.need(ctx, e, T[1], '%s 的层数是 %s' % (show(self.whnf(t)), show_rank(e)))
            return
        if T[0] == 'Res':                        # [新] (B-I)：t 自己的层数有限，或不超过所写的层函数
            self.check(ctx, t, T[1])
            es = self.term_ranks(ctx, t)
            if any(r_finite(e) if T[2] == OMEGA else self.le(ctx, e, T[2]) for e in es):
                return
            raise Reject('%s: %s 的层数是 %s，不满足 %s' % (self.where, show(t), show_rank(es[0]), show_grade(T[2])))
        if T[0] == 'Pi' and t[0] == 'Lam':
            self.rank(ctx, t[2])
            r = self.conv(ctx, t[2], T[2])
            if r is None:
                raise Reject('%s: 定义域不同：%s 与 %s' % (self.where, show(t[2]), show(T[2])))
            self.need_eq(r, '定义域相等')
            x = fresh(t[1])
            self.check({**ctx, x[1]: T[2]}, instantiate(t[3], x), instantiate(T[3], x))
            return
        T0 = self.infer(ctx, t)
        if not self.sub(ctx, T0, T, '%s 用作 %s' % (show(t), show(T))):
            raise Reject('%s: 类型不符：%s\n   有 %s\n   要 %s' % (self.where, show(t), show(T0), show(T)))

    # ---- 声明 ----
    def fits(self, ctx, terms, fs, ps):
        """指标表 terms 逐个属于指标类型。"""
        self.arity('指标表', terms, len(fs))
        for k, (t, f) in enumerate(zip(terms, fs)):
            self.check(ctx, t, f(ps, terms[:k]))

    def block(self, ctx, ind, ps):
        """(R-I) 的前提。这时 ind 自己还不可用，所以下面各项提到它就被 known 拒绝。
        字段与分支的写法 (ps, ys)、(ps, ys, zs) 里本来就没有递归字段。"""
        for c in ind.ctors:
            self.where = c.name
            ctx2, ys = dict(ctx), []
            for f in c.fields:
                Y, y = f(ps, ys), fresh('y')
                self.rank(ctx2, Y)
                ctx2[y[1]] = Y
                ys.append(y)
            for zfs, idx in c.recs:
                ctx3, zs = dict(ctx2), []
                for f in zfs:
                    Z, z = f(ps, ys, zs), fresh('z')
                    self.rank(ctx3, Z)
                    ctx3[z[1]] = Z
                    zs.append(z)
                self.fits(ctx3, idx(ps, ys, zs), ind.indices, ps)
            self.fits(ctx2, c.result(ps, ys), ind.indices, ps)
        self.where = ind.name

    def declare(self, name):
        if self.visible is not None:
            self.visible.add(name)

    def check_decl(self, d):
        kind, name = d
        self.where = name
        env = self.env
        if kind == 'ind':
            ind = env.inds[name]
            ctx, ps = {}, []
            for f in ind.params:
                P = f(ps)
                self.rank(ctx, P)
                x = fresh('p')
                ctx[x[1]] = P
                ps.append(x)
            ctx1, is_ = dict(ctx), []
            for f in ind.indices:
                X = f(ps, is_)
                self.rank(ctx1, X)
                x = fresh('i')
                ctx1[x[1]] = X
                is_.append(x)
            self.block(ctx, ind, ps)
            if ind.sort[0] == 'Type':
                e = self.ind_rank(ctx, ind, ps)
                self.need_le(r_floor(e), ind.sort[1], '归纳类型 %s 的层数是 %s' % (name, show_rank(e)))
            self.declare(name)
            for c in ind.ctors:
                self.where = c.name
                self.rank({}, env.types[c.name])
                self.declare(c.name)
            return
        self.rank({}, env.types[name])
        if kind == 'def':
            self.check({}, env.defs[name], env.types[name])
        self.declare(name)


def solve(env, bound=24, trace=False):
    """返回 (赋值, None) 或 (None, 理由)。"""
    assign, reasons, jumps = {}, {}, 0
    while True:
        ck = Checker(env, assign)
        ck.visible = set()
        try:
            for d in env.order:
                ck.check_decl(d)
            return assign, None
        except Need as n:
            new = n.value
            reasons.setdefault(n.var, []).append(n.why)
            if new[0] == 0 and new[1] > bound:
                new = OMEGA                          # 有限部分有正圈，跳到 omega
                jumps += 1
            elif new[0] == 1 and new[1] > bound:
                return None, 'Type 变元 ?%s 在 w 以上仍有正圈；最后的要求：%s' % (n.var, n.why)
            if trace:
                print('  ?%s >= %s   (%s)' % (n.var, show_grade(new), n.why))
            assign[n.var] = new
        except Reject as r:
            return None, str(r)
