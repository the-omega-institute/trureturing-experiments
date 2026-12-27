"""带级演算的玩具检查器：类型检查 + 层数计算 + 级变元的最小解。只用标准库。

章节号指 rh-sentence-lean-fragment-criterion.md。
第 3 节的规则：rank 实现 (R-*)；check 对 Type<g> 用 (T-S)(T-Sω)；conv 是带标注的等式检查；
block 是 (R-I) 的前提：字段、分支、指标在加入这个归纳类型以前就要通过，所以它不能提到自己（严格正性）；
known 保证声明只用到前面的声明；typed 保证先查类型、再归约。
solve 是命题 7.1 的单调迭代（从最小值起，越界就跳到 omega，再越界就拒绝）。
没有实现：互递归与嵌套归纳类型、投影与结构 η、字面量、固定清单的比对、(X1)–(X4)。
Env.axiom 不查是不是三条公理之一：测试用它写局部假设。
这是说明规则用的玩具，不能拿来检查真实的证明。
"""
from terms import *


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

    def g(self, g):
        return self.assign.get(g, (0, 1)) if isinstance(g, str) else g

    # ---- 归约 ----
    def whnf(self, t):
        while True:
            h, args = spine(t)
            if h[0] == 'Lam' and args:
                t = app(instantiate(h[3], args[0]), *args[1:])
                continue
            if h[0] == 'c' and h[1] in self.env.defs:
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
            return [] if self.g(t[1]) == self.g(u[1]) else [(t[1], u[1])]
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

    # ---- 级的要求 ----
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
        if T[0] == 'Type' and U[0] == 'Type':
            self.need_le(self.g(T[1]), U[1], why)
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
        if T[0] in ('App', 'c', 'rec'):
            self.infer(ctx, T)

    def arity(self, name, args, n):
        if len(args) != n:
            raise Reject('%s: %s 没有充分作用' % (self.where, name))

    # ---- 层数 ----
    def rank(self, ctx, T):
        self.typed(ctx, T)
        T = self.whnf(T)
        if T == PROP:
            return r_k(1)
        if T[0] == 'Type':
            g = self.g(T[1])
            return r_succ(r_k(g[1]) if g[0] == 0 else r_w(g[1]))
        if T[0] == 'Pi':
            a = self.rank(ctx, T[2])
            x = fresh(T[1])
            ctx2, B = {**ctx, x[1]: T[2]}, instantiate(T[3], x)
            b = self.rank(ctx2, B)
            if self.is_prop(ctx2, B):
                return r_k(1)
            return r_max(r_succ(a), r_sharp(r_sup(b, [x[1]])))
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
        return r_phi(fv(T)) if g == OMEGA else r_of_grade(g)

    def ind_rank(self, ctx, ind, ps):
        """(R-I)：代入参数以后计算。"""
        ell, z, branching = r_k(1), r_k(1), False
        for c in ind.ctors:
            ctx2, ys, names = dict(ctx), [], []
            for f in c.fields:
                Y = f(ps, ys)
                ell = r_max(ell, r_sup(self.rank(ctx2, Y), names))
                y = fresh('y')
                ctx2[y[1]] = Y
                ys.append(y)
                names.append(y[1])
            for zfs, _ in c.recs:
                ctx3, zs, names3 = dict(ctx2), [], list(names)
                for f in zfs:
                    branching = True
                    Z = f(ps, ys, zs)
                    z = r_max(z, r_sup(self.rank(ctx3, Z), names3))
                    x = fresh('z')
                    ctx3[x[1]] = Z
                    zs.append(x)
                    names3.append(x[1])
        if not branching:
            return r_sigma(ell)
        return r_max(r_k(2), r_succ(r_sigma(z)), r_sharp(ell))

    # ---- 类型 ----
    def infer(self, ctx, t):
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
        if k == 'App':
            F = self.whnf(self.infer(ctx, t[1]))
            if F[0] != 'Pi':
                raise Reject('%s: 不是函数：%s' % (self.where, show(t[1])))
            self.check(ctx, t[2], F[2])
            return instantiate(F[3], t[2])
        if k == 'Lam':
            self.rank(ctx, t[2])
            x = fresh(t[1])
            B = self.infer({**ctx, x[1]: t[2]}, instantiate(t[3], x))
            return ('Pi', t[1], t[2], abstract(B, x[1]))
        if k in ('Prop', 'Type', 'Pi'):
            e = self.rank(ctx, t)
            return PROP if k == 'Pi' and self.is_prop(ctx, t) else Ty(r_floor(e))
        raise Reject('infer: ' + repr(t))

    def is_type_term(self, t):
        t = self.whnf(t)
        h, _ = spine(t)
        return t[0] in ('Prop', 'Type', 'Pi') or h == ('c', 'Quot') or h[0] == 'c' and h[1] in self.env.inds

    def check(self, ctx, t, T):
        T = self.whnf(T)
        if T[0] == 'Type':                       # (T-S)、(T-Sω)
            e = self.rank(ctx, t)
            self.need_le(r_floor(e), T[1], '%s 的层数是 %s' % (show(self.whnf(t)), show_rank(e)))
            return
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
