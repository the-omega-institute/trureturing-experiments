"""小类型检查器的内核部分（只用 Python 标准库）。

理论：Π 类型（非直谓的 Prop，宇宙不累积）＋下列归纳类型及其递归子。
定义等式只有三种：
  beta   (fun x => b) a  ~>  b[a/x]
  delta  展开 def（theorem 不展开）
  iota   递归子作用在构造子上
没有函数的 eta，没有结构体的 eta，没有定义的证明无关性，没有 K 式归约，没有字面量。
需要对照时可以打开开关 ETA、PROOF_IRREL（默认都关）。
所以这里接受的项都落在 Lean 4 类型论的一个真子集里；没有任何公理入口。

项（de Bruijn 下标）：
  ('v', i)  ('s', n)  ('pi', x, ic, A, B)  ('lam', x, ic, b)  ('app', f, a, ic)
  ('c', name)  ('let', x, A, v, b)  ('m', k)          # 'm' 只在细化阶段出现，内核拒绝
Sort n：0 = Prop，1 = Type，2 = Type 1，3 = Type 2。ic 为 True 表示隐式参数（内核忽略）。
"""

ETA = False
PROOF_IRREL = False
STATS = {"eta": 0, "pi": 0, "conv": 0}


class KernelError(Exception):
    pass


class VSort:
    __slots__ = ("n",)

    def __init__(self, n):
        self.n = n


class VPi:
    __slots__ = ("x", "ic", "dom", "env", "body")

    def __init__(self, x, ic, dom, env, body):
        self.x, self.ic, self.dom, self.env, self.body = x, ic, dom, env, body


class VLam:
    __slots__ = ("x", "ic", "env", "body")

    def __init__(self, x, ic, env, body):
        self.x, self.ic, self.env, self.body = x, ic, env, body


class VNe:
    """中性项。head = ('l', level) | ('c', 常量名) | ('m', 元变量编号)。"""

    __slots__ = ("head", "sp", "red")          # red：缓存 iota 归约的结果（只有真的归约了才缓存）

    def __init__(self, head, sp):
        self.head, self.sp, self.red = head, sp, None


class VDef:
    """def 的（未展开的）应用；th 缓存展开结果。"""

    __slots__ = ("name", "sp", "th")

    def __init__(self, name, sp):
        self.name, self.sp, self.th = name, sp, None


class Entry:
    __slots__ = ("kind", "ty", "tyv", "tm", "tmv", "height")

    def __init__(self, kind, ty, tyv, tm=None, tmv=None, height=0):
        self.kind, self.ty, self.tyv, self.tm, self.tmv, self.height = kind, ty, tyv, tm, tmv, height


SIG = {}          # name -> Entry；kind: prim | def | thm
METAS = []        # 细化阶段的元变量解（值或 None）；内核复核时必须没有
RECS = {}         # 递归子名 -> (总参数个数, 主前提位置, {构造子: (构造子参数个数, 规则)})


# ---------------------------------------------------------------- 归约
def ev(env, t):
    k = t[0]
    if k == "v":
        i = t[1]
        while i:
            env = env[1]
            i -= 1
        return env[0]
    if k == "app":
        return vapp(ev(env, t[1]), ev(env, t[2]), t[3])
    if k == "c":
        e = SIG[t[1]]
        if e.kind == "def":
            return VDef(t[1], ())
        return VNe(("c", t[1]), ())
    if k == "lam":
        return VLam(t[1], t[2], env, t[3])
    if k == "pi":
        return VPi(t[1], t[2], ev(env, t[3]), env, t[4])
    if k == "s":
        return VSort(t[1])
    if k == "let":
        return ev((ev(env, t[3]), env), t[4])
    if k == "m":
        s = METAS[t[1]]
        return s if s is not None else VNe(("m", t[1]), ())
    raise KernelError("bad term %r" % (k,))


def inst(f, a):
    """VPi / VLam 的闭包代入 a。"""
    return ev((a, f.env), f.body)


def vapp(f, a, ic=False):
    t = type(f)
    if t is VLam:
        return ev((a, f.env), f.body)
    if t is VNe:
        return VNe(f.head, f.sp + ((a, ic),))
    if t is VDef:
        return VDef(f.name, f.sp + ((a, ic),))
    raise KernelError("application of a non-function value")


def vapps(f, args):
    for a in args:
        f = vapp(f, a)
    return f


def unfold(v):
    if v.th is None:
        r = SIG[v.name].tmv
        for a, ic in v.sp:
            r = vapp(r, a, ic)
        v.th = r
    return v.th


def iota(v):
    """v 是 VNe。若头是递归子且主前提归约到构造子，返回归约结果，否则 None。"""
    if v.red is not None:
        return v.red
    if v.head[0] != "c":
        return None
    r = RECS.get(v.head[1])
    if r is None:
        return None
    arity, major, rules = r
    if len(v.sp) < arity:
        return None
    m = whnf(v.sp[major][0])
    if type(m) is VNe and m.head[0] == "c":
        rule = rules.get(m.head[1])
        if rule is not None and len(m.sp) == rule[0]:
            res = rule[1]([x for x, _ in v.sp[:arity]], [x for x, _ in m.sp])
            for a, ic in v.sp[arity:]:
                res = vapp(res, a, ic)
            v.red = res
            return res
    return None


def whnf(v):
    while True:
        t = type(v)
        if t is VDef:
            v = unfold(v)
        elif t is VNe:
            if v.head[0] == "m":
                s = METAS[v.head[1]]
                if s is None:
                    return v
                for a, ic in v.sp:
                    s = vapp(s, a, ic)
                v = s
                continue
            r = iota(v)
            if r is None:
                return v
            v = r
        else:
            return v


def lvl(k):
    return VNe(("l", k), ())


def quote(l, v):
    t = type(v)
    if t is VNe:
        h = v.head
        if h[0] == "m" and METAS[h[1]] is not None:
            s = METAS[h[1]]
            for a, ic in v.sp:
                s = vapp(s, a, ic)
            return quote(l, s)
        if h[0] == "l":
            r = ("v", l - 1 - h[1])
        elif h[0] == "c":
            r = ("c", h[1])
        else:
            r = ("m", h[1])
        for a, ic in v.sp:
            r = ("app", r, quote(l, a), ic)
        return r
    if t is VDef:
        r = ("c", v.name)
        for a, ic in v.sp:
            r = ("app", r, quote(l, a), ic)
        return r
    if t is VSort:
        return ("s", v.n)
    if t is VPi:
        return ("pi", v.x, v.ic, quote(l, v.dom), quote(l + 1, inst(v, lvl(l))))
    if t is VLam:
        return ("lam", v.x, v.ic, quote(l + 1, inst(v, lvl(l))))
    raise KernelError("quote")


# ---------------------------------------------------------------- 定义等式
def conv_sp(l, s1, s2, tys=None):
    if len(s1) != len(s2):
        return False
    for (a, _), (b, _) in zip(s1, s2):
        if not conv(l, a, b, tys):
            return False
    return True


def conv(l, a, b, tys=None):
    """tys：上下文中各层变量的类型（值），只在 PROOF_IRREL 打开时使用。"""
    STATS["conv"] += 1
    a0, b0 = a, b
    if _conv(l, a, b, tys):
        return True
    if PROOF_IRREL and tys is not None:
        try:
            ta = infer((l, None, tys), quote(l, a0), values=True)
            sa = whnf(infer((l, None, tys), quote(l, ta), values=True))
            if type(sa) is VSort and sa.n == 0:
                tb = infer((l, None, tys), quote(l, b0), values=True)
                if _conv(l, ta, tb, tys):
                    STATS["pi"] += 1
                    return True
        except KernelError:
            return False
    return False


def _conv(l, a, b, tys):
    while True:
        if a is b:
            return True
        ta, tb = type(a), type(b)
        da, db = ta is VDef, tb is VDef
        if da and db:
            if a.name == b.name and conv_sp(l, a.sp, b.sp, tys):
                return True
            ha, hb = SIG[a.name].height, SIG[b.name].height
            if ha > hb:
                a = unfold(a)
            elif hb > ha:
                b = unfold(b)
            else:
                a, b = unfold(a), unfold(b)
            continue
        if da:
            a = unfold(a)
            continue
        if db:
            b = unfold(b)
            continue
        if ta is VNe:
            r = iota(a)
            if r is not None:
                a = r
                continue
        if tb is VNe:
            r = iota(b)
            if r is not None:
                b = r
                continue
        break
    if ta is VSort and tb is VSort:
        return a.n == b.n
    if ta is VPi and tb is VPi:
        if not conv(l, a.dom, b.dom, tys):
            return False
        x = lvl(l)
        return conv(l + 1, inst(a, x), inst(b, x), None if tys is None else tys + (a.dom,))
    if ta is VLam and tb is VLam:
        x = lvl(l)
        return conv(l + 1, inst(a, x), inst(b, x), None)
    if ta is VNe and tb is VNe:
        return a.head == b.head and conv_sp(l, a.sp, b.sp, tys)
    if ETA and (ta is VLam or tb is VLam) and (ta in (VLam, VNe)) and (tb in (VLam, VNe)):
        x = lvl(l)
        r = conv(l + 1, vapp(a, x), vapp(b, x), None)
        if r:
            STATS["eta"] += 1
        return r
    return False


# ---------------------------------------------------------------- 类型检查
# 上下文 ctx = (l, env, tys)：l 为长度；env 为求值环境（链表）；tys 为类型值的元组，按层编号
EMPTY = (0, None, ())


def bind(ctx, dom):
    l, env, tys = ctx
    return (l + 1, (lvl(l), env), tys + (dom,))


def bind_def(ctx, dom, val):
    l, env, tys = ctx
    return (l + 1, (val, env), tys + (dom,))


def _env_of(l):
    env = None
    for k in range(l):
        env = (lvl(k), env)
    return env


def infer_sort(ctx, A):
    s = whnf(infer(ctx, A))
    if type(s) is not VSort:
        raise KernelError("expected a type")
    return s.n


def infer(ctx, t, values=False):
    if values and ctx[1] is None and ctx[0]:
        ctx = (ctx[0], _env_of(ctx[0]), ctx[2])
    k = t[0]
    l, env, tys = ctx
    if k == "v":
        return tys[l - 1 - t[1]]
    if k == "c":
        return SIG[t[1]].tyv
    if k == "app":
        tf = whnf(infer(ctx, t[1]))
        if type(tf) is not VPi:
            raise KernelError("application of a non-function")
        check(ctx, t[2], tf.dom)
        return inst(tf, ev(env, t[2]))
    if k == "pi":
        sa = infer_sort(ctx, t[3])
        sb = infer_sort(bind(ctx, ev(env, t[3])), t[4])
        return VSort(0 if sb == 0 else max(sa, sb))
    if k == "s":
        return VSort(t[1] + 1)
    if k == "let":
        infer_sort(ctx, t[2])
        A = ev(env, t[2])
        check(ctx, t[3], A)
        return infer(bind_def(ctx, A, ev(env, t[3])), t[4])
    if k == "lam":
        raise KernelError("cannot infer the type of a lambda")
    raise KernelError("unexpected term %r" % (k,))


def check(ctx, t, T):
    k = t[0]
    l, env, tys = ctx
    if k == "lam":
        T = whnf(T)
        if type(T) is not VPi:
            raise KernelError("lambda against a non-Pi type")
        check(bind(ctx, T.dom), t[3], inst(T, lvl(l)))
        return
    if k == "let":
        infer_sort(ctx, t[2])
        A = ev(env, t[2])
        check(ctx, t[3], A)
        check(bind_def(ctx, A, ev(env, t[3])), t[4], T)
        return
    T1 = infer(ctx, t)
    if not conv(l, T1, T, tys):
        raise KernelError("type mismatch")


def consts(t, acc):
    k = t[0]
    if k == "c":
        acc.add(t[1])
    elif k == "app":
        consts(t[1], acc)
        consts(t[2], acc)
    elif k == "pi":
        consts(t[3], acc)
        consts(t[4], acc)
    elif k == "lam":
        consts(t[3], acc)
    elif k == "let":
        for i in (2, 3, 4):
            consts(t[i], acc)
    elif k == "m":
        raise KernelError("metavariable left in a term")
    return acc


def declare_prim(name, ty):
    """只供前言使用：登记归纳类型、构造子、递归子的类型。"""
    if name in SIG:
        raise KernelError("duplicate " + name)
    consts(ty, set())
    infer_sort(EMPTY, ty)
    SIG[name] = Entry("prim", ty, ev(None, ty))


def declare(kind, name, ty, tm):
    """登记 def（可展开）或 thm（不可展开）；先完整检查类型。"""
    if name in SIG:
        raise KernelError("duplicate " + name)
    cs = consts(ty, set()) | consts(tm, set())
    for c in cs:
        if c not in SIG:
            raise KernelError("unknown constant " + c)
    infer_sort(EMPTY, ty)
    tyv = ev(None, ty)
    check(EMPTY, tm, tyv)
    h = 1 + max([SIG[c].height for c in consts(tm, set())] or [0])
    SIG[name] = Entry(kind, ty, tyv, tm, ev(None, tm), h)


# ---------------------------------------------------------------- iota 规则
def _self(rec, a, major):
    return VNe(("c", rec), tuple((x, False) for x in a[:-1]) + ((major, False),))


def _nat(rec):
    # 参数：P z s n
    RECS[rec] = (4, 3, {
        "zero": (0, lambda a, c: a[1]),
        "succ": (1, lambda a, c: vapps(a[2], [c[0], _self(rec, a, c[0])])),
    })


for _r in ("Nat.ind", "Nat.rec", "Nat.recT"):
    _nat(_r)
for _r in ("Bool.ind", "Bool.rec", "Bool.recT"):          # P f t b
    RECS[_r] = (4, 3, {"false": (0, lambda a, c: a[1]), "true": (0, lambda a, c: a[2])})
for _r in ("Prod.ind", "Prod.rec", "Prod.recT"):          # {A B} P f t；pair {A B} a b
    RECS[_r] = (5, 4, {"pair": (4, lambda a, c: vapps(a[3], [c[2], c[3]]))})
for _r in ("Sigma.ind", "Sigma.rec"):                     # {A B} P f t；mk {A B} a b
    RECS[_r] = (5, 4, {"mk": (4, lambda a, c: vapps(a[3], [c[2], c[3]]))})
for _r in ("Eq.ind", "Eq.rec", "EqP.ind"):                # {A a} P r {b} h
    RECS[_r] = (6, 5, {"refl": (2, lambda a, c: a[3]), "reflP": (2, lambda a, c: a[3])})
RECS["And.ind"] = (5, 4, {"And.intro": (4, lambda a, c: vapps(a[3], [c[2], c[3]]))})      # {A B C} f t
RECS["Or.ind"] = (6, 5, {                                  # {A B} P l r t
    "Or.inl": (3, lambda a, c: vapps(a[3], [c[2]])),
    "Or.inr": (3, lambda a, c: vapps(a[4], [c[2]])),
})
RECS["Exists.ind"] = (5, 4, {"Exists.intro": (4, lambda a, c: vapps(a[3], [c[2], c[3]]))})  # {A P C} f t
RECS["ExP.ind"] = (5, 4, {"ExP.intro": (4, lambda a, c: vapps(a[3], [c[2], c[3]]))})
RECS["False.elim"] = (2, 1, {})                            # {P} h
