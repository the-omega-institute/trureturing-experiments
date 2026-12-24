"""小类型检查器的前端：语法分析与细化（隐式参数、合一、元组模式）。

这一部分不可信：它只负责把脚本写成完整的内核项。每条声明细化后都交给
kernel.declare 从头检查一遍，那里没有元变量，也没有合一。
"""
import re
import sys

import kernel as K
from kernel import (METAS, SIG, VDef, VLam, VNe, VPi, VSort, ev, inst, iota, lvl, quote, unfold, vapp, whnf)


class ElabError(Exception):
    pass


# ---------------------------------------------------------------- 词法与语法
TOK = re.compile(
    r"(?P<ws>\s+|--[^\n]*)|(?P<num>\d+)|(?P<id>[A-Za-z_][A-Za-z0-9_'.]*!?)"
    r"|(?P<sym>:=|=>|→|↔|∧|∨|¬|∃|∀|⟨|⟩|[(){}:,=+*;])")
KEY = {"def", "theorem", "prim", "fail", "axiomcheck"}
SORTS = {"Prop": 0, "Type": 1, "Type1": 2, "Type2": 3}


def lex(src):
    out, i, line = [], 0, 1
    while i < len(src):
        m = TOK.match(src, i)
        if not m:
            raise ElabError("line %d: bad character %r" % (line, src[i]))
        k = m.lastgroup
        if k != "ws":
            out.append((k, m.group(), line))
        line += m.group().count("\n")
        i = m.end()
    out.append(("eof", "<eof>", line))
    return out


BIN = {"↔": (20, 21, 21), "∨": (30, 31, 30), "∧": (35, 36, 35), "=": (50, 51, 51), "+": (65, 65, 66), "*": (70, 70, 71)}
BINNAME = {"↔": "Iff", "∨": "Or", "∧": "And", "=": "Eq", "+": "add", "*": "mul"}


class Parser:
    def __init__(self, toks):
        self.t, self.i = toks, 0

    def peek(self):
        return self.t[self.i][1]

    def kind(self):
        return self.t[self.i][0]

    def line(self):
        return self.t[self.i][2]

    def next(self):
        r = self.t[self.i]
        self.i += 1
        return r[1]

    def expect(self, s):
        if self.peek() != s:
            raise ElabError("line %d: expected %r, found %r" % (self.line(), s, self.peek()))
        self.next()

    def isid(self):
        return self.kind() == "id" and self.peek() not in KEY and self.peek() not in ("fun", "let", "_")

    def ident(self):
        if self.kind() != "id" or self.peek() in KEY:
            raise ElabError("line %d: expected identifier, found %r" % (self.line(), self.peek()))
        return self.next()

    def term(self):
        p = self.peek()
        if p == "fun":
            self.next()
            bs = self.binders("=>")
            self.expect("=>")
            b = self.term()
            for (pat, ic, ann) in reversed(bs):
                b = ("lam", pat, ic, ann, b)
            return b
        if p == "∀":
            self.next()
            if self.peek() in ("(", "{"):
                bs = self.binders(",")
            else:
                xs, A = [], ("hole",)
                while self.peek() not in (":", ","):
                    xs.append(self.ident())
                if self.peek() == ":":
                    self.next()
                    A = self.term()
                bs = [(("pv", x), False, A) for x in xs]
            self.expect(",")
            b = self.term()
            for (pat, ic, ann) in reversed(bs):
                b = ("pi", pat[1], ic, ann if ann is not None else ("hole",), b)
            return b
        if p == "∃":
            self.next()
            x = self.ident()
            A = ("hole",)
            if self.peek() == ":":
                self.next()
                A = self.term()
            self.expect(",")
            return ("ex", x, A, self.term())
        if p == "let":
            self.next()
            pat = self.pattern()
            A = None
            if self.peek() == ":":
                self.next()
                A = self.term()
            self.expect(":=")
            v = self.term()
            self.expect(";")
            return ("let", pat, A, v, self.term())
        return self.arrow()

    def pattern(self):
        if self.peek() == "⟨":
            self.next()
            ps = [self.pattern()]
            while self.peek() == ",":
                self.next()
                ps.append(self.pattern())
            self.expect("⟩")
            while len(ps) > 2:
                ps = ps[:-2] + [("pt", ps[-2:])]
            return ("pt", ps)
        return ("pv", self.ident())

    def group(self):
        """( x y : A ) 或 { x y : A }；失败时返回 None 并复位。"""
        j = self.i
        o = self.next()
        c = ")" if o == "(" else "}"
        xs = []
        while self.kind() == "id" and self.peek() not in KEY and self.peek() not in ("fun", "let"):
            xs.append(self.next())
        if not xs or self.peek() != ":":
            self.i = j
            return None
        self.next()
        A = self.term()
        if self.peek() != c:
            self.i = j
            return None
        self.next()
        return (xs, o == "{", A)

    def binders(self, stop):
        bs = []
        while self.peek() != stop:
            p = self.peek()
            if p in ("(", "{"):
                g = self.group()
                if g is None and p == "{":
                    self.next()
                    while self.peek() != "}":
                        bs.append((("pv", self.ident()), True, None))
                    self.next()
                    continue
                if g is None:
                    raise ElabError("line %d: bad binder" % self.line())
                bs += [(("pv", x), g[1], g[2]) for x in g[0]]
            else:
                bs.append((self.pattern(), False, None))
        return bs

    def arrow(self):
        if self.peek() in ("(", "{"):
            j = self.i
            g = self.group()
            if g is not None and self.peek() == "→":
                self.next()
                b = self.term()
                for x in reversed(g[0]):
                    b = ("pi", x, g[1], g[2], b)
                return b
            self.i = j
        a = self.op(0)
        if self.peek() == "→":
            self.next()
            return ("pi", "_", False, a, self.term())
        return a

    def op(self, m):
        if self.peek() in ("fun", "let", "∀", "∃"):
            return self.term()
        if self.peek() == "¬":
            self.next()
            a = ("app", ("var", "Not", self.line()), self.op(40), False)
        else:
            a = self.apps()
        while self.peek() in BIN and BIN[self.peek()][0] >= m:
            ln = self.line()
            o = self.next()
            b = self.op(BIN[o][2])
            a = ("app", ("app", ("var", BINNAME[o], ln), a, False), b, False)
        return a

    def starts(self):
        return self.kind() == "num" or self.peek() in ("(", "⟨", "_") or self.isid()

    def apps(self):
        a = self.atom()
        while True:
            if self.peek() == "fun":
                return ("app", a, self.term(), False)
            if self.peek() == "{":
                self.next()
                b = self.term()
                self.expect("}")
                a = ("app", a, b, True)
            elif self.starts():
                a = ("app", a, self.atom(), False)
            else:
                return a

    def atom(self):
        ln = self.line()
        if self.kind() == "num":
            return ("num", int(self.next()))
        p = self.peek()
        if p == "_":
            self.next()
            return ("hole",)
        if p in SORTS:
            self.next()
            return ("sort", SORTS[p])
        if p == "(":
            self.next()
            ts = [self.term()]
            if self.peek() == ":":
                self.next()
                A = self.term()
                self.expect(")")
                return ("ann", ts[0], A)
            while self.peek() == ",":
                self.next()
                ts.append(self.term())
            self.expect(")")
            r = ts[-1]
            for t in reversed(ts[:-1]):
                r = ("app", ("app", ("var", "pair", ln), t, False), r, False)
            return r
        if p == "⟨":
            self.next()
            ts = [self.term()]
            while self.peek() == ",":
                self.next()
                ts.append(self.term())
            self.expect("⟩")
            r = ts[-1]
            for t in reversed(ts[:-1]):
                r = ("anon", t, r)
            return r
        if self.isid():
            return ("var", self.next(), ln)
        raise ElabError("line %d: unexpected %r" % (ln, p))

    def decls(self):
        out = []
        while self.kind() != "eof":
            ln = self.line()
            k = self.next()
            if k not in KEY:
                raise ElabError("line %d: expected a declaration, found %r" % (ln, k))
            fail = k == "fail"
            if fail:
                k = self.next()
            name = self.ident()
            bs = self.binders(":")
            self.expect(":")
            T = self.term()
            b = None
            if k != "prim":
                self.expect(":=")
                b = self.term()
            for (pat, ic, ann) in reversed(bs):
                T = ("pi", pat[1], ic, ann, T)
                if b is not None:
                    b = ("lam", pat, ic, None, b)
            out.append((ln, fail, k, name, T, b))
        return out


# ---------------------------------------------------------------- 元变量与合一
TRAIL, POST = [], []


def app(f, a, ic=False):
    return ("app", f, a, ic)


class Cx:
    __slots__ = ("l", "env", "tys", "names", "bd", "nm")

    def __init__(self, l=0, env=None, tys=(), names=None, bd=(), nm=()):
        self.l, self.env, self.tys, self.names, self.bd, self.nm = l, env, tys, names or {}, bd, nm

    def bind(self, x, A):
        return self._ext(x, A, lvl(self.l), True)

    def define(self, x, A, v):
        return self._ext(x, A, v, False)

    def _ext(self, x, A, v, b):
        ns = self.names
        if x != "_":
            ns = dict(ns)
            ns[x] = self.l
        return Cx(self.l + 1, (v, self.env), self.tys + (A,), ns, self.bd + (b,), self.nm + (x,))


def fresh(cx):
    METAS.append(None)
    t = ("m", len(METAS) - 1)
    for i in range(cx.l):
        if cx.bd[i]:
            t = app(t, ("v", cx.l - 1 - i))
    return t


def head_follow(v):
    while type(v) is VNe and v.head[0] == "m" and METAS[v.head[1]] is not None:
        s = METAS[v.head[1]]
        for a, ic in v.sp:
            s = vapp(s, a, ic)
        v = s
    return v


class Scope(Exception):
    pass


def rename(mid, dom, cod, ren, v):
    v = head_follow(v)
    t = type(v)
    if t is VNe:
        h = v.head
        if h[0] == "m":
            if h[1] == mid:
                raise Scope("occurs")
            r = ("m", h[1])
        elif h[0] == "l":
            if h[1] not in ren:
                raise Scope("scope")
            r = ("v", dom - 1 - ren[h[1]])
        else:
            r = ("c", h[1])
        try:
            for a, ic in v.sp:
                r = app(r, rename(mid, dom, cod, ren, a), ic)
        except Scope:
            j = iota(v)
            if j is None:
                raise
            return rename(mid, dom, cod, ren, j)
        return r
    if t is VDef:
        try:
            r = ("c", v.name)
            for a, ic in v.sp:
                r = app(r, rename(mid, dom, cod, ren, a), ic)
            return r
        except Scope:
            return rename(mid, dom, cod, ren, unfold(v))
    if t is VSort:
        return ("s", v.n)
    ren2 = dict(ren)
    ren2[cod] = dom
    body = rename(mid, dom + 1, cod + 1, ren2, inst(v, lvl(cod)))
    if t is VLam:
        return ("lam", v.x, v.ic, body)
    return ("pi", v.x, v.ic, rename(mid, dom, cod, ren, v.dom), body)


def solve(l, m, rhs):
    ren = {}
    for i, (a, _) in enumerate(m.sp):
        a = whnf(a)
        if type(a) is not VNe or a.head[0] != "l" or a.sp or a.head[1] in ren:
            return None
        ren[a.head[1]] = i
    n = len(m.sp)
    try:
        t = rename(m.head[1], n, l, ren, rhs)
    except Scope:
        return None
    for i in range(n):
        t = ("lam", "x", m.sp[n - 1 - i][1], t)
    METAS[m.head[1]] = ev(None, t)
    TRAIL.append(m.head[1])
    return True


def rollback(mark):
    n, p = mark
    while len(TRAIL) > n:
        METAS[TRAIL.pop()] = None
    del POST[p:]


def blocked(v):
    while type(v) is VNe:
        if v.head[0] == "m":
            return True
        r = K.RECS.get(v.head[1]) if v.head[0] == "c" else None
        if r is None or len(v.sp) < r[0]:
            return False
        v = whnf(v.sp[r[1]][0])
    return False


def unify_sp(l, s1, s2):
    return len(s1) == len(s2) and all(unify(l, a, b) for (a, _), (b, _) in zip(s1, s2))


def isflex(v):
    return type(v) is VNe and v.head[0] == "m"


def unify(l, a, b):
    while True:
        a, b = head_follow(a), head_follow(b)
        if a is b:
            return True
        ta, tb = type(a), type(b)
        fa, fb = isflex(a), isflex(b)
        if fa and fb and a.head == b.head:
            mark = (len(TRAIL), len(POST))
            if unify_sp(l, a.sp, b.sp):
                return True
            rollback(mark)
            POST.append((l, a, b))
            return True
        if fa or fb:
            r = solve(l, a, b) if fa else None
            if r is None and fb:
                r = solve(l, b, a)
            if r is None:
                POST.append((l, a, b))
            return True
        da, db = ta is VDef, tb is VDef
        if da and db:
            if a.name == b.name:
                mark = (len(TRAIL), len(POST))
                if unify_sp(l, a.sp, b.sp):
                    return True
                rollback(mark)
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
        if a.ic != b.ic or not unify(l, a.dom, b.dom):
            return False
        x = lvl(l)
        return unify(l + 1, inst(a, x), inst(b, x))
    if ta is VLam or tb is VLam:
        x = lvl(l)
        if ta in (VLam, VNe) and tb in (VLam, VNe):
            return unify(l + 1, vapp(a, x), vapp(b, x))
    if ta is VNe and tb is VNe and a.head == b.head and len(a.sp) == len(b.sp):
        mark = (len(TRAIL), len(POST))
        if unify_sp(l, a.sp, b.sp):
            return True
        rollback(mark)
    if blocked(a) or blocked(b):
        POST.append((l, a, b))
        return True
    return False


def retry(final=False):
    while POST:
        old = POST[:]
        POST.clear()
        n = len(TRAIL)
        for (l, a, b) in old:
            if not unify(l, a, b):
                raise ElabError("constraint failed:\n    %s\n    %s" % (pp(quote(l, a)), pp(quote(l, b))))
        if len(TRAIL) == n:
            break
    if final and POST:
        l, a, b = POST[0]
        raise ElabError("unsolved constraint:\n    %s\n    %s" % (pp(quote(l, a)), pp(quote(l, b))))


# ---------------------------------------------------------------- 打印（仅供调试与陈述展示）
def pp(t, ns=(), p=0):
    k = t[0]

    def par(s, q):
        return "(" + s + ")" if p > q else s

    if k == "v":
        return ns[len(ns) - 1 - t[1]] if t[1] < len(ns) else "#%d" % (t[1] - len(ns))
    if k == "s":
        return {0: "Prop", 1: "Type", 2: "Type1"}.get(t[1], "Sort%d" % t[1])
    if k == "c":
        return t[1]
    if k == "m":
        return "?%d" % t[1]
    if k == "lam":
        x = nm(t[1], ns)
        return par("fun %s => %s" % (x, pp(t[3], ns + (x,))), 0)
    if k == "let":
        x = nm(t[1], ns)
        return par("let %s := %s; %s" % (x, pp(t[3], ns), pp(t[4], ns + (x,))), 0)
    if k == "pi":
        x = nm(t[1], ns)
        if occurs(t[4], 0):
            o, c = "{}" if t[2] else "()"
            return par("%s%s : %s%s → %s" % (o, x, pp(t[3], ns), c, pp(t[4], ns + (x,))), 1)
        return par("%s → %s" % (pp(t[3], ns, 2), pp(t[4], ns + ("_",), 1)), 1)
    if k == "app":
        args = []
        while t[0] == "app":
            if not t[3]:
                args.append(t[2])
            t = t[1]
        args.reverse()
        if t[0] == "c" and len(args) == 2 and t[1] in ("Eq", "And", "Or", "Iff", "EqP", "add", "mul"):
            o = {"Eq": "=", "And": "∧", "Or": "∨", "Iff": "↔", "EqP": "=", "add": "+", "mul": "*"}[t[1]]
            return par("%s %s %s" % (pp(args[0], ns, 3), o, pp(args[1], ns, 3)), 2)
        if t[0] == "c" and t[1] == "Not" and len(args) == 1:
            return par("¬ " + pp(args[0], ns, 4), 2)
        if t[0] == "c" and t[1] in ("Exists", "ExP") and len(args) == 1 and args[0][0] == "lam":
            x = nm(args[0][1], ns)
            return par("∃ %s, %s" % (x, pp(args[0][3], ns + (x,))), 0)
        if not args:
            return pp(t, ns, p)
        return par(" ".join([pp(t, ns, 4)] + [pp(a, ns, 5) for a in args]), 4)
    return str(t)


def nm(x, ns):
    while x in ns and x != "_":
        x += "'"
    return x


def occurs(t, i):
    k = t[0]
    if k == "v":
        return t[1] == i
    if k == "app":
        return occurs(t[1], i) or occurs(t[2], i)
    if k == "pi":
        return occurs(t[3], i) or occurs(t[4], i + 1)
    if k == "lam":
        return occurs(t[3], i + 1)
    if k == "let":
        return occurs(t[2], i) or occurs(t[3], i) or occurs(t[4], i + 1)
    return False


# ---------------------------------------------------------------- 细化
LINE = [0]


def err(cx, msg, *vals):
    s = msg
    for v in vals:
        s += "\n    " + pp(quote(cx.l, v), cx.nm)
    raise ElabError("near line %d: %s\n  context: %s" % (
        LINE[0], s, "; ".join("%s : %s" % (cx.nm[i], pp(quote(cx.l, cx.tys[i]), cx.nm)) for i in range(cx.l))))


def head_name(s):
    while s[0] == "app":
        s = s[1]
    return s[1] if s[0] == "var" else None


def lamlike(s):
    return s[0] in ("lam", "anon", "let", "hole") or head_name(s) == "cases"


def has_meta(t):
    k = t[0]
    if k == "m":
        return True
    if k == "app":
        return has_meta(t[1]) or has_meta(t[2])
    if k == "pi":
        return has_meta(t[3]) or has_meta(t[4])
    if k == "lam":
        return has_meta(t[3])
    return False


def flat(s):
    args = []
    while s[0] == "app":
        args.append((s[2], s[3]))
        s = s[1]
    args.reverse()
    return s, args


def numeral(n):
    t = ("c", "zero")
    for _ in range(n):
        t = app(("c", "succ"), t)
    return t


def elab_type(cx, s):
    """细化一个类型；返回 (项, 所在的 Sort)。"""
    t, T = infer_s(cx, s)
    T = whnf(T)
    if type(T) is not VSort:
        if isflex(T):
            raise ElabError("near line %d: type of a type is unknown" % LINE[0])
        err(cx, "expected a type, got something of type", T)
    return t, T.n


def infer_s(cx, s):
    k = s[0]
    if k in ("var", "app"):
        h, args = flat(s)
        return elab_app(cx, h, args, None)
    if k == "sort":
        return ("s", s[1]), VSort(s[1] + 1)
    if k == "num":
        return numeral(s[1]), VNe(("c", "Nat"), ())
    if k == "pi":
        A, sa = elab_type(cx, s[3])
        B, sb = elab_type(cx.bind(s[1], ev(cx.env, A)), s[4])
        return ("pi", s[1], s[2], A, B), VSort(0 if sb == 0 else max(sa, sb))
    if k == "ex":
        if s[2] == ("hole",):
            raise ElabError("near line %d: ∃ needs a type" % LINE[0])
        A, sa = elab_type(cx, s[2])
        P, sb = elab_type(cx.bind(s[1], ev(cx.env, A)), s[3])
        c = "ExP" if sa == 0 else "Exists"
        return app(app(("c", c), A, True), ("lam", s[1], False, P)), VSort(0)
    if k == "ann":
        A, _ = elab_type(cx, s[2])
        Av = ev(cx.env, A)
        t = check_s(cx, s[1], Av)
        return ("let", "x", A, t, ("v", 0)), Av
    if k == "let" and s[1][0] == "pv":
        A, Av, v = elab_let(cx, s)
        b, B = infer_s(cx.define(s[1][1], Av, ev(cx.env, v)), s[4])
        return ("let", s[1][1], A, v, b), B
    if k == "hole":
        raise ElabError("near line %d: hole in inference position" % LINE[0])
    raise ElabError("near line %d: cannot infer the type of %s" % (LINE[0], k))


def elab_let(cx, s):
    if s[2] is None:
        v, Av = infer_s(cx, s[3])
        return quote(cx.l, Av), Av, v
    A, _ = elab_type(cx, s[2])
    Av = ev(cx.env, A)
    return A, Av, check_s(cx, s[3], Av)


def elab_app(cx, h, args, T):
    if h[0] == "var":
        x = h[1]
        LINE[0] = h[2]
        if x in cx.names:
            i = cx.names[x]
            res, ty = ("v", cx.l - 1 - i), cx.tys[i]
        elif x in SIG:
            res, ty = ("c", x), SIG[x].tyv
        else:
            raise ElabError("line %d: unknown identifier %s" % (h[2], x))
    else:
        res, ty = infer_s(cx, h)
    pending = []

    def flush():
        ps = pending[:]
        pending.clear()
        late = []
        # 依次处理；lambda 一类的参数若期望类型里还有未解元变量，推迟到其余参数之后
        for pss in (ps, late):
          for (a, m, dom) in pss:
            if pss is ps and lamlike(a) and has_meta(quote(cx.l, dom)):
                late.append((a, m, dom))
                continue
            t = check_s(cx, a, dom)
            if not unify(cx.l, ev(cx.env, m), ev(cx.env, t)):
                err(cx, "argument mismatch", ev(cx.env, m), ev(cx.env, t))
            if POST:
                retry()

    for (a, ic) in args:
        while True:
            w = whnf(ty)
            if type(w) is not VPi and pending:
                flush()
                w = whnf(ty)
            if type(w) is not VPi:
                err(cx, "too many arguments; function type is", w)
            ty = w
            if ty.ic and not ic:
                m = fresh(cx)
                res = app(res, m, True)
                ty = inst(ty, ev(cx.env, m))
                continue
            if ic and not ty.ic:
                err(cx, "unexpected implicit argument", ty)
            break
        m = fresh(cx)
        pending.append((a, m, ty.dom))
        res = app(res, m, ic)
        ty = inst(ty, ev(cx.env, m))
    if T is not None:
        wT = whnf(T)
        keep = type(wT) is VPi and wT.ic
        while not keep:
            w = whnf(ty)
            if type(w) is VPi and w.ic:
                m = fresh(cx)
                res = app(res, m, True)
                ty = inst(w, ev(cx.env, m))
            else:
                break
        if not unify(cx.l, ty, T):
            flush()
            err(cx, "type mismatch: has / expected", ty, T)
        if POST:
            retry()
    flush()
    return res, ty


def spine_of(v, name, n):
    return type(v) is VNe and v.head == ("c", name) and len(v.sp) == n


def feed(cx, name, params):
    """常量 name 先吃若干参数（项），返回 (项, 剩余类型)。"""
    r, ty = ("c", name), SIG[name].tyv
    for p in params:
        ty = whnf(ty)
        r = app(r, p, ty.ic)
        ty = inst(ty, ev(cx.env, p))
    return r, whnf(ty)


def destruct(cx, pat, body, scrut, sty, C):
    """用元组模式拆 scrut（项），类型 sty；C : 值 -> 值 是目标对 scrut 的依赖。返回项。"""
    if pat[0] == "pv":
        raise ElabError("destruct: variable pattern")
    lam = ("lam", pat[1][0], False, None, ("lam", pat[1][1], False, None, body))
    w = whnf(sty)
    q = lambda v: quote(cx.l, v)
    if spine_of(w, "And", 2):
        r, ty = feed(cx, "And.ind", [q(w.sp[0][0]), q(w.sp[1][0]), q(C(ev(cx.env, scrut)))])
    elif spine_of(w, "Exists", 2) or spine_of(w, "ExP", 2):
        r, ty = feed(cx, w.head[1] + ".ind", [q(w.sp[0][0]), q(w.sp[1][0]), q(C(ev(cx.env, scrut)))])
    elif spine_of(w, "Sigma", 2) or spine_of(w, "Prod", 2):
        mot = ("lam", "s", False, quote(cx.l + 1, C(lvl(cx.l))))
        r, ty = feed(cx, w.head[1] + ".ind", [q(w.sp[0][0]), q(w.sp[1][0]), mot])
    else:
        err(cx, "cannot destruct a value of type", w)
    f = check_s(cx, lam, ty.dom)
    return app(app(r, f), scrut)


def elab_cases(cx, args, T):
    w = whnf(T)
    if type(w) is not VPi or w.ic:
        err(cx, "cases: expected type is not an explicit function type", w)
    d = whnf(w.dom)
    mot = ("lam", w.x, False, quote(cx.l + 1, inst(w, lvl(cx.l))))
    q = lambda v: quote(cx.l, v)
    if spine_of(d, "Nat", 0):
        r, ty = feed(cx, "Nat.ind", [mot])
    elif spine_of(d, "Bool", 0):
        r, ty = feed(cx, "Bool.ind", [mot])
    elif spine_of(d, "Or", 2):
        r, ty = feed(cx, "Or.ind", [q(d.sp[0][0]), q(d.sp[1][0]), mot])
    else:
        err(cx, "cases: unsupported domain", d)
    if len(args) != 2:
        raise ElabError("near line %d: cases needs two branches" % LINE[0])
    for (a, _) in args:
        ty = whnf(ty)
        t = check_s(cx, a, ty.dom)
        r = app(r, t)
        ty = inst(ty, ev(cx.env, t))
    return r


def check_s(cx, s, T):
    k = s[0]
    w = whnf(T)
    if type(w) is VPi and w.ic and not (k == "lam" and s[2]):
        return ("lam", w.x, True, check_s(cx.bind("_", w.dom), s, inst(w, lvl(cx.l))))
    if k == "lam":
        if type(w) is not VPi:
            err(cx, "lambda against a non-function type", w)
        if s[2] != w.ic:
            err(cx, "implicitness mismatch", w)
        if s[3] is not None:
            A, _ = elab_type(cx, s[3])
            if not unify(cx.l, ev(cx.env, A), w.dom):
                err(cx, "binder annotation mismatch", ev(cx.env, A), w.dom)
        if s[1][0] == "pv":
            return ("lam", s[1][1], w.ic, check_s(cx.bind(s[1][1], w.dom), s[4], inst(w, lvl(cx.l))))
        cx1 = cx.bind("_", w.dom)
        return ("lam", "p", w.ic, destruct(cx1, s[1], s[4], ("v", 0), w.dom, lambda v: inst(w, v)))
    if k == "hole":
        return fresh(cx)
    if k == "let":
        if s[1][0] == "pv":
            A, Av, v = elab_let(cx, s)
            b = check_s(cx.define(s[1][1], Av, ev(cx.env, v)), s[4], T)
            return ("let", s[1][1], A, v, b)
        v, Av = infer_s(cx, s[3])
        return destruct(cx, s[1], s[4], v, Av, lambda _: T)
    if k == "anon":
        for c, i, n in (("And", "And.intro", 2), ("Exists", "Exists.intro", 2), ("ExP", "ExP.intro", 2),
                        ("Sigma", "mk", 2), ("Prod", "pair", 2)):
            if spine_of(w, c, n):
                r, ty = feed(cx, i, [quote(cx.l, w.sp[0][0]), quote(cx.l, w.sp[1][0])])
                a = check_s(cx, s[1], ty.dom)
                r = app(r, a)
                ty = whnf(inst(ty, ev(cx.env, a)))
                return app(r, check_s(cx, s[2], ty.dom))
        err(cx, "anonymous constructor against", w)
    if k in ("var", "app"):
        h, args = flat(s)
        if h[0] == "var" and h[1] == "cases" and "cases" not in cx.names:
            LINE[0] = h[2]
            return elab_cases(cx, args, T)
        return elab_app(cx, h, args, T)[0]
    t, T1 = infer_s(cx, s)
    if not unify(cx.l, T1, T):
        err(cx, "type mismatch: has / expected", T1, T)
    return t


def zonk(l, env, t):
    k = t[0]
    if k == "app":
        h = t
        while h[0] == "app":
            h = h[1]
        if h[0] == "m":
            if METAS[h[1]] is None:
                raise ElabError("unsolved metavariable ?%d" % h[1])
            return zonk(l, env, quote(l, ev(env, t)))
        return ("app", zonk(l, env, t[1]), zonk(l, env, t[2]), t[3])
    if k == "m":
        if METAS[t[1]] is None:
            raise ElabError("unsolved metavariable ?%d" % t[1])
        return zonk(l, env, quote(l, METAS[t[1]]))
    if k == "lam":
        return ("lam", t[1], t[2], zonk(l + 1, (lvl(l), env), t[3]))
    if k == "pi":
        return ("pi", t[1], t[2], zonk(l, env, t[3]), zonk(l + 1, (lvl(l), env), t[4]))
    if k == "let":
        v = zonk(l, env, t[3])
        # quote 用层号还原变量，let 变量的值在 env 中，所以这里保持 let 结构即可
        return ("let", t[1], zonk(l, env, t[2]), v, zonk(l + 1, (lvl(l), env), t[4]))
    return t


def elaborate(kind, name, T, b):
    METAS.clear()
    TRAIL.clear()
    POST.clear()
    cx = Cx()
    ty, _ = elab_type(cx, T)
    retry(True)
    ty = zonk(0, None, ty)
    if b is None:
        return ty, None
    METAS.clear()
    TRAIL.clear()
    POST.clear()
    tm = check_s(cx, b, ev(None, ty))
    retry(True)
    tm = zonk(0, None, tm)
    METAS.clear()
    return ty, tm


def run(path, log):
    """逐条细化并交给内核检查。返回声明列表。"""
    src = open(path, encoding="utf-8").read()
    out = []
    for (ln, fail, kind, name, T, b) in Parser(lex(src)).decls():
        LINE[0] = ln
        try:
            ty, tm = elaborate(kind, name, T, b)
            if kind == "prim":
                K.declare_prim(name, ty)
            else:
                K.declare("def" if kind == "def" else "thm", name, ty, tm)
            ok = True
        except (ElabError, K.KernelError) as e:
            ok = False
            msg = str(e)
        if fail:
            if ok:
                raise ElabError("line %d: %s was expected to be rejected but was accepted" % (ln, name))
            out.append(("fail", name, ln, msg.split("\n")[0]))
            log("  rejected as expected: %s  [%s]" % (name, msg.split("\n")[0][:110]))
            continue
        if not ok:
            raise ElabError("line %d: %s %s\n  %s" % (ln, kind, name, msg))
        out.append((kind, name, ln, ty))
    return out


def main(paths):
    def log(s):
        print(s, flush=True)
    n = 0
    for p in paths:
        r = run(p, log)
        c = {}
        for x in r:
            c[x[0]] = c.get(x[0], 0) + 1
        n += len(r)
        log("%s: %s" % (p.split("/")[-1], ", ".join("%s %d" % kv for kv in sorted(c.items()))))
    return n


if __name__ == "__main__":
    import threading
    sys.setrecursionlimit(1000000)
    threading.stack_size(1 << 29)
    code = []

    def go():
        try:
            main(sys.argv[1:])
            code.append(0)
        except (ElabError, K.KernelError) as e:
            print("ERROR", e, flush=True)
            code.append(1)

    th = threading.Thread(target=go)
    th.start()
    th.join()
    sys.exit(code[0] if code else 2)
