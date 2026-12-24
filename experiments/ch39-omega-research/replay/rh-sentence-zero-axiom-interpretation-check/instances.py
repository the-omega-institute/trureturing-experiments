"""从公式语法机械地生成译式与证明项，交给 kernel.check。只用标准库。

覆盖原文第 4 节的翻译、引理 A／B／C／D、第 6 节定理 S 的表、第 7 节各公理的译式、第 9.1 节的 Φ，
以及复核笔记第 5 节的算术句 Φ_ar。
用法：python3 -I instances.py [随机轮数] [种子]
"""
import os
import random
import sys
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import elab
import kernel as K

HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ["00_prelude.mini", "10_model.mini", "20_lemmas.mini", "30_axioms.mini", "40_nat.mini", "50_repr.mini", "60_arith.mini"]


# ---------------------------------------------------------------- 具名 lambda 项 -> de Bruijn
def C(n):
    return ("C", n)


def V(x):
    return ("V", x)


def L(xs, b):
    for x in reversed([xs] if isinstance(xs, str) else xs):
        b = ("L", x, b)
    return b


def P(x, A, B):
    return ("P", x, A, B)


def ap(f, *args):
    f = C(f) if isinstance(f, str) else f
    for a in args:
        f = ("A", f, a)
    return f


def db(t, sc=()):
    k = t[0]
    if k == "V":
        for i, y in enumerate(reversed(sc)):
            if y == t[1]:
                return ("v", i)
        raise KeyError("unbound " + t[1])
    if k == "C":
        return ("c", t[1])
    if k == "L":
        return ("lam", t[1], False, db(t[2], sc + (t[1],)))
    if k == "P":
        return ("pi", t[1], False, db(t[2], sc), db(t[3], sc + (t[1],)))
    return ("app", db(t[1], sc), db(t[2], sc), False)


COUNT = {}
LUCKY = []


def chk(label, ty, tm):
    ty, tm = db(ty), db(tm)
    K.infer_sort(K.EMPTY, ty)
    K.check(K.EMPTY, tm, K.ev(None, ty))
    COUNT[label] = COUNT.get(label, 0) + 1


def rejects(label, ty, tm):
    try:
        ty, tm = db(ty), db(tm)
        K.infer_sort(K.EMPTY, ty)
        K.check(K.EMPTY, tm, K.ev(None, ty))
    except (K.KernelError, KeyError) as e:
        COUNT["拒绝 " + label] = COUNT.get("拒绝 " + label, 0) + 1
        return
    raise RuntimeError("should have been rejected: " + label)


# ---------------------------------------------------------------- 对象语言
Z = ("0",)
BOT = ("bot",)


def S(t):
    return ("S", t)


def add(t, u):
    return ("+", t, u)


def mul(t, u):
    return ("*", t, u)


def iota(k, x):
    return ("i", k, x)


def Imp(a, b):
    return ("imp", a, b)


def And(a, b, *r):
    return ("and", a, And(b, *r) if r else b)


def Or(a, b):
    return ("or", a, b)


def All(x, a):
    return ("all", x, a)


def Ex(x, a):
    return ("ex", x, a)


def Neg(a):
    return Imp(a, BOT)


def Iff(a, b):
    return And(Imp(a, b), Imp(b, a))


def In(t, u):
    return ("in", t, u)


def Eq(t, u):
    return ("eq", t, u)


def Lv(i, t, u):
    return ("L%d" % i, t, u)


def Nat(t):
    return Lv(0, t, Z)


def Alln(x, a):
    return All(x, Imp(Nat(x), a))


def Exn(x, a):
    return Ex(x, And(Nat(x), a))


def tv(t):
    if isinstance(t, str):
        return {t}
    r = set()
    for a in t[1:]:
        r |= tv(a)
    return r


def fv(f):
    k = f[0]
    if k in ("in", "eq", "L0", "L1"):
        return tv(f[1]) | tv(f[2])
    if k == "bot":
        return set()
    if k in ("all", "ex"):
        return fv(f[2]) - {f[1]}
    return fv(f[1]) | fv(f[2])


def tsub(u, t, x):
    if isinstance(u, str):
        return t if u == x else u
    return (u[0],) + tuple(tsub(a, t, x) for a in u[1:])


def sub(f, t, x):
    """A[t/x]，不换名；调用前要求 t 可代入。"""
    k = f[0]
    if k in ("in", "eq", "L0", "L1"):
        return (k, tsub(f[1], t, x), tsub(f[2], t, x))
    if k == "bot":
        return f
    if k in ("all", "ex"):
        return f if f[1] == x else (k, f[1], sub(f[2], t, x))
    return (k, sub(f[1], t, x), sub(f[2], t, x))


def ok_sub(f, t, x):
    """t 对 f 中的 x 可代入。"""
    k = f[0]
    if k in ("in", "eq", "L0", "L1", "bot"):
        return True
    if k in ("all", "ex"):
        if f[1] == x or x not in fv(f[2]):
            return True
        return f[1] not in tv(t) and ok_sub(f[2], t, x)
    return ok_sub(f[1], t, x) and ok_sub(f[2], t, x)


# ---------------------------------------------------------------- 第 4 节：翻译
FN = {"S": "succD", "+": "addD", "*": "mulD", "i": "iotaD"}


def tt(t):
    if isinstance(t, str):
        return V(t)
    if t == Z:
        return C("zeroD")
    return ap(FN[t[0]], *[tt(a) for a in t[1:]])


def no(a):
    return P("_", a, C("False"))


def al(x, a):
    return P(x, C("D"), P("s_" + x, ap("SD", V(x)), a))


ATOM = {"in": "mem", "eq": "eqv", "L0": "Lv0", "L1": "Lv1"}


def tr(f):
    k = f[0]
    if k in ATOM:
        return ap(ATOM[k], tt(f[1]), tt(f[2]))
    if k == "bot":
        return C("False")
    if k == "and":
        return ap("And", tr(f[1]), tr(f[2]))
    if k == "imp":
        return P("_", tr(f[1]), tr(f[2]))
    if k == "or":
        return no(ap("And", no(tr(f[1])), no(tr(f[2]))))
    if k == "all":
        return al(f[1], tr(f[2]))
    return no(al(f[1], no(tr(f[2]))))


def clo(vs, a):
    for x in reversed(vs):
        a = al(x, a)
    return a


def lams(vs, b):
    for x in reversed(vs):
        b = L([x, "s_" + x], b)
    return b


# ---------------------------------------------------------------- 引理 D、A、B 的实例
TRIV = C("trivial")


def sd(t):
    if isinstance(t, str):
        return V("s_" + t)
    if t[0] == "i":
        return ap("SD_iotaD", tt(t[1]), tt(t[2]), sd(t[2]))
    return TRIV


def tok(t, x):
    """TermOK (fun x => [[t]])"""
    if t == x:
        return C("termOK_id")
    if isinstance(t, str):
        return ap("termOK_const", V(t), V("s_" + t))
    if t == Z:
        return ap("termOK_const", C("zeroD"), TRIV)
    if t[0] == "S":
        return ap("termOK_succ", L(x, tt(t[1])), tok(t[1], x))
    n = {"+": "termOK_add", "*": "termOK_mul", "i": "termOK_iota"}[t[0]]
    return ap(n, L(x, tt(t[1])), L(x, tt(t[2])), tok(t[1], x), tok(t[2], x))


def stab(f):
    k = f[0]
    if k == "in":
        return ap("mem_stab", tt(f[1]), tt(f[2]), sd(f[1]), sd(f[2]))
    if k == "eq":
        return ap("eqv_stab", tt(f[1]), tt(f[2]), sd(f[1]), sd(f[2]))
    if k in ("L0", "L1"):
        return ap("Lv%s_stab" % k[1], tt(f[1]), tt(f[2]))
    if k == "bot":
        return C("stab_false")
    if k == "and":
        return ap("stab_and", tr(f[1]), tr(f[2]), stab(f[1]), stab(f[2]))
    if k == "imp":
        return ap("stab_imp", tr(f[1]), tr(f[2]), stab(f[2]))
    if k == "or":
        return ap("stab_not", ap("And", no(tr(f[1])), no(tr(f[2]))))
    if k == "ex":
        return ap("stab_not", al(f[1], no(tr(f[2]))))
    return ap("stab_all", L(f[1], tr(f[2])), L([f[1], "s_" + f[1]], stab(f[2])))


def rep(f, x):
    k = f[0]
    if k in ATOM:
        n = {"in": "rep_mem", "eq": "rep_eqv", "L0": "rep_Lv0", "L1": "rep_Lv1"}[k]
        return ap(n, L(x, tt(f[1])), L(x, tt(f[2])), tok(f[1], x), tok(f[2], x))
    F0 = ap("rep_const", C("False"))
    cF = L(x, C("False"))
    if k == "bot":
        return F0

    def rno(a, r):
        return ap("rep_imp", L(x, a), cF, r, F0)

    if k == "and":
        return ap("rep_and", L(x, tr(f[1])), L(x, tr(f[2])), rep(f[1], x), rep(f[2], x))
    if k == "imp":
        return ap("rep_imp", L(x, tr(f[1])), L(x, tr(f[2])), rep(f[1], x), rep(f[2], x))
    if k == "or":
        a, b = tr(f[1]), tr(f[2])
        return rno(ap("And", no(a), no(b)), ap("rep_and", L(x, no(a)), L(x, no(b)), rno(a, rep(f[1], x)), rno(b, rep(f[2], x))))
    y = f[1]
    if y == x:
        return ap("rep_const", tr(f))
    if k == "all":
        return ap("rep_all", L([x, y], tr(f[2])), L([y, "s_" + y], rep(f[2], x)))
    return rno(al(y, no(tr(f[2]))), ap("rep_all", L([x, y], no(tr(f[2]))), L([y, "s_" + y], rno(tr(f[2]), rep(f[2], x)))))


# ---------------------------------------------------------------- 随机公式
POOL = ["x", "y", "z", "u"]


def rterm(R, d):
    r = R.random()
    if d == 0 or r < 0.35:
        return R.choice(POOL) if R.random() < 0.85 else Z
    k = R.choice(["S", "+", "*", "i", "i", "i"])
    return (k, rterm(R, d - 1)) if k == "S" else (k, rterm(R, d - 1), rterm(R, d - 1))


def rform(R, d):
    if d == 0 or R.random() < 0.12:
        k = R.choice(["in", "in", "eq", "eq", "L0", "L1", "bot"])
        return BOT if k == "bot" else (k, rterm(R, 2), rterm(R, 2))
    k = R.choice(["and", "imp", "imp", "or", "all", "ex"])
    if k in ("all", "ex"):
        return (k, R.choice(POOL), rform(R, d - 1))
    return (k, rform(R, d - 1), rform(R, d - 1))


def size(f):
    return 1 + sum(size(a) for a in f[1:] if isinstance(a, tuple))


# ---------------------------------------------------------------- 定理 S 的表与各公理
def logic_round(R):
    A, B, D = rform(R, 3), rform(R, 2), rform(R, 2)
    vs = POOL[:]
    a, b, d = tr(A), tr(B), tr(D)

    def T(label, f, tm):
        chk(label, clo(vs, tr(f)), lams(vs, tm))

    chk("引理 A", clo(vs, ap("Stab", a)), lams(vs, stab(A)))
    x = R.choice(POOL)
    ws = [v for v in vs if v != x]
    chk("引理 B", clo(ws, ap("Rep", L(x, a))), lams(ws, rep(A, x)))
    t0 = rterm(R, 3)
    chk("引理 D", clo(ws, ap("TermOK", L(x, tt(t0)))), lams(ws, tok(t0, x)))
    chk("引理 D 的特例 SD", clo(vs, ap("SD", tt(t0))), lams(vs, sd(t0)))
    T("(A1)", Imp(A, Imp(B, A)), L(["p", "q"], V("p")))
    T("(A2)", Imp(Imp(A, Imp(B, D)), Imp(Imp(A, B), Imp(A, D))), L(["f", "g", "p"], ("A", ("A", V("f"), V("p")), ("A", V("g"), V("p")))))
    T("(A3)", Imp(And(A, B), A), ap("And.l", a, b))
    T("(A4)", Imp(And(A, B), B), ap("And.r", a, b))
    T("(A5)", Imp(A, Imp(B, And(A, B))), ap("And.intro", a, b))
    T("(A6)", Imp(A, Or(A, B)), L(["p", "h"], ("A", ap("And.l", no(a), no(b), V("h")), V("p"))))
    T("(A7)", Imp(B, Or(A, B)), L(["p", "h"], ("A", ap("And.r", no(a), no(b), V("h")), V("p"))))
    T("(A8)", Imp(Imp(A, D), Imp(Imp(B, D), Imp(Or(A, B), D))),
      L(["f", "g", "h"], ("A", stab(D), L("nc", ("A", V("h"), ap("And.intro", no(a), no(b),
        L("p", ("A", V("nc"), ("A", V("f"), V("p")))), L("p", ("A", V("nc"), ("A", V("g"), V("p"))))))))))
    T("(A9)", Imp(BOT, A), ap("False.elim", a))
    T("(A10)", Imp(Neg(Neg(A)), A), stab(A))
    s, t = rterm(R, 2), rterm(R, 2)
    if ok_sub(A, t, x):
        T("(Q1)", Imp(All(x, A), sub(A, t, x)), L("f", ap(V("f"), tt(t), sd(t))))
        T("(Q2)", Imp(sub(A, t, x), Ex(x, A)), L(["p", "f"], ap(V("f"), tt(t), sd(t), V("p"))))
        if ok_sub(A, s, x):
            T("(E2)", Imp(Eq(s, t), Imp(sub(A, s, x), sub(A, t, x))), ap(rep(A, x), tt(s), tt(t), sd(s), sd(t)))
    elif sub(A, t, x) != A:
        # 变元被约束时不要求一定被拒（ι 不看第一个参数，被约束的变元若只落在那里，两边仍然定义相等），只统计
        try:
            chk("不可代入仍碰巧通过", clo(vs, tr(Imp(All(x, A), sub(A, t, x)))), lams(vs, L("f", ap(V("f"), tt(t), sd(t)))))
            if len(LUCKY) < 3:
                LUCKY.append((x, t, A, sub(A, t, x)))
        except K.KernelError:
            COUNT["不可代入，被拒"] = COUNT.get("不可代入，被拒", 0) + 1
    # (G∀)、(G∃)：前提作为假设 p；x 在 V 中与不在 V 中两种情形
    B1 = B if x not in fv(B) else All(x, B)
    for U in (vs, ws):
        if not (fv(A) | fv(B1)) <= set(U):
            continue
        tag = "x∈V" if x in U else "x∉V"
        hd = ap(V("p"), *[V(w) for v in U for w in (v, "s_" + v)])
        chk("(G∀) " + tag, P("p", clo(U, tr(Imp(B1, A))), clo(U, tr(Imp(B1, All(x, A))))),
            L("p", lams(U, L("b", L([x, "s_" + x], ("A", hd, V("b")))))))
        chk("(G∃) " + tag, P("p", clo(U, tr(Imp(A, B1))), clo(U, tr(Imp(Ex(x, A), B1)))),
            L("p", lams(U, L("h", ("A", stab(B1), L("nb", ("A", V("h"), L([x, "s_" + x, "a"], ("A", V("nb"), ("A", hd, V("a")))))))))))
    # (T5_i)：参数 p̄ = 其余变元；φ 里可以自由出现 x、k，不出现 X
    ph = sub(sub(A, "k", "u"), "k", "u") if ok_sub(A, "k", "u") else A
    ps = [v for v in ("y", "z", "u")]
    for i in (0, 1):
        ax = All("k", Imp(Nat("k"), cloF(ps, Ex("X", And(Lv(i, "X", S("k")),
             All("x", Iff(In("x", "X"), And(Lv(i, "x", "k"), ph))))))))
        tm = L(["k", "s_k", "hk"], lams(ps, ap("T5_%d" % i, L(["x", "k"], tr(ph)), L(["k", "s_k", "x", "s_x"], stab(ph)), L(["k", "s_k"], rep(ph, "x")),
                                              V("k"), V("s_k"), V("hk"))))
        chk("(T5_%d)" % i, tr(ax), tm)
    # (T7)：对 φ(n)，n 取 x
    if ok_sub(A, Z, "x") and ok_sub(A, S("x"), "x"):
        ws = ["y", "z", "u"]
        ax = Imp(And(sub(A, Z, "x"), Alln("x", Imp(A, sub(A, S("x"), "x")))), Alln("x", A))
        h0, hs = tr(sub(A, Z, "x")), tr(Alln("x", Imp(A, sub(A, S("x"), "x"))))
        chk("(T7)", clo(ws, tr(ax)), lams(ws, L("h", ap("T7", L("x", a), ap("And.l", h0, hs, V("h")), ap("And.r", h0, hs, V("h"))))))
    COUNT["最大公式"] = max(COUNT.get("最大公式", 0), size(A))


def cloF(vs, f):
    for x in reversed(vs):
        f = All(x, f)
    return f


def axioms():
    """第 1.3 节的公理按语法写出、机械翻译，再用 30_axioms.mini 的引理给出闭项。"""
    def T(label, vs, f, tm):
        assert fv(f) <= set(vs), (label, fv(f))
        chk(label, clo(vs, tr(f)), lams(vs, tm))

    def pr2(A, B):          # 把 A ∧ B → C 换成 A → B → C 的拆分
        return ap("And.l", tr(A), tr(B), V("h")), ap("And.r", tr(A), tr(B), V("h"))

    for i in (0, 1):
        T("(T0)", ["x", "k"], Imp(Lv(i, "x", "k"), Nat("k")), ap("T0" + "ab"[i], V("x"), V("k")))
        A, B = Lv(i, "x", "k"), Lv(i, "x", "l")
        T("(T1b)", ["x", "k", "l"], Imp(And(A, B), Eq("k", "l")), L("h", ap("T1b%d" % i, V("x"), V("k"), V("l"), *pr2(A, B))))
        A, B, D = Lv(i, "X", S("k")), Lv(i, "Y", S("k")), All("x", Iff(In("x", "X"), In("x", "Y")))
        h2 = ap("And.r", tr(A), tr(And(B, D)), V("h"))
        T("(T6)", ["X", "Y", "k"], Imp(And(A, B, D), Eq("X", "Y")),
          L("h", ap("T6_%d" % i, V("X"), V("Y"), V("k"), ap("And.l", tr(A), tr(And(B, D)), V("h")), ap("And.l", tr(B), tr(D), h2), ap("And.r", tr(B), tr(D), h2))))
    T("(T1a)", ["x"], Exn("k", Or(Lv(0, "x", "k"), Lv(1, "x", "k"))), ap("T1a", V("x"), V("s_x")))
    T("(T1c)", ["x", "k", "l"], Neg(And(Lv(0, "x", "k"), Lv(1, "x", "l"))), ap("T1c", V("x"), V("k"), V("l")))
    n, m = "n", "m"
    N2 = And(Nat(n), Nat(m))
    vn, vm = [V("n"), V("s_n")], [V("n"), V("s_n"), V("m"), V("s_m")]
    T("(T2)", [], Nat(Z), C("T2a_0"))
    T("(T2)", [n], Imp(Nat(n), Nat(S(n))), ap("T2a_S", *vn))
    T("(T2)", [n, m], Imp(N2, And(Nat(add(n, m)), Nat(mul(n, m)))), ap("T2a_op", *vm))
    T("(T2)", [n], Imp(Nat(n), Neg(Eq(Z, S(n)))), ap("T2b_0", *vn))
    T("(T2)", [n, m], Imp(And(And(Nat(n), Nat(m)), Eq(S(n), S(m))), Eq(n, m)), ap("T2b_inj", *vm))
    T("(T2)", [n], Imp(Nat(n), Eq(add(n, Z), n)), ap("T2c_add0", *vn))
    T("(T2)", [n, m], Imp(N2, Eq(add(n, S(m)), S(add(n, m)))), ap("T2c_addS", *vm))
    T("(T2)", [n], Imp(Nat(n), Eq(mul(n, Z), Z)), ap("T2c_mul0", *vn))
    T("(T2)", [n, m], Imp(N2, Eq(mul(n, S(m)), add(mul(n, m), n))), ap("T2c_mulS", *vm))
    T("(T3)", ["x", "X"], Imp(In("x", "X"), Exn("k", Or(And(Lv(0, "X", S("k")), Lv(0, "x", "k")), And(Lv(1, "X", S("k")), Lv(1, "x", "k"))))),
      ap("T3", V("x"), V("X")))
    T("(T4a)", ["x", "k"], Imp(Lv(0, "x", "k"), Lv(1, iota("k", "x"), Z)), ap("T4a", V("x"), V("k")))
    T("(T4b)", ["y"], Imp(Lv(1, "y", Z), Exn("k", Ex("x", And(Lv(0, "x", "k"), Eq("y", iota("k", "x")))))), ap("T4b", V("y"), V("s_y")))
    A, B, D = Lv(0, "x", "k"), Lv(0, "z", "l"), Eq(iota("k", "x"), iota("l", "z"))
    h2 = ap("And.r", tr(A), tr(And(B, D)), V("h"))
    T("(T4c)", ["x", "k", "z", "l"], Imp(And(A, B, D), And(Eq("k", "l"), Eq("x", "z"))),
      L("h", ap("T4c", V("x"), V("z"), V("k"), V("l"), ap("And.l", tr(A), tr(And(B, D)), V("h")), ap("And.l", tr(B), tr(D), h2), ap("And.r", tr(B), tr(D), h2))))
    T("(E1)", ["x"], Eq("x", "x"), ap("eqv_refl", V("x")))


# ---------------------------------------------------------------- 第 9.1 节的 Φ
def phi():
    c = [0]

    def new(b):
        c[0] += 1
        return "%s%d" % (b, c[0])

    def Le(x, y):
        d = new("d")
        return Exn(d, Eq(add(x, d), y))

    def pi(x, y):
        return add(mul(add(x, y), add(x, y)), x)

    one, two = S(Z), S(S(Z))

    def Gr(g0, step, k, y):
        X = new("X")
        return All(X, Imp(Lv(0, X, one), Imp(In(pi(Z, g0), X), Imp(step(X), In(pi(k, y), X)))))

    def Gpw(a, k, y):
        def st(X):
            u, v = new("u"), new("v")
            return Alln(u, Alln(v, Imp(In(pi(u, v), X), In(pi(S(u), mul(v, a)), X))))
        return Gr(one, st, k, y)

    def Gfact(k, y):
        def st(X):
            u, v = new("u"), new("v")
            return Alln(u, Alln(v, Imp(In(pi(u, v), X), In(pi(S(u), mul(v, S(u))), X))))
        return Gr(one, st, k, y)

    def GA(e, k, y):
        def st(X):
            u, v, z = new("u"), new("v"), new("z")
            return Alln(u, Alln(v, Alln(z, Imp(In(pi(u, v), X), Imp(Gpw(e, S(u), z), In(pi(S(u), add(mul(S(u), v), z)), X))))))
        return Gr(one, st, k, y)

    def Gisq(k, y):
        def st(X):
            u, v = new("u"), new("v")
            c1 = mul(S(v), S(v))
            return Alln(u, Alln(v, Imp(In(pi(u, v), X), And(Imp(Le(c1, S(u)), In(pi(S(u), S(v)), X)), Imp(Neg(Le(c1, S(u))), In(pi(S(u), v), X))))))
        return Gr(Z, st, k, y)

    def Gbl(k, y):
        def st(X):
            u, v, z = new("u"), new("v"), new("z")
            return Alln(u, Alln(v, Alln(z, Imp(In(pi(u, v), X), Imp(Gpw(two, v, z),
                        And(Imp(Le(z, S(u)), In(pi(S(u), S(v)), X)), Imp(Neg(Le(z, S(u))), In(pi(S(u), v), X))))))))
        return Gr(Z, st, k, y)

    def CM(m, l):
        j, q = new("j"), new("q")
        return Alln(j, Imp(Le(one, j), Imp(Le(j, m), Exn(q, Eq(mul(q, j), l)))))

    def Rr(m):
        i, b, f, r, l = "i", "b", "f", "r", "l"
        e = add(m, mul(i, mul(b, b)))
        return Exn(i, Exn(b, Exn(f, Exn(r, Exn(l, And(Gisq(m, i), Gbl(m, b), Gfact(add(e, e), f), GA(e, add(e, e), r), Le(one, l), CM(m, l), Le(mul(f, l), r)))))))

    F = Alln("m", Imp(Le(one, "m"), Rr("m")))
    assert fv(F) == set()
    chk("Φ* 与手写的 PhiStar 定义相等", P("h", tr(F), C("PhiStar")), L("h", V("h")))
    chk("PhiStar 与 Φ* 定义相等（反向）", P("h", C("PhiStar"), tr(F)), L("h", V("h")))
    goal = P("m", C("Nat"), ap("Eq", C("Bool"), ap("Rpsi", V("m")), C("true")))
    chk("Φ* → ∀ m, Rψ m = true 的闭项", P("h", tr(F), goal), C("final"))
    print("Φ 的大小（对象语言节点数）：", size(F))


# ---------------------------------------------------------------- 复核笔记 第 5.1 节的 Φ_ar（β 函数写法）
def phi_ar():
    c = [0]

    def new(b):
        c[0] += 1
        return "%s%d" % (b, c[0])

    def Le(x, y):
        d = new("d")
        return Exn(d, Eq(add(x, d), y))

    one, two = S(Z), S(S(Z))

    def Bt(a, d, i, w):
        q, m = new("q"), S(mul(S(i), d))
        return And(Le(S(w), m), Exn(q, Eq(add(mul(q, m), w), a)))

    def Gr(g0, St, k, y):
        a, d, u, w, w1 = new("c"), new("e"), new("u"), new("w"), new("v")
        return Exn(a, Exn(d, And(Bt(a, d, Z, g0), Bt(a, d, k, y),
                   Alln(u, Imp(Le(S(u), k), Alln(w, Alln(w1, Imp(Bt(a, d, u, w), Imp(Bt(a, d, S(u), w1), St(u, w, w1))))))))))

    def Gpw(a, k, y):
        return Gr(one, lambda u, w, w1: Eq(w1, mul(w, a)), k, y)

    def GA(e, k, y):
        def St(u, w, w1):
            z = new("z")
            return Exn(z, And(Gpw(e, S(u), z), Eq(w1, add(mul(S(u), w), z))))
        return Gr(one, St, k, y)

    def Gisq(k, y):
        def St(u, w, w1):
            p = mul(S(w), S(w))
            return And(Imp(Le(p, S(u)), Eq(w1, S(w))), Imp(Neg(Le(p, S(u))), Eq(w1, w)))
        return Gr(Z, St, k, y)

    def Gbl(k, y):
        def St(u, w, w1):
            z = new("z")
            return Exn(z, And(Gpw(two, w, z), Imp(Le(z, S(u)), Eq(w1, S(w))), Imp(Neg(Le(z, S(u))), Eq(w1, w))))
        return Gr(Z, St, k, y)

    j, q = "j", "q"
    e = add("m", mul("i", mul("b", "b")))
    CM = Alln(j, Imp(Le(one, j), Imp(Le(j, "m"), Exn(q, Eq(mul(q, j), "l")))))
    Rm = Exn("i", Exn("b", Exn("f", Exn("r", Exn("l", And(Gisq("m", "i"), Gbl("m", "b"),
         Gr(one, lambda u, w, w1: Eq(w1, mul(w, S(u))), add(e, e), "f"), GA(e, add(e, e), "r"), Le(one, "l"), CM, Le(mul("f", "l"), "r")))))))
    F = Alln("m", Imp(Le(one, "m"), Rm))
    assert fv(F) == set()
    assert not uses_in(F), "Φ_ar 不应含 ∈ 或 Lv₁"
    chk("Φ_ar* 与手写的 PhiArStar 定义相等", P("h", tr(F), C("PhiArStar")), L("h", V("h")))
    chk("PhiArStar 与 Φ_ar* 定义相等（反向）", P("h", C("PhiArStar"), tr(F)), L("h", V("h")))
    chk("Φ_ar* → ∀ m, Rψ m = true 的闭项", P("h", tr(F), P("m", C("Nat"), ap("Eq", C("Bool"), ap("Rpsi", V("m")), C("true")))), C("final_ar"))
    print("Φ_ar 的大小（对象语言节点数）：%d；只用 0、S、+、·、= 与 Nat 上的量词" % size(F))


def uses_in(f):
    """f 是否含 ∈、Lv₁、ι，或第二参数不是 0 的 Lv₀。"""
    k = f[0]
    if k in ("in", "L1"):
        return True
    if k == "L0":
        return f[2] != Z
    if k == "eq" or k == "bot":
        return any(has_iota(t) for t in f[1:])
    if k in ("all", "ex"):
        return uses_in(f[2])
    return uses_in(f[1]) or uses_in(f[2])


def has_iota(t):
    return isinstance(t, tuple) and (t[0] == "i" and len(t) == 3 or any(has_iota(a) for a in t[1:]))


# ---------------------------------------------------------------- 反面：错误的公理或错误的实例应当被拒
def negatives():
    # 可代入条件：A = ∀y ¬(x = y)，t = y
    A = All("y", Neg(Eq("x", "y")))
    rejects("变元被约束的 (Q1)", clo(["y"], tr(Imp(All("x", A), sub(A, "y", "x")))), lams(["y"], L("f", ap(V("f"), V("y"), V("s_y")))))
    # (T5) 允许 X 在 φ 中自由出现：F 里提到 X，见证写不出来
    ph = Neg(In("x", "X"))
    ax = All("k", Imp(Nat("k"), Ex("X", And(Lv(0, "X", S("k")), All("x", Iff(In("x", "X"), And(Lv(0, "x", "k"), ph)))))))
    rejects("X 自由出现的 (T5)", tr(ax), L(["k", "s_k", "hk"], ap("T5_0", L(["x", "k"], tr(ph)), L(["k", "s_k", "x", "s_x"], stab(ph)), L(["k", "s_k"], rep(ph, "x")), V("k"), V("s_k"), V("hk"))))
    # (T7) 去掉 Nat 限制
    A = Nat("x")
    ax = Imp(And(sub(A, Z, "x"), All("x", Imp(A, sub(A, S("x"), "x")))), All("x", A))
    h0, hs = tr(sub(A, Z, "x")), tr(All("x", Imp(A, sub(A, S("x"), "x"))))
    rejects("不限于自然数的 (T7)", tr(ax), L("h", ap("T7", L("x", tr(A)), ap("And.l", h0, hs, V("h")), ap("And.r", h0, hs, V("h")))))
    # 不带定义域条件的 S 单射
    rejects("不带 Nat 的 S 单射", clo(["n", "m"], tr(Imp(Eq(S("n"), S("m")), Eq("n", "m")))),
            lams(["n", "m"], L("e", ap("eqv_nat0", V("n"), V("m"), ap("refl", C("Idx"), ap("fst", C("Idx"), C("Ty"), V("n"))), ap("refl", C("Idx"), ap("fst", C("Idx"), C("Ty"), V("m"))),
                                       ap("succ_inj", ap("toNat", V("n")), ap("toNat", V("m")), ap("toNat_cong", ap("succD", V("n")), ap("succD", V("m")), V("e")))))))


def go(code):
    t0 = time.time()
    rounds = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 152
    for f in FILES:
        elab.run(os.path.join(HERE, f), lambda *a: None)
    axioms()
    phi()
    phi_ar()
    negatives()
    R = random.Random(seed)
    for r in range(rounds):
        logic_round(R)
        if (r + 1) % 100 == 0:
            print("  轮数 %d，%.0fs" % (r + 1, time.time() - t0), flush=True)
    for k in COUNT:
        print("%-40s %d" % (k, COUNT[k]))
    for c in LUCKY:
        print("碰巧通过的例子：x=%s t=%s\n   A=%s\n   代入后=%s" % c)
    print("种子 %d，轮数 %d，用时 %.0fs；ETA=%s PROOF_IRREL=%s，使用次数 %d/%d" % (seed, rounds, time.time() - t0, K.ETA, K.PROOF_IRREL, K.STATS["eta"], K.STATS["pi"]))
    code.append(0)


if __name__ == "__main__":
    sys.setrecursionlimit(1000000)
    threading.stack_size(1 << 29)
    code = []
    th = threading.Thread(target=go, args=(code,))
    th.start()
    th.join()
    sys.exit(code[0] if code else 2)
