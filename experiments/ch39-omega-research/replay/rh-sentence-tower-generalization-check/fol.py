#!/usr/bin/env python3
"""一阶自然演绎的小检查器（只用标准库）。

语言：项 0, S, +, *；公式 =, ⊥, ∧, ∨, →, ∀, ∃，以及谓词原子 P(名; 项...)。
谓词原子有两种用途：𝒯 的 Lv0 与 in；以及模式字母（名字以 '?' 开头），代表任意公式。
规则：interface-proof.md 第 2 节证明过的导出规则，加上 PA 与 𝒯 的公理。
定理对象只能由“可信部分”的函数造出（LCF 方式），并记录：假设集、结论、用到的公理名、出现过的谓词名、生成方式。
α 等价：约束变元用 de Bruijn 下标，项做 hash-consing，所以公式相等就是同一个对象。

这一份由独立复核者从 ../rh-sentence-arithmetic-interface-check/fol.py 改成，公理换成 T_𝔑 的：层谓词只有一个 Lv；
项里多了 ix、kd、pd；(T5) 照正文第 1.3 节写；(N3) 是三条闭等式。原来的底层概括 T5_0 不再是公理，只许由 (T5) 与 (N3) 推出。
只由 run_all.sh premise 使用：它把这份文件与那个目录里未改的 t_side.py、pa_lemmas.py、hilbert.py 放在一起运行。
"""
import sys
sys.setrecursionlimit(1000000)


class ProofError(Exception):
    pass


# ================================================================ 语法
TERM, FORM = 't', 'f'
_tab = {}


class Nd:
    __slots__ = ('tag', 'args', 'loose', 'fv', 'uid', 'sort', 'preds')
    def __add__(self, o): return mk('+', self, o)
    def __mul__(self, o): return mk('*', self, o)
    def __repr__(self): return show(self)


def mk(tag, *args):
    key = (tag,) + tuple(a.uid if type(a) is Nd else a for a in args)
    t = _tab.get(key)
    if t is not None:
        return t
    kids = [a for a in args if type(a) is Nd]
    want = {'v': '', 'b': '', '0': '', 'S': 't', '+': 'tt', '*': 'tt', '=': 'tt', 'F': '',
            '&': 'ff', '|': 'ff', '>': 'ff', 'A': 'f', 'E': 'f', 'ix': 't', 'kd': 't', 'pd': 't'}
    if tag == 'P':
        if type(args[0]) is not str or len(kids) != len(args) - 1 or any(k.sort != TERM for k in kids):
            raise ProofError("bad atom")
    elif tag in ('v', 'b'):
        if kids or len(args) != 1 or type(args[0]) is not (str if tag == 'v' else int):
            raise ProofError("bad variable")
    elif tag not in want or len(kids) != len(args) or ''.join(k.sort for k in kids) != want[tag]:
        raise ProofError("ill-formed " + tag)
    t = Nd()
    t.tag, t.args, t.uid = tag, args, len(_tab)
    t.sort = TERM if tag in ('v', 'b', '0', 'S', '+', '*', 'ix', 'kd', 'pd') else FORM
    if tag == 'v':
        t.loose, t.fv = 0, frozenset(args)
    elif tag == 'b':
        t.loose, t.fv = args[0] + 1, frozenset()
    else:
        t.loose = max([k.loose for k in kids] or [0])
        if tag in ('A', 'E'):
            t.loose = max(t.loose - 1, 0)
        t.fv = frozenset().union(*[k.fv for k in kids]) if kids else frozenset()
    t.preds = frozenset().union(*[k.preds for k in kids]) if kids else frozenset()
    if tag == 'P':
        t.preds = t.preds | {args[0]}
    _tab[key] = t
    return t


def _map(t, f, d, memo):
    """对叶子应用 f(leaf, d)；memo 以 (uid, d) 为键"""
    key = (t.uid, d)
    r = memo.get(key)
    if r is not None:
        return r
    if t.tag in ('v', 'b'):
        r = f(t, d)
    elif t.tag in ('0', 'F'):
        r = t
    else:
        dd = d + 1 if t.tag in ('A', 'E') else d
        r = mk(t.tag, *[_map(a, f, dd, memo) if type(a) is Nd else a for a in t.args])
    memo[key] = r
    return r


def inst(t, v):
    """把下标 0 的约束变元换成项 v（v 没有悬空下标）"""
    if v.loose or v.sort != TERM:
        raise ProofError("inst")
    if t.loose == 0:
        return t
    return _map(t, lambda l, d: l if l.tag == 'v' or l.args[0] < d else (v if l.args[0] == d else mk('b', l.args[0] - 1)), 0, {})


def abstr(t, x):
    """把自由变元 x 换成下标 0"""
    if x.tag != 'v':
        raise ProofError("abstr")
    return _map(t, lambda l, d: mk('b', d) if l is x else (mk('b', l.args[0] + 1) if l.tag == 'b' and l.args[0] >= d else l), 0, {})


Z = mk('0')
BOT = mk('F')
def S(t): return mk('S', t)
def Neg(A): return mk('>', A, BOT)


# ================================================================ 可信部分：定理对象与规则
_TOKEN = object()


class Thm:
    __slots__ = ('hyps', 'concl', 'rule', 'prems', 'data', 'ax', 'sig')
    def __init__(self, tok, hyps, concl, rule, prems=(), data=None, ax=None):
        if tok is not _TOKEN:
            raise ProofError("theorems are made by rules only")
        if concl.sort != FORM or concl.loose:
            raise ProofError("conclusion is not a formula")
        self.hyps, self.concl, self.rule, self.prems, self.data = hyps, concl, rule, prems, data
        a = frozenset((ax,)) if ax else frozenset()
        g = concl.preds
        for p in prems:
            if not p.ax <= a: a = a | p.ax
            if not p.sig <= g: g = g | p.sig
        self.ax, self.sig = a, g


NOH = frozenset()
def _t(*a, **k): return Thm(_TOKEN, *a, **k)
def _need(c, msg):
    if not c:
        raise ProofError(msg)


def hyp(A):
    return _t(frozenset((A,)), A, 'hyp')
def impI(A, t):
    return _t(t.hyps - {A}, mk('>', A, t.concl), 'impI', (t,), A)
def mp(f, a):
    _need(f.concl.tag == '>' and f.concl.args[0] is a.concl, "mp: %s  //  %s" % (show(f.concl)[:300], show(a.concl)[:300]))
    return _t(f.hyps | a.hyps, f.concl.args[1], 'mp', (f, a))
def andI(a, b):
    return _t(a.hyps | b.hyps, mk('&', a.concl, b.concl), 'andI', (a, b))
def andL(t):
    _need(t.concl.tag == '&', "andL")
    return _t(t.hyps, t.concl.args[0], 'andL', (t,))
def andR(t):
    _need(t.concl.tag == '&', "andR")
    return _t(t.hyps, t.concl.args[1], 'andR', (t,))
def orL(t, B):
    return _t(t.hyps, mk('|', t.concl, B), 'orL', (t,))
def orR(A, t):
    return _t(t.hyps, mk('|', A, t.concl), 'orR', (t,))
def orE(t, f, g):
    """t : A∨B；f : Γ,A ⊢ C；g : Δ,B ⊢ C"""
    _need(t.concl.tag == '|' and f.concl is g.concl, "orE")
    A, B = t.concl.args
    return _t(t.hyps | (f.hyps - {A}) | (g.hyps - {B}), f.concl, 'orE', (t, f, g))
def raa(A, t):
    """Γ,¬A ⊢ ⊥ 得 Γ ⊢ A"""
    _need(t.concl is BOT, "raa")
    return _t(t.hyps - {Neg(A)}, A, 'raa', (t,))
def allI(x, t):
    _need(x.tag == 'v' and all(x.args[0] not in h.fv for h in t.hyps), "allI: eigenvariable")
    return _t(t.hyps, mk('A', abstr(t.concl, x)), 'allI', (t,), x)
def allE(t, s):
    _need(t.concl.tag == 'A', "allE: " + show(t.concl)[:200])
    return _t(t.hyps, inst(t.concl.args[0], s), 'allE', (t,), s)
def exI(E, s, t):
    _need(E.tag == 'E' and inst(E.args[0], s) is t.concl, "exI: want %s got %s" % (show(inst(E.args[0], s))[:300], show(t.concl)[:300]))
    return _t(t.hyps, E, 'exI', (t,), s)
def exE(t, x, u):
    """t : ∃A；u : Γ,A[x] ⊢ C；x 不在 Γ、C、∃A 中自由出现"""
    _need(t.concl.tag == 'E' and x.tag == 'v', "exE")
    n = x.args[0]
    rest = u.hyps - {inst(t.concl.args[0], x)}
    _need(n not in t.concl.fv and n not in u.concl.fv and all(n not in h.fv for h in rest), "exE: eigenvariable")
    return _t(t.hyps | rest, u.concl, 'exE', (t, u), x)
def refl(s):
    return _t(NOH, mk('=', s, s), 'refl')
def eqsub(body, e, t):
    """e : a=b；t : body[a]；得 body[b]"""
    _need(e.concl.tag == '=' and body.loose <= 1, "eqsub")
    a, b = e.concl.args
    _need(inst(body, a) is t.concl, "eqsub: %s  //  %s" % (show(inst(body, a))[:300], show(t.concl)[:300]))
    return _t(e.hyps | t.hyps, inst(body, b), 'eqsub', (e, t), body)


# ---- PA 的公理（全称闭包的实例）
def _ax(name, A, data=None): return _t(NOH, A, name, (), data, name)
def PA1(n): return _ax('PA1', Neg(mk('=', Z, S(n))), (n,))
def PA2(n, m): return _ax('PA2', mk('>', mk('=', S(n), S(m)), mk('=', n, m)), (n, m))
def PA3(n): return _ax('PA3', mk('=', n + Z, n), (n,))
def PA4(n, m): return _ax('PA4', mk('=', n + S(m), S(n + m)), (n, m))
def PA5(n): return _ax('PA5', mk('=', n * Z, Z), (n,))
def PA6(n, m): return _ax('PA6', mk('=', n * S(m), n * m + n), (n, m))
def ind(body, x, base, step):
    """(PA7)：base : Γ ⊢ φ(0)；step : Δ,φ(x) ⊢ φ(Sx)；x 不在 Δ、φ 的参数中；得 Γ,Δ ⊢ ∀φ。φ 只含 = 与模式字母"""
    _need(all(p.startswith('?') for p in body.preds), "PA7 is for arithmetic formulas")
    fx = inst(body, x)
    rest = step.hyps - {fx}
    _need(base.concl is inst(body, Z) and step.concl is inst(body, S(x)), "ind: shape")
    _need(x.args[0] not in body.fv and all(x.args[0] not in h.fv for h in rest), "ind: eigenvariable")
    return _t(base.hyps | rest, mk('A', body), 'ind', (base, step), (body, x), 'PA7')


# ---- 𝒯 的公理（只写用到的：T2a, T2b, T2c, T5_0, T7；原文 §1.3），也是全称闭包的实例
def Lv0(x, k): return mk('P', 'Lv', x, k)      # T_N 只有一个层谓词 Lv；沿用原来的函数名
def In(x, X): return mk('P', 'in', x, X)
def Nat(x): return Lv0(x, Z)
def _imp(*fs):
    r = fs[-1]
    for f in reversed(fs[:-1]): r = mk('>', f, r)
    return r
def T2a0(): return _ax('T2a', Nat(Z))
def T2aS(n): return _ax('T2a', _imp(Nat(n), Nat(S(n))))
def T2aF(n, m): return _ax('T2a', _imp(mk('&', Nat(n), Nat(m)), mk('&', Nat(n + m), Nat(n * m))))
def T2b1(n): return _ax('T2b', _imp(Nat(n), Neg(mk('=', Z, S(n)))))
def T2b2(n, m): return _ax('T2b', _imp(mk('&', Nat(n), mk('&', Nat(m), mk('=', S(n), S(m)))), mk('=', n, m)))
def T2c1(n): return _ax('T2c', _imp(Nat(n), mk('=', n + Z, n)))
def T2c2(n, m): return _ax('T2c', _imp(mk('&', Nat(n), Nat(m)), mk('=', n + S(m), S(n + m))))
def T2c3(n): return _ax('T2c', _imp(Nat(n), mk('=', n * Z, Z)))
def T2c4(n, m): return _ax('T2c', _imp(mk('&', Nat(n), Nat(m)), mk('=', n * S(m), n * m + n)))
def T7(body):
    """φ(0) ∧ ∀n(Nat n → φ(n) → φ(Sn)) → ∀n(Nat n → φ(n))，φ 是 𝒯 的任意公式"""
    x = mk('v', '_T7'); _need('_T7' not in body.fv, "T7")
    step = mk('A', abstr(_imp(Nat(x), inst(body, x), inst(body, S(x))), x))
    return _ax('T7', _imp(mk('&', inst(body, Z), step), mk('A', abstr(_imp(Nat(x), inst(body, x)), x))), body)
def Suc(l): return mk('&', mk('=', mk('ix', l), S(Z)), mk('=', mk('kd', l), S(Z)))
def N3a(): return _ax('N3', mk('=', mk('ix', S(Z)), S(Z)))
def N3b(): return _ax('N3', mk('=', mk('kd', S(Z)), S(Z)))
def N3c(): return _ax('N3', mk('=', mk('pd', S(Z)), Z))
def _t5concl(l, low, body):
    x, X = mk('v', '_T5x'), mk('v', '_T5X')
    _need(not ({'_T5x', '_T5X'} & (body.fv | l.fv | low.fv)), "T5")
    r = mk('&', Lv0(x, low), inst(body, x)); m = In(x, X)
    return mk('E', abstr(mk('&', Lv0(X, l), mk('A', abstr(mk('&', mk('>', m, r), mk('>', r, m)), x))), X))
def T5(l, body):
    """正文 (T5) 的实例：Nat l → (Suc l → ∃X (Lv(X,l) ∧ ∀x (x∈X ↔ Lv(x,pd l) ∧ φ)))"""
    return _ax('T5', _imp(Nat(l), Suc(l), _t5concl(l, mk('pd', l), body)), (l, body))
def T5_0(k, body):
    """推导（不是公理）：k 只能是 0。由 (T5) 取 l := S0，再用 (N3) 与等词"""
    _need(k is Z, "only the instance k = 0 is available in T_N")
    one = S(Z); ex = mp(mp(T5(one, body), mp(T2aS(Z), T2a0())), andI(N3a(), N3b()))
    h = mk('v', '_T5h'); return impI(Nat(Z), eqsub(abstr(_t5concl(one, h, body), h), N3c(), ex))


PA_AX = frozenset(('PA1', 'PA2', 'PA3', 'PA4', 'PA5', 'PA6', 'PA7'))
T_AX = frozenset(('T2a', 'T2b', 'T2c', 'T5', 'N3', 'T7'))
ARITH_AX = frozenset(('T2a', 'T2b', 'T2c', 'T7'))
def is_PA_theorem(t):
    """闭的 PA 定理（可以含模式字母）"""
    return not t.hyps and not t.concl.fv and t.ax <= PA_AX and all(p.startswith('?') for p in t.sig)
def is_T_theorem(t):
    return not t.hyps and not t.concl.fv and t.ax <= T_AX


# ================================================================ 显示
def show(t, names=()):
    g = t.tag; a = t.args
    if g == 'v': return a[0]
    if g == 'b': return names[a[0]] if a[0] < len(names) else '#%d' % (a[0] - len(names))
    if g == '0': return '0'
    if g == 'F': return '⊥'
    if g == 'S': return 'S' + show(a[0], names)
    if g in ('ix', 'kd', 'pd'): return g + '(' + show(a[0], names) + ')'
    if g == 'P': return a[0] + '(' + ','.join(show(x, names) for x in a[1:]) + ')'
    if g in ('A', 'E'):
        n = 'x%d' % len(names)
        return ('∀' if g == 'A' else '∃') + n + ' ' + show(a[0], (n,) + tuple(names))
    if g == '>' and a[1] is BOT: return '¬' + show(a[0], names)
    return '(' + show(a[0], names) + {'+': '+', '*': '·', '=': '=', '&': ' ∧ ', '|': ' ∨ ', '>': ' → '}[g] + show(a[1], names) + ')'


# ================================================================ 写证明的辅助函数（不可信；写错只会被规则拒绝）
_n = [0]
def fresh(h='x'):
    _n[0] += 1
    return mk('v', '%s_%d' % (h, _n[0]))
def EQ(a, b): return mk('=', a, b)
def AND(*fs):
    r = fs[-1]
    for f in reversed(fs[:-1]): r = mk('&', f, r)
    return r
def OR(a, b): return mk('|', a, b)
IMP = _imp
def IFF(a, b): return AND(IMP(a, b), IMP(b, a))
def ALL(f, n=1):
    """f 接受 n 个项"""
    xs = [fresh() for _ in range(n)]
    r = f(*xs)
    for x in reversed(xs): r = mk('A', abstr(r, x))
    return r
def EX(f, n=1):
    xs = [fresh() for _ in range(n)]
    r = f(*xs)
    for x in reversed(xs): r = mk('E', abstr(r, x))
    return r

def imp(A, f): return impI(A, f(hyp(A)))
def imps(As, f):
    hs = [hyp(A) for A in As]
    t = f(*hs)
    for A in reversed(As): t = impI(A, t)
    return t
def alls(n, f):
    xs = [fresh() for _ in range(n)]
    t = f(*xs)
    for x in reversed(xs): t = allI(x, t)
    return t
def use(t, *args):
    for a in args: t = mp(t, a) if type(a) is Thm else allE(t, a)
    return t
def sym(e):
    a, b = e.concl.args
    x = fresh()
    return eqsub(abstr(EQ(x, a), x), e, refl(a))
def trans(e, *es):
    for g in es:
        a = e.concl.args[0]
        x = fresh()
        e = eqsub(abstr(EQ(a, x), x), g, e)
    return e
def cong(f, e):
    a, b = e.concl.args
    x = fresh()
    return eqsub(abstr(EQ(f(a), f(x)), x), e, refl(f(a)))
def rw(P, e, h):
    x = fresh()
    return eqsub(abstr(P(x), x), e, h)
def exi(P, w, t):
    x = fresh()
    return exI(mk('E', abstr(P(x), x)), w, t)
def exe(t, f):
    x = fresh('y')
    return exE(t, x, f(x, hyp(inst(t.concl.args[0], x))))
def ore(t, f, g):
    A, B = t.concl.args
    return orE(t, f(hyp(A)), g(hyp(B)))
def exfalso(C, t): return raa(C, t)
def absurd(C, h, nh): return raa(C, mp(nh, h))
def by_raa(A, f): return raa(A, f(hyp(Neg(A))))
def em(A):
    N = Neg(OR(A, Neg(A)))
    n = hyp(N)
    na = impI(A, mp(n, orL(hyp(A), Neg(A))))
    return raa(OR(A, Neg(A)), mp(n, orR(A, na)))
def conj(*ts):
    r = ts[-1]
    for t in reversed(ts[:-1]): r = andI(t, r)
    return r
def parts(t, n):
    r = []
    for _ in range(n - 1):
        r.append(andL(t)); t = andR(t)
    return r + [t]
def induct(P, base, step):
    x = fresh('n')
    return ind(abstr(P(x), x), x, base, step(x, hyp(P(x))))


LEMMAS = {}
def lemma(name, n, stmt, proof, theory='PA'):
    """登记闭定理 ∀x1..xn stmt；proof 接受 n 个新变元"""
    t = alls(n, proof)
    want = ALL(stmt, n) if n else stmt()
    if t.concl is not want:
        raise ProofError(name + ": proved  " + show(t.concl)[:600] + "\n  wanted " + show(want)[:600])
    if not (is_PA_theorem(t) if theory == 'PA' else is_T_theorem(t)):
        raise ProofError(name + ": not a closed theorem; hyps=%s ax=%s sig=%s" % ([show(h) for h in t.hyps], set(t.ax), set(t.sig)))
    LEMMAS[name] = t
    return lambda *a: use(t, *a)
def count(t):
    """推导（DAG）里不同结点的个数"""
    seen = set(); st = [t]
    while st:
        u = st.pop()
        if id(u) in seen: continue
        seen.add(id(u)); st.extend(u.prems)
    return len(seen)
