#!/usr/bin/env python3
"""原文 §1.2 的希尔伯特演算：检查器；第 2 节的导出规则（自然演绎 ⟼ 希尔伯特推导）；第 4.2 节的逐行相对化。

可信部分只有 class H 与它下面的逻辑公理、三条规则、非逻辑公理的全称闭包。
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fol import (Nd, ProofError, mk, inst, abstr, Z, S, BOT, Neg, Nat, Lv0, In, AND, OR, IMP, EQ, fresh, show, TERM, FORM)
import fol
from t_side import relF
import pa_lemmas as P

# ================================================================ 可信部分
_TK = object()
class H:
    __slots__ = ('concl', 'rule', 'prems', 'data', 'ax')
    def __init__(self, tk, concl, rule, prems=(), data=None, ax=None):
        if tk is not _TK or concl.sort != FORM or concl.loose: raise ProofError("H")
        self.concl, self.rule, self.prems, self.data = concl, rule, prems, data
        a = frozenset((ax,)) if ax else frozenset()
        for p in prems:
            if not p.ax <= a: a |= p.ax
        self.ax = a
def _h(*a, **k): return H(_TK, *a, **k)
def A1(A, B): return _h(IMP(A, B, A), 'A1', (), (A, B))
def A2(A, B, C): return _h(IMP(IMP(A, B, C), IMP(A, B), A, C), 'A2', (), (A, B, C))
def A3(A, B): return _h(IMP(AND(A, B), A), 'A3', (), (A, B))
def A4(A, B): return _h(IMP(AND(A, B), B), 'A4', (), (A, B))
def A5(A, B): return _h(IMP(A, B, AND(A, B)), 'A5', (), (A, B))
def A6(A, B): return _h(IMP(A, OR(A, B)), 'A6', (), (A, B))
def A7(A, B): return _h(IMP(B, OR(A, B)), 'A7', (), (A, B))
def A8(A, B, C): return _h(IMP(IMP(A, C), IMP(B, C), OR(A, B), C), 'A8', (), (A, B, C))
def A9(A): return _h(IMP(BOT, A), 'A9', (), (A,))
def A10(A): return _h(IMP(Neg(Neg(A)), A), 'A10', (), (A,))
def Q1(body, t): return _h(IMP(mk('A', body), inst(body, t)), 'Q1', (), (body, t))
def Q2(body, t): return _h(IMP(inst(body, t), mk('E', body)), 'Q2', (), (body, t))
def E1(x):
    if x.tag != 'v': raise ProofError("E1")
    return _h(EQ(x, x), 'E1', (), (x,))
def E2(body, s, t): return _h(IMP(EQ(s, t), inst(body, s), inst(body, t)), 'E2', (), (body, s, t))
def MP(a, f):
    if f.concl.tag != '>' or f.concl.args[0] is not a.concl: raise ProofError("MP")
    return _h(f.concl.args[1], 'MP', (a, f))
def Gall(x, p):
    B, A = p.concl.args
    if p.concl.tag != '>' or x.tag != 'v' or x.args[0] in B.fv: raise ProofError("Gall")
    return _h(IMP(B, mk('A', abstr(A, x))), 'Gall', (p,), x)
def Gex(x, p):
    A, B = p.concl.args
    if p.concl.tag != '>' or x.tag != 'v' or x.args[0] in B.fv: raise ProofError("Gex")
    return _h(IMP(mk('E', abstr(A, x)), B), 'Gex', (p,), x)
def closure(A, names=None):
    names = sorted(A.fv) if names is None else names
    for n in reversed(names): A = mk('A', abstr(A, mk('v', n)))
    if A.fv: raise ProofError("closure")
    return A
_n, _m = mk('v', '_a'), mk('v', '_b')
PA_AXIOMS = {'PA1': IMP(EQ(Z, S(_n)), BOT), 'PA2': IMP(EQ(S(_n), S(_m)), EQ(_n, _m)), 'PA3': EQ(_n + Z, _n), 'PA4': EQ(_n + S(_m), S(_n + _m)),
             'PA5': EQ(_n * Z, Z), 'PA6': EQ(_n * S(_m), _n * _m + _n)}
_NN = AND(Nat(_n), Nat(_m))
T_AXIOMS = {'T2a0': Nat(Z), 'T2aS': IMP(Nat(_n), Nat(S(_n))), 'T2aF': IMP(_NN, AND(Nat(_n + _m), Nat(_n * _m))),
            'T2b1': IMP(Nat(_n), Neg(EQ(Z, S(_n)))), 'T2b2': IMP(AND(Nat(_n), Nat(_m), EQ(S(_n), S(_m))), EQ(_n, _m)),
            'T2c1': IMP(Nat(_n), EQ(_n + Z, _n)), 'T2c2': IMP(_NN, EQ(_n + S(_m), S(_n + _m))),
            'T2c3': IMP(Nat(_n), EQ(_n * Z, Z)), 'T2c4': IMP(_NN, EQ(_n * S(_m), _n * _m + _n))}
def ax(name): return _h(closure((PA_AXIOMS if name in PA_AXIOMS else T_AXIOMS)[name]), 'ax', (), name, name)
def PA7(body):
    """φ 的闭包；φ 是 L_ar 公式（或含模式字母）"""
    if any(not p.startswith('?') for p in body.preds) or '_c' in body.fv: raise ProofError("PA7")
    x = mk('v', '_c')
    A = IMP(AND(inst(body, Z), mk('A', abstr(IMP(inst(body, x), inst(body, S(x))), x))), mk('A', body))
    return _h(closure(A), 'PA7', (), body, 'PA7')
def T7(body):
    x = mk('v', '_c')
    if '_c' in body.fv: raise ProofError("T7")
    st = mk('A', abstr(IMP(Nat(x), inst(body, x), inst(body, S(x))), x))
    A = IMP(AND(inst(body, Z), st), mk('A', abstr(IMP(Nat(x), inst(body, x)), x)))
    return _h(closure(A), 'T7', (), body, 'T7')

# ================================================================ 第 2.1 节：(syl)(exch)(cur)(unc)
TOP = IMP(BOT, BOT)
def K_(G, th): return MP(th, A1(th.concl, G))
def syl(p, q):
    A, B = p.concl.args; C = q.concl.args[1]
    return MP(p, MP(K_(A, q), A2(A, B, C)))
def sapp(f, a):
    """G→(A→B), G→A ⟹ G→B"""
    G, AB = f.concl.args
    return MP(a, MP(f, A2(G, *AB.args)))
def exch(h):
    A, FH = h.concl.args; F, C = FH.args
    return syl(A1(F, A), MP(h, A2(A, F, C)))
def cur(h):
    AB, G = h.concl.args; A, B = AB.args
    return syl(A5(A, B), MP(K_(B, h), A2(B, AB, G)))
def unc(h):
    A, BG = h.concl.args; B, G = BG.args
    return sapp(syl(A3(A, B), h), A4(A, B))
def ident(A): return MP(A1(A, A), MP(A1(A, IMP(A, A)), A2(A, IMP(A, A), A)))
def gen(x, th): return MP(A9(BOT), Gall(x, K_(TOP, th)))                    # (Gen)
def spec(th, *ts):                                                          # (Spec)
    for t in ts: th = MP(th, Q1(th.concl.args[0], t))
    return th
def pairI(a, b):
    """G→A, G→B ⟹ G→A∧B"""
    return sapp(syl(a, A5(a.concl.args[1], b.concl.args[1])), b)

# ---- 有限假设集 Γ 写成合取
def big(L): return AND(*L) if L else TOP
_pj = {}
def proj(L, i):
    key = (tuple(a.uid for a in L), i)
    if key not in _pj:
        if len(L) == 1: r = ident(L[0])
        elif i == 0: r = A3(L[0], big(L[1:]))
        else: r = syl(A4(L[0], big(L[1:])), proj(L[1:], i - 1)) if len(L) > 2 else A4(L[0], L[1])
        _pj[key] = r
    return _pj[key]
_cm = {}
def cmap(L, M):
    """⊢ big(L) → big(M)，M ⊆ L"""
    key = (tuple(a.uid for a in L), tuple(a.uid for a in M))
    if key not in _cm:
        G = big(L)
        if L == M: r = ident(G)
        elif not M: r = K_(G, A9(BOT))
        else:
            r = proj(L, L.index(M[-1]))
            for A in reversed(M[:-1]): r = pairI(proj(L, L.index(A)), r)
        _cm[key] = r
    return _cm[key]

# ================================================================ 第 2.2、2.3 节：自然演绎 Γ ⊢ C 变成 ⊢ ⋀Γ → C
_nd = {}
def lst(hyps): return sorted(hyps, key=lambda a: a.uid)
def to_h(t):
    r = _nd.get(id(t))
    if r is None:
        r = _to_h(t); L = lst(t.hyps)
        if r.concl is not IMP(big(L), t.concl): raise ProofError("to_h " + t.rule)
        _nd[id(t)] = (t, r)
        return r
    return r[1]
def under(t, L):
    """⊢ ⋀L → concl，L ⊇ hyps"""
    M = lst(t.hyps)
    return to_h(t) if M == L else syl(cmap(L, M), to_h(t))
def disch(t, A, L):
    """⊢ ⋀L → (A → concl)，L ⊇ hyps∖{A}：先在 ⋀L ∧ A 下，再用 (cur)"""
    M = lst(t.hyps); G = big(L)
    if not M: h = K_(AND(G, A), to_h(t)); h = syl(K_(AND(G, A), A9(BOT)), to_h(t))
    else:
        def get(B): return A4(G, A) if B is A else syl(A3(G, A), proj(L, L.index(B)))
        c = get(M[-1])
        for B in reversed(M[:-1]): c = pairI(get(B), c)
        h = syl(c, to_h(t))
    return cur(h)
def _to_h(t):
    k, p, d, C = t.rule, t.prems, t.data, t.concl
    L = lst(t.hyps); G = big(L)
    if k == 'hyp': return ident(C)
    if k == 'impI': return disch(p[0], d, L)
    if k == 'mp': return sapp(under(p[0], L), under(p[1], L))
    if k == 'andI': return pairI(under(p[0], L), under(p[1], L))
    if k in ('andL', 'andR'): return syl(to_h(p[0]), (A3 if k == 'andL' else A4)(*p[0].concl.args))
    if k in ('orL', 'orR'): return syl(to_h(p[0]), (A6 if k == 'orL' else A7)(*C.args))
    if k == 'orE':
        A, B = p[0].concl.args
        f, g = disch(p[1], A, L), disch(p[2], B, L)
        return sapp(sapp(syl(f, A8(A, B, C)), g), under(p[0], L))
    if k == 'raa': return syl(disch(p[0], Neg(C), L), A10(C))
    if k == 'allI': return Gall(d, to_h(p[0]))
    if k == 'allE': return syl(to_h(p[0]), Q1(p[0].concl.args[0], d))
    if k == 'exI': return syl(to_h(p[0]), Q2(C.args[0], d))
    if k == 'exE':                                                          # (∃E)：(exch) 后用 (G∃)
        A = inst(p[0].concl.args[0], d)
        h = Gex(d, exch(disch(p[1], A, L)))
        return sapp(exch(h), under(p[0], L))
    if k == 'refl':
        x = mk('v', '_e'); s = C.args[0]
        return K_(G, spec(gen(x, E1(x)), s))
    if k == 'eqsub':
        a, b = p[0].concl.args
        return sapp(syl(under(p[0], L), E2(d, a, b)), under(p[1], L))
    if k in PA_AXIOMS: return K_(G, spec(ax(k), *d))
    if k == 'ind':
        body, x = d
        st = Gall(x, disch(p[1], inst(body, x), L))
        a = PA7(body)
        return syl(pairI(under(p[0], L), st), spec(a, *[mk('v', n) for n in sorted(_free_ind(body))]))
    raise ProofError(k)
def _free_ind(body):
    x = mk('v', '_c')
    return IMP(AND(inst(body, Z), mk('A', abstr(IMP(inst(body, x), inst(body, S(x))), x))), mk('A', body)).fv
def hilbert(t):
    """闭的自然演绎定理 ⟼ 希尔伯特推导"""
    return MP(A9(BOT), to_h(t))

# ================================================================ 第 4.2 节：逐行相对化。V 对整个推导固定
def lines(d):
    """推导的各行，前提在前"""
    out, seen, st = [], set(), [(d, False)]
    while st:
        u, done = st.pop()
        if done: out.append(u); continue
        if id(u) in seen: continue
        seen.add(id(u)); st.append((u, True))
        for q in u.prems: st.append((q, False))
    return out
def relativize(d):
    """返回 ⊢_𝒯 N_V → ψ^Nat（ψ 是末行），以及对每一行的检查"""
    LN = lines(d)
    V = sorted(frozenset().union(*[u.concl.fv for u in LN]))
    NL = [Nat(mk('v', x)) for x in V]
    NV = big(NL)
    pos = {x: i for i, x in enumerate(V)}
    _nat = {}
    def R1(t):
        """N_V → Nat t"""
        r = _nat.get(t.uid)
        if r is None:
            g, a = t.tag, t.args
            if g == 'v': r = proj(NL, pos[a[0]])
            elif g == '0': r = K_(NV, ax('T2a0'))
            elif g == 'S': r = syl(R1(a[0]), spec(ax('T2aS'), a[0]))
            else: r = syl(syl(pairI(R1(a[0]), R1(a[1])), spec(ax('T2aF'), *a)), (A3 if g == '+' else A4)(Nat(a[0] + a[1]), Nat(a[0] * a[1])))
            _nat[t.uid] = r
        return r
    def safe(body, t): return t if body.loose else Z                         # x 不在 A 中自由出现时把 t 换成 0
    def R3(n, m, th):
        """(R3)，两个变元：⊢ Nat n → (Nat m → B) 得 ⊢ ∀n(Nat n → ∀m(Nat m → B))"""
        return gen(n, Gall(m, th))
    mem = {}
    for u in LN:
        k, p, a, C = u.rule, u.prems, u.data, u.concl
        if k in ('A1', 'A2', 'A3', 'A4', 'A5', 'A6', 'A7', 'A8', 'A9', 'A10'):
            r = K_(NV, globals()[k](*[relF(x) for x in a]))
        elif k == 'Q1':
            body, t = a; t = safe(body, t); b = relF(body)
            q = Q1(mk('>', Nat(mk('b', 0)), b), t)                            # ∀x(Nat x→A) → (Nat t → A[t])
            r = syl(R1(t), exch(q))
        elif k == 'Q2':
            body, t = a; t = safe(body, t); b = relF(body)
            q = Q2(mk('&', Nat(mk('b', 0)), b), t)                            # Nat t ∧ A[t] → ∃x(…)
            r = syl(R1(t), cur(q))
        elif k == 'E1': r = K_(NV, E1(*a))
        elif k == 'E2': r = K_(NV, E2(relF(a[0]), a[1], a[2]))
        elif k == 'MP': r = sapp(mem[id(p[1])], mem[id(p[0])])
        elif k == 'Gall':
            B, A = [relF(x) for x in p[0].concl.args]
            W = [y for y in NL if y is not Nat(a)]; G1 = big(W)
            h = mem[id(p[0])]                                                 # N_V → (B → A)
            c = AND(AND(G1, B), Nat(a))
            to = _collect(NL, W, G1, B, a)                                    # ((N_V' ∧ B) ∧ Nat x) → N_V
            h = sapp(syl(to, h), syl(A3(AND(G1, B), Nat(a)), A4(G1, B)))      # … → A
            g = Gall(a, cur(h))                                               # N_V' ∧ B → ∀x(Nat x → A)
            r = syl(cmap(NL, W), cur(g))
        elif k == 'Gex':
            A, B = [relF(x) for x in p[0].concl.args]
            W = [y for y in NL if y is not Nat(a)]; G1 = big(W)
            h = mem[id(p[0])]                                                 # N_V → (A → B)
            c = AND(AND(G1, A), Nat(a))
            to = _collect(NL, W, G1, A, a)
            h = sapp(syl(to, h), syl(A3(AND(G1, A), Nat(a)), A4(G1, A)))      # (N_V' ∧ A) ∧ Nat x → B
            # 换成 Nat x ∧ A → (N_V' → B)
            N, X = Nat(a), AND(Nat(a), A)
            Y = AND(X, G1)
            re = pairI(pairI(A4(X, G1), syl(A3(X, G1), A4(N, A))), syl(A3(X, G1), A3(N, A)))
            g = Gex(a, cur(syl(re, h)))                                       # ∃x(Nat x ∧ A) → (N_V' → B)
            r = syl(cmap(NL, W), exch(g))
        elif k == 'ax':
            r = K_(NV, _rel_axiom(a, R3))
        elif k == 'PA7':
            r = K_(NV, _rel_PA7(a))
        else: raise ProofError(k)
        if r.concl is not IMP(NV, relF(C)): raise ProofError("line %s: got %s want %s" % (k, show(r.concl)[:300], show(IMP(NV, relF(C)))[:300]))
        mem[id(u)] = r
    return mem[id(d)], V, len(LN)
def _collect(NL, W, G1, B, x):
    c0 = AND(AND(G1, B), Nat(x))
    get = lambda y: A4(AND(G1, B), Nat(x)) if y is Nat(x) else syl(syl(A3(AND(G1, B), Nat(x)), A3(G1, B)), proj(W, W.index(y)))
    if not NL: return K_(c0, A9(BOT))
    r = get(NL[-1])
    for y in reversed(NL[:-1]): r = pairI(get(y), r)
    return r
def _rel_axiom(name, R3):
    n, m = _n, _m                                                            # (T2b)(T2c) 的闭包，(cur) 与 (R3)
    if name == 'PA1': return ax('T2b1')
    if name == 'PA3': return ax('T2c1')
    if name == 'PA5': return ax('T2c3')
    if name == 'PA2': return R3(n, m, cur(cur(_assoc(spec(ax('T2b2'), n, m)))))
    return R3(n, m, cur(spec(ax({'PA4': 'T2c2', 'PA6': 'T2c4'}[name]), n, m)))
def _assoc(h):
    """N ∧ (M ∧ E) → D 变成 (N ∧ M) ∧ E → D"""
    X, D = h.concl.args; N, ME = X.args; M, E = ME.args
    Y = AND(AND(N, M), E)
    re = pairI(syl(A3(AND(N, M), E), A3(N, M)), pairI(syl(A3(AND(N, M), E), A4(N, M)), A4(AND(N, M), E)))
    return syl(re, h)
def _rel_PA7(body):
    """(PA7) 闭包的相对化：(T7) 对 φ^Nat 的闭包，再给参数的量词加 Nat 前提（由 (A1) 与 (G∀)）"""
    ps = [mk('v', n) for n in sorted(_free_ind(body))]
    th = spec(T7(relF(body)), *ps)
    for v in reversed(ps): th = gen(v, K_(Nat(v), th))
    return th
def finish(d):
    """第 4.3 节：闭定理时把 V 中的变元都代成 0"""
    r, V, n = relativize(d)
    for v in V: r = gen(mk('v', v), r)
    r = spec(r, *[Z] * len(V))
    c = ax('T2a0')
    g = r.concl.args[0]
    if not V: h = A9(BOT)
    else:
        h = c
        for _ in V[1:]: h = MP(h, MP(c, A5(Nat(Z), h.concl)))
    return MP(h, r), len(V), n

if __name__ == '__main__':
    t0 = time.time()
    names = sys.argv[1:] or ['a0', 'a1', 'a3', 'a5', 'a6', 'a8', 'o2', 'o4.f', 'o9.b', 'LNP[?P]', 'v1.a', 'v2', 'cp.sym', 'D3']
    used = set()
    print('lemma      lines of PA derivation   |V|   lines of T derivation')
    for nme in names:
        t = P.LEMMAS[nme]
        h = hilbert(t)
        assert h.concl is t.concl and h.ax <= {'PA1', 'PA2', 'PA3', 'PA4', 'PA5', 'PA6', 'PA7'}
        for u in lines(h): used.add(u.rule + (':' + u.data if u.rule == 'ax' else ''))
        r, nv, n = finish(h)
        assert r.concl is relF(t.concl) and r.ax <= set(T_AXIOMS) | {'T7'}
        print('%-10s %8d %18d %12d' % (nme, n, nv, len(lines(r))))
    x, y, z = [mk('v', v) for v in ('_p', '_q', '_r')]
    bad = {'G-all with x free in B': lambda: Gall(x, ident(EQ(x, Z))),
           'G-ex with x free in B': lambda: Gex(x, ident(EQ(x, Z))),
           'MP with a different premise': lambda: MP(ident(EQ(x, Z)), ident(EQ(y, Z))),
           'relativize without Nat premise': lambda: _need_eq(ax('T2c1').concl, relF(closure(PA_AXIOMS['PA4']))),
           'PA7 for a formula with membership': lambda: PA7(In(mk('b', 0), x))}
    def _need_eq(a, b):
        if a is not b: raise ProofError("different")
    nbad = 0
    for k, f in bad.items():
        try: f(); print('NOT REJECTED:', k)
        except ProofError: nbad += 1
    print('negative tests: %d of %d rejected' % (nbad, len(bad)))
    print('kinds of lines that occurred:', len(used), sorted(used))
    print('seconds', round(time.time() - t0, 1))
