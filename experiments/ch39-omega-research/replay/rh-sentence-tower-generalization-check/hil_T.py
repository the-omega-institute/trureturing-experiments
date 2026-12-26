#!/usr/bin/env python3
"""第 7 节末，独立复核者所写：把 T_𝔑 里的自然演绎推导（oneway.py 的 Φ_ar^Nat → Φ，与 t_side.py 的 Φ ↔ Φ_ar^Nat）逐条变成正文第 1.2 节的希尔伯特推导。
变换与希尔伯特检查器 class H 取 ../rh-sentence-arithmetic-interface-check/ 的 hilbert.py（未改）；这里只加 T_𝔑 的非逻辑公理，一律写成闭公式：
(T2) 的闭包，(T7) 的闭包，(T5) 照正文 ∀l(Nat l → ∀p̄(Suc l → ∃X …))，(N3) 三条闭等式。经 run_all.sh premise 运行。"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.setrecursionlimit(100000)
import fol, hilbert as HB
from fol import *
from hilbert import *
from hilbert import _h
from t_side import theorem_A, relF, PhiAr, Phi
from oneway import oneway

_l = mk('v', '_l')
def T5ax(body):
    """正文 (T5) 的闭公式：∀l(Nat l → ∀p̄(Suc l → ∃X(Lv(X,l) ∧ ∀x(x∈X ↔ Lv(x,l⁻) ∧ φ))))；φ 是任意公式，参数按名字排序"""
    if '_l' in body.fv: raise ProofError('T5ax')
    ps = sorted(body.fv); A = IMP(fol.Suc(_l), fol._t5concl(_l, mk('pd', _l), body))
    for n in reversed(ps): A = mk('A', abstr(A, mk('v', n)))
    A = mk('A', abstr(IMP(Nat(_l), A), _l))
    if A.fv: raise ProofError('T5ax')
    return _h(A, 'T5', (), body, 'T5'), ps
one = S(Z)
N3 = {'N3a': EQ(mk('ix', one), one), 'N3b': EQ(mk('kd', one), one), 'N3c': EQ(mk('pd', one), Z)}
def n3(k): return _h(N3[k], 'ax', (), k, 'N3')

def match(p, t, s):
    """把闭包前的公理 p（变元 _a、_b）配到实例 t，得代入 s"""
    if p.tag == 'v' and p.args[0] in ('_a', '_b'):
        n = p.args[0]
        if n in s: return s[n] is t
        s[n] = t; return True
    if p.tag != t.tag or len(p.args) != len(t.args): return False
    return all(match(a, b, s) if type(a) is fol.Nd else a == b for a, b in zip(p.args, t.args))
def inst_ax(C):
    for name, A in HB.T_AXIOMS.items():
        s = {}
        if match(A, C, s):
            r = spec(ax(name), *[s[n] for n in sorted(A.fv)])
            if r.concl is C: return r
    raise ProofError('没有配到公理：' + show(C)[:200])
old = HB._to_h
def new(t):
    k, d, C = t.rule, t.data, t.concl; G = big(HB.lst(t.hyps))
    if k in ('T2a', 'T2b', 'T2c'): return K_(G, inst_ax(C))
    if k == 'T7':
        a = T7(d); return K_(G, spec(a, *[mk('v', n) for n in sorted(HB._free_ind_T7(d))]))
    if k == 'N3': return K_(G, next(n3(x) for x in N3 if N3[x] is C))
    if k == 'T5':
        l, body = d; a, ps = T5ax(body)
        if l is not one: raise ProofError('只用到 l := S0')
        nl = MP(ax('T2a0'), spec(ax('T2aS'), Z))                              # Nat(S0)
        r = spec(MP(nl, spec(a, l)), *[mk('v', n) for n in ps])               # Suc(S0) → ∃X …
        return K_(G, K_(Nat(l), r))
    return old(t)
def fv7(body):
    x = mk('v', '_c'); st = mk('A', abstr(IMP(Nat(x), inst(body, x), inst(body, S(x))), x))
    return IMP(AND(inst(body, Z), st), mk('A', abstr(IMP(Nat(x), inst(body, x)), x))).fv
HB._free_ind_T7 = fv7; HB._to_h = new

OK = []
def report(name, t, want):
    h = hilbert(t); L = lines(h); kinds = {}
    for u in L: kinds[u.rule] = kinds.get(u.rule, 0) + 1
    print('%s：希尔伯特推导的末行就是所要的闭公式 %s；没有自由变元 %s；行数 %d；非逻辑公理 %s' % (name, h.concl is want, not h.concl.fv, len(L), ' '.join(sorted(h.ax))))
    print('   各种规则的行数', {k: kinds[k] for k in sorted(kinds)}); OK.append(h.concl is want and not h.concl.fv); return L
def recheck(L):
    """不用 class H 的构造函数，另行逐行复查：每行只凭 rule、prems、data 重算结论"""
    pos = {}; bad = 0; logic = {n: getattr(HB, n) for n in ('A1', 'A2', 'A3', 'A4', 'A5', 'A6', 'A7', 'A8', 'A9', 'A10', 'Q1', 'Q2', 'E1', 'E2')}
    for i, u in enumerate(L):
        if any(id(p) not in pos for p in u.prems): bad += 1
        pos[id(u)] = i; k, p, d, C = u.rule, u.prems, u.data, u.concl
        if k in logic: ok = logic[k](*d).concl is C
        elif k == 'MP': ok = p[1].concl.tag == '>' and p[1].concl.args[0] is p[0].concl and p[1].concl.args[1] is C
        elif k == 'Gall': B, A = p[0].concl.args; ok = p[0].concl.tag == '>' and d.args[0] not in B.fv and C is mk('>', B, mk('A', abstr(A, d)))
        elif k == 'Gex': A, B = p[0].concl.args; ok = p[0].concl.tag == '>' and d.args[0] not in B.fv and C is mk('>', mk('E', abstr(A, d)), B)
        elif k == 'ax': ok = (C is N3[d]) if d in N3 else (C is closure(HB.T_AXIOMS[d]))
        elif k == 'T7': ok = T7(d).concl is C
        elif k == 'T5': ok = T5ax(d)[0].concl is C
        else: ok = False
        bad += not ok
    return bad
if __name__ == '__main__':
    t0 = time.time(); t, _ = oneway(); L = report('Φ_ar^Nat → Φ', t, IMP(relF(PhiAr()), Phi())); b1 = recheck(L); print('   另行逐行复查，不符', b1, '；秒', round(time.time() - t0, 1))
    tA, _ = theorem_A(); L = report('Φ ↔ Φ_ar^Nat', tA, IFF(Phi(), relF(PhiAr()))); b2 = recheck(L); print('   另行逐行复查，不符', b2, '；(T5) 公理', sum(u.rule == 'T5' for u in L), '条，(T7) 公理', len({id(u.data) for u in L if u.rule == 'T7'}), '条；秒', round(time.time() - t0, 1))
    ok = len(OK) == 2 and all(OK) and b1 == b2 == 0; print('RESULT: as stated' if ok else 'RESULT: FAILED'); sys.exit(0 if ok else 1)
