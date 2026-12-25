#!/usr/bin/env python3
"""对 l0_check.py 的 106 条声明做两件事：
1. 依赖图：final_ar 用到了哪些声明（第 9.2 节“用到／没用到”的清单由此核对）；
2. 变异试验：把一条定理的陈述改动一处（0 换成 1、true 与 false 互换、succ t 换成 t），原来的证明项必须被拒绝。
"""
import sys, os, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import minikernel as K
from minikernel import mk, Const, ENV, DECLS, Tm, ZERO, FF, TT, SUCC, S, conv, infer, sort_of
import l0_check as L

def consts(t, acc, seen):
    st = [t]
    while st:
        u = st.pop()
        if u.uid in seen: continue
        seen.add(u.uid)
        if u.tag == 'c': acc.add(u.x)
        st.extend(x for x in (u.x, u.y) if isinstance(x, Tm))
    return acc
def deps(n):
    out, st = set(), [n]
    while st:
        m = st.pop()
        if m in out: continue
        out.add(m); ty, val, _ = ENV[m]
        a = consts(ty, set(), set())
        if val is not None: consts(val, a, set())
        st.extend(a - out)
    return out
D = deps('final_ar')
print('declarations in l0_check.py :', len(DECLS))
print('used by final_ar            :', len([d for d in DECLS if d in D]))
print('not used by final_ar        :', [d for d in DECLS if d not in D])
print('inductive-type constants used:', sorted(d for d in D if ENV[d][1] is None))

def positions(t):
    """可以改动的位置（路径）"""
    out, st = [], [(t, ())]
    while st:
        u, p = st.pop()
        if u is ZERO: out.append((p, 'zero'))
        elif u is TT: out.append((p, 'true'))
        elif u is FF: out.append((p, 'false'))
        elif u.tag == 'a' and u.x is SUCC: out.append((p, 'succ')); st.append((u.y, p + (1,)))
        elif u.tag in ('a', 'l', 'p'):
            st.append((u.x, p + (0,))); st.append((u.y, p + (1,)))
    return out
def change(t, p, kind):
    if not p: return {'zero': lambda: S(ZERO), 'true': lambda: FF, 'false': lambda: TT, 'succ': lambda: t.y}[kind]()
    if p[0] == 0: return mk(t.tag, change(t.x, p[1:], kind), t.y)
    return mk(t.tag, t.x, change(t.y, p[1:], kind))
rnd = random.Random(160)
t0 = time.time(); tried = bad = 0; kept = []
for n in [d for d in DECLS if d in D]:
    ty, val, _ = ENV[n]
    if sort_of(ty) != 0: continue                       # 只对定理
    ps = positions(ty)
    for p, k in rnd.sample(ps, min(8, len(ps))):
        new = change(ty, p, k)
        if new is ty: continue
        tried += 1
        try: ok = sort_of(new) == 0 and conv(infer(val), new)
        except K.KernelError: ok = False
        if ok: kept.append((n, k, K.show(new)[:160]))
        else: bad += 1
print('mutated statements          : %d tried, %d rejected' % (tried, bad))
for x in kept: print('  still accepted:', x)
print('seconds', round(time.time() - t0, 1))
