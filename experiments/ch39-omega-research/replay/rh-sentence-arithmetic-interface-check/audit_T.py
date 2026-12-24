#!/usr/bin/env python3
"""核查定理 A 的推导里 (T5_0) 与 (T7) 各用了哪些实例。"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t_side import *

def nat_bounded(A):
    """A 的每个量词都限制在 Nat 上（没有对集合的量词）"""
    if A.tag == 'A':
        b = A.args[0]
        return b.tag == '>' and b.args[0] is Nat(mk('b', 0)) and nat_bounded(b.args[1])
    if A.tag == 'E':
        b = A.args[0]
        return b.tag == '&' and b.args[0] is Nat(mk('b', 0)) and nat_bounded(b.args[1])
    return all(nat_bounded(x) for x in A.args if type(x) is Nd and x.sort == FORM)
def has_in(A): return 'in' in A.preds
def set_vars(A, acc):
    if A.tag == 'P' and A.args[0] == 'in': acc.add(A.args[2])
    for x in A.args:
        if type(x) is Nd: set_vars(x, acc)
    return acc

tA, _ = theorem_A()
seen, st, t5, t7 = set(), [tA], [], []
while st:
    u = st.pop()
    if id(u) in seen: continue
    seen.add(id(u)); st.extend(u.prems)
    if u.rule == 'T5_0': t5.append(u.data)
    if u.rule == 'T7': t7.append(u.data)
print('T5_0 instances:', len(t5), '; all with k = 0:', all(k is Z for k, b in t5),
      '; all bodies arithmetic (quantifiers over Nat only, no membership):', all(nat_bounded(b) and not has_in(b) for k, b in t5))
w = [b for b in t7 if has_in(b)]
print('T7 instances  :', len(t7), '; quantifiers over Nat only:', all(nat_bounded(b) for b in t7),
      '; with a set parameter:', len(w), '; free set variables in those:', [len(set_vars(b, set())) for b in w])
print('T7 instances that are relativized L_ar formulas:', len(t7) - len(w))
