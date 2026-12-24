#!/usr/bin/env python3
"""第 3 节用到的半环恒等式 e1-e18 的精确核对（只用标准库）。

项按 (SR) 的定义展开成“单项式的多重集”：
  M(x)={x}, M(0)=空, M(St)=M(t)+{1}, M(t+u)=M(t)+M(u), M(t*u)={pq}.
两边多重集相同，则由 (SR)，PA 证明两个项相等。
另外对每条恒等式做一次“改错”试验：右边加 1 后必须不相等（防止核对恒真）。
"""
import re
from collections import Counter

# ---- 小解析器：S(...)、+、*、括号、变量、0、1 ----
TOK = re.compile(r"\s*(?:([A-Za-z_][A-Za-z0-9_']*)|([01])|(.))")

def tokenize(s):
    out, pos = [], 0
    while pos < len(s):
        m = TOK.match(s, pos)
        pos = m.end()
        out.append(m.group(1) or m.group(2) or m.group(3))
    return [t for t in out if t.strip()]

def parse(s):
    toks = tokenize(s)
    def atom(i):
        t = toks[i]
        if t == '(':
            e, i = add(i + 1); assert toks[i] == ')'; return e, i + 1
        if t == 'S' and i + 1 < len(toks) and toks[i + 1] == '(':
            e, i = add(i + 2); assert toks[i] == ')'; return ('S', e), i + 1
        if t == '0': return ('0',), i + 1
        if t == '1': return ('S', ('0',)), i + 1
        assert re.match(r"[A-Za-z_]", t), t
        return ('v', t), i + 1
    def mul(i):
        e, i = atom(i)
        while i < len(toks) and toks[i] == '*':
            f, i = atom(i + 1); e = ('*', e, f)
        return e, i
    def add(i):
        e, i = mul(i)
        while i < len(toks) and toks[i] == '+':
            f, i = mul(i + 1); e = ('+', e, f)
        return e, i
    e, i = add(0)
    assert i == len(toks), s
    return e

def M(t):
    k = t[0]
    if k == 'v': return Counter({(t[1],): 1})
    if k == '0': return Counter()
    if k == 'S': return M(t[1]) + Counter({(): 1})
    if k == '+': return M(t[1]) + M(t[2])
    r = Counter()
    a, b = M(t[1]), M(t[2])
    for p, x in a.items():
        for q, y in b.items():
            r[tuple(sorted(p + q))] += x * y
    return r

ID = [
 ("e1  D1",  "S(q)*m + 0", "q*m + m"),
 ("e2  D2",  "(S(q)+e)*m + w'", "q*m + (m + (e*m + w'))"),
 ("e3  D4",  "(q+q')*m + w", "(q*m + w) + q'*m"),
 ("e4  v5",  "S(q')*S(z')", "S(q'*S(z') + z')"),
 ("e5  Bez", "S(q*(x*m'))*P", "P + (q*m')*(x*P)"),
 ("e6  Bez", "(q*g+r) + (q*m')*(u*S(m')+g)", "(q*g + q*(m'*u))*S(m') + r"),
 ("e7  Bez", "(q*(x*m')+m)*P", "(q*m')*(x*P) + m*P"),
 ("e8  Bez", "(q*m')*(u*S(m')+g) + (S(m')*P' + (q*g+r))", "((q*(m'*u)+P')+q*g)*S(m') + r"),
 ("e9  Eu",  "(a*x)*y", "a*(x*y)"),
 ("e10 Eu",  "(u*z+1)*y", "(u*y)*z + y"),
 ("e11 Cop", "S((S(i)+s)*D)", "S(S(i)*D) + s*D"),
 ("e12 Cop", "S(i+s)", "S(i)+s"),
 ("e13 CRT", "(q*m+r0) + (x*(r+e))*P", "(q*m+r0) + (r+e)*(x*P)"),
 ("e14 CRT", "(q*m+r0) + (r+e)*(u*m+1)", "((q+(r+e)*u)*m + (r0+e)) + r"),
 ("e15 CRT", "((q+(r+e)*u)*m + m) + r", "S(q+(r+e)*u)*m + r"),
 ("e16 Pair","(S(a+b)+e)*(S(a+b)+e) + a'",
             "((a+b)*(a+b)+a) + S(((b+(a+b))+((a+b)*e+(a+b)*e))+((e+e)+(e*e+a')))"),
 ("e17 o8",  "(1+d)*x", "x + d*x"),
 ("e18 B0",  "S(S(0)*g)", "S(g)"),
]

ok = True
for name, l, r in ID:
    a, b = M(parse(l)), M(parse(r))
    same = a == b
    wrong = M(('S', parse(r))) == a
    ok &= same and not wrong
    print(f"{name:9s} {'ok' if same and not wrong else 'FAIL'}   {l}  =  {r}")
print("all identities:", "ok" if ok else "FAIL")
