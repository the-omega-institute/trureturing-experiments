#!/usr/bin/env python3
"""核对：t_side.py 里按原文 §9.1 写的 Φ 的语法树，其译式 *（原文第 4 节）是否与复核方 50_repr.mini 手写的 PhiStar 相同。

复核方把 π(u,v) 写成 natD (pr (toNat u) (toNat v))，所以两边的数项先用 DF5、DF6 化成正规形再比较：
zeroD ≡ natD 0，succD a ≡ natD (succ (toNat a))，addD、mulD 同理，toNat (natD n) ≡ n；另外只展开 def（δ）。
公式的结构（量词次序、SD 与 Lv0 前提、合取次序）不作任何整理。只读，不运行对方的程序。
"""
import re, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
MINI = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'rh-sentence-zero-axiom-interpretation-check')
import t_side as T
import fol

# ---------------------------------------------------------------- 解析
TOK = re.compile(r"\s+|--[^\n]*|(∀|→|∧|¬|:=|[(),:+*]|[A-Za-z_][A-Za-z0-9_']*|\d+)")
def toks(s):
    out, i = [], 0
    while i < len(s):
        m = TOK.match(s, i)
        if not m: raise SyntaxError(s[i:i + 40])
        if m.group(1): out.append(m.group(1))
        i = m.end()
    return out
class Ps:
    def __init__(self, t): self.t, self.i = t, 0
    def pk(self): return self.t[self.i] if self.i < len(self.t) else None
    def nx(self, w=None):
        x = self.pk()
        if w is not None and x != w: raise SyntaxError("want %s got %s" % (w, x))
        self.i += 1
        return x
    def expr(self):
        a = self.conj()
        if self.pk() == '→': self.nx(); return ('>', a, self.expr())
        return a
    def conj(self):
        a = self.un()
        if self.pk() == '∧': self.nx(); return ('&', a, self.conj())
        return a
    def un(self):
        if self.pk() == '¬':
            self.nx(); return ('>', self.un(), ('F',))
        if self.pk() == '∀':
            self.nx(); xs = []
            while self.pk() != ':': xs.append(self.nx())
            self.nx(':')
            if self.nx() != 'D': raise SyntaxError("binder type")
            self.nx(',')
            b = self.expr()
            for x in reversed(xs): b = ('A', x, b)
            return b
        return self.sum()
    def sum(self):
        a = self.prod()
        while self.pk() == '+': self.nx(); a = ('app', ('id', '+'), [a, self.prod()])
        return a
    def prod(self):
        a = self.appl()
        while self.pk() == '*': self.nx(); a = ('app', ('id', '*'), [a, self.appl()])
        return a
    def atom(self):
        if self.pk() == '(':
            self.nx(); e = self.expr(); self.nx(')'); return e
        return ('id', self.nx())
    def appl(self):
        f = self.atom(); a = []
        while self.pk() is not None and re.match(r"[(A-Za-z_0-9]", self.pk()): a.append(self.atom())
        return ('app', f, a) if a else f
DEFS = {}
def load(fn, names):
    s = re.sub(r"--[^\n]*", "", open(os.path.join(MINI, fn), encoding='utf-8').read())
    for m in re.finditer(r"^def ([A-Za-z0-9_']+)(.*?):=(.*?)(?=^(?:def|theorem|prim)\b|\Z)", s, re.S | re.M):
        if m.group(1) in names:
            ps = []
            for g in re.findall(r"\(([^()]*)\)", m.group(2)): ps += g.split(':')[0].split()
            p = Ps(toks(m.group(3))); body = p.expr()
            if p.pk() is not None: raise SyntaxError("trailing tokens in " + m.group(1))
            DEFS[m.group(1)] = (ps, body)
need = {'50_repr.mini': ['LeStar', 'DvdStar', 'GrL', 'StepPw', 'StepFact', 'StepA', 'StepIsq', 'StepBl', 'CMStar', 'ehat', 'Psi', 'RStar', 'PhiStar'],
        '40_nat.mini': ['pr'], '10_model.mini': ['zeroD', 'succD', 'addD', 'mulD']}
for fn, ns in need.items(): load(fn, ns)
assert set(DEFS) == set(sum(need.values(), []))

# ---------------------------------------------------------------- 正规形
def natD(n): return ('natD', n)
def toNat(a): return a[1] if a[0] == 'natD' else ('toNat', a)          # DF5
NUM = {'succ': 1, '+': 2, '*': 2}
def num(k): return ('zero',) if k == 0 else ('succ', num(k - 1))
def ev(e, env, lv):
    k = e[0]
    if k == 'F': return ('F',)
    if k in ('>', '&'): return (k, ev(e[1], env, lv), ev(e[2], env, lv))
    if k == 'A': return ('A', ev(e[2], {**env, e[1]: ('v', lv)}, lv + 1))
    f, a = (e[1], e[2]) if k == 'app' else (e, [])
    n = f[1]
    if n in env and callable(env[n]): return env[n]([ev(x, env, lv) for x in a], lv)
    if n in env:
        assert not a
        return env[n]
    if n.isdigit(): return num(int(n))
    if n == 'zero': return num(0)
    if n in DEFS:
        ps, body = DEFS[n]
        args = [ev(x, env, lv) for x in a]
        if len(args) < len(ps):                                          # 部分应用的谓词 StepPw a 等
            assert n.startswith('Step') and len(args) == len(ps) - 1
            return lambda more, l: ev(body, dict(zip(ps, args + more)), l)
        assert len(ps) == len(args), n
        return ev(body, dict(zip(ps, args)), lv)
    args = [ev(x, env, lv) for x in a]
    if n == 'natD': return natD(*args)
    if n == 'toNat': return toNat(*args)
    if n in NUM:
        assert len(args) == NUM[n]; return (n,) + tuple(args)
    assert n in ('SD', 'Lv0', 'eqv', 'mem') and len(args) == (1 if n == 'SD' else 2), n
    return (n,) + tuple(args)
theirs = ev(('id', 'PhiStar'), {}, 0)

def tm(t, env):
    g, a = t.tag, t.args
    if g == 'v': return env[a[0]]
    if g == '0': return natD(num(0))
    return natD(({'S': 'succ', '+': '+', '*': '*'}[g],) + tuple(toNat(tm(x, env)) for x in a))   # DF6
def star(A, env, lv):
    g, a = A.tag, A.args
    if g == '=': return ('eqv', tm(a[0], env), tm(a[1], env))
    if g == 'F': return ('F',)
    if g == 'P': return ({'Lv0': 'Lv0', 'in': 'mem'}[a[0]], tm(a[1], env), tm(a[2], env))
    if g in '&>': return (g, star(a[0], env, lv), star(a[1], env, lv))
    x = fol.fresh('z'); b = star(fol.inst(a[0], x), {**env, x.args[0]: ('v', lv)}, lv + 1); sd = ('SD', ('v', lv))
    if g == 'A': return ('A', ('>', sd, b))
    return ('>', ('A', ('>', sd, ('>', b, ('F',)))), ('F',))
mine = star(T.Phi(), {}, 0)
def size(e): return 1 + sum(size(x) for x in e if isinstance(x, tuple))
print('definitions read:', len(DEFS))
print('size after unfolding: theirs %d, mine %d' % (size(theirs), size(mine)))
print('Phi* identical to PhiStar up to renaming, DF5 and DF6:', theirs == mine)
wrong = star(T.ALLn(lambda m: T.IMP(T.LeN(T.TWO, m), T.R(m))), {}, 0)
print('altered formula identical (must be False):', theirs == wrong)
