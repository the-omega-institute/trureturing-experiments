#!/usr/bin/env python3
"""核对：复核方 60_arith.mini 里手写的 PhiArStar，完全展开后，是否就是 Φ_ar^Nat 的译式 *（原文第 4 节）。

做法：用自写的小解析器读出 PhiArStar 用到的各个 def（只读，不运行对方的程序），展开到原始符号
SD, Lv0, eqv, zeroD, succD, addD, mulD 与 ∀ → ∧ ¬；另一边从本目录的语法树 relF(PhiAr()) 机械翻译。两边比较到约束变元换名。
"""
import re, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
MINI = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'rh-sentence-zero-axiom-interpretation-check')
import t_side as T
import fol

# ---------------------------------------------------------------- 解析
TOK = re.compile(r"\s+|--[^\n]*|(∀|→|∧|¬|:=|[(),:]|[A-Za-z_][A-Za-z0-9_']*|\d+)")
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
    def expr(self):                       # A → B，右结合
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
            self.nx(':'); ty = self.nx(); self.nx(',')
            if ty != 'D': raise SyntaxError("binder type")
            b = self.expr()
            for x in reversed(xs): b = ('A', x, b)
            return b
        return self.appl()
    def atom(self):
        if self.pk() == '(':
            self.nx(); e = self.expr(); self.nx(')'); return e
        return ('id', self.nx())
    def appl(self):
        f = self.atom(); a = []
        while self.pk() is not None and (self.pk() == '(' or re.match(r"[A-Za-z_]", self.pk())): a.append(self.atom())
        return ('app', f, a) if a else f
DEFS = {}
def load(fn, names):
    s = open(os.path.join(MINI, fn), encoding='utf-8').read()
    s = re.sub(r"--[^\n]*", "", s)
    for m in re.finditer(r"^def ([A-Za-z0-9_']+)(.*?):=(.*?)(?=^(?:def|theorem|prim)\b|\Z)", s, re.S | re.M):
        if m.group(1) in names:
            ps = []
            for g in re.findall(r"\(([^()]*)\)", m.group(2)): ps += g.split(':')[0].split()
            p = Ps(toks(m.group(3))); body = p.expr()
            if p.pk() is not None: raise SyntaxError("trailing tokens in " + m.group(1))
            DEFS[m.group(1)] = (ps, body)
need50 = ['LeStar', 'DvdStar', 'CMStar', 'ehat']
need60 = ['muD', 'BtStar', 'GrAr', 'oneD', 'StPwA', 'StFactA', 'StAA', 'StIsqA', 'StBlA', 'PsiAr', 'RArStar', 'PhiArStar']
load('50_repr.mini', need50); load('60_arith.mini', need60)
assert set(DEFS) == set(need50 + need60), set(need50 + need60) - set(DEFS)

# ---------------------------------------------------------------- 展开（约束变元用层号）
PRIM = {'SD': 1, 'Lv0': 2, 'eqv': 2, 'succD': 1, 'addD': 2, 'mulD': 2}
def ev(e, env, lv):
    k = e[0]
    if k == 'F': return ('F',)
    if k in ('>', '&'): return (k, ev(e[1], env, lv), ev(e[2], env, lv))
    if k == 'A': return ('A', ev(e[2], {**env, e[1]: ('v', lv)}, lv + 1))
    f, a = (e[1], e[2]) if k == 'app' else (e, [])
    args = [ev(x, env, lv) if not callable_name(x, env) else closure_of(x, env, lv) for x in a]
    n = f[1]
    if n in env: return env[n](args, lv) if callable(env[n]) else env[n]
    if n == 'zeroD': return ('0',)
    if n in PRIM:
        assert len(args) == PRIM[n], n
        return (n,) + tuple(args)
    ps, body = DEFS[n]
    assert len(ps) == len(args), n
    return ev(body, dict(zip(ps, args)), lv)
def callable_name(x, env):
    """部分应用的谓词，如 StPwA a、StFactA"""
    n = x[1][1] if x[0] == 'app' else (x[1] if x[0] == 'id' else None)
    return n in DEFS and n.startswith('St')
def closure_of(x, env, lv):
    n, pre = (x[1][1], x[2]) if x[0] == 'app' else (x[1], [])
    pre = [ev(y, env, lv) for y in pre]
    ps, body = DEFS[n]
    return lambda args, l: ev(body, dict(zip(ps, pre + args)), l)
theirs = ev(('id', 'PhiArStar'), {}, 0)

# ---------------------------------------------------------------- 原文第 4 节的翻译 *
def st_t(t, env):
    g, a = t.tag, t.args
    if g == 'v': return env[a[0]]
    if g == '0': return ('0',)
    return ({'S': 'succD', '+': 'addD', '*': 'mulD'}[g],) + tuple(st_t(x, env) for x in a)
def star(A, env, lv):
    g, a = A.tag, A.args
    if g == '=': return ('eqv', st_t(a[0], env), st_t(a[1], env))
    if g == 'F': return ('F',)
    if g == 'P' and a[0] == 'Lv0': return ('Lv0', st_t(a[1], env), st_t(a[2], env))
    if g in '&>': return (g, star(a[0], env, lv), star(a[1], env, lv))
    x = fol.fresh('z'); b = star(fol.inst(a[0], x), {**env, x.args[0]: ('v', lv)}, lv + 1); sd = ('SD', ('v', lv))
    if g == 'A': return ('A', ('>', sd, b))
    return ('>', ('A', ('>', sd, ('>', b, ('F',)))), ('F',))
mine = star(T.relF(T.PhiAr()), {}, 0)
def size(e): return 1 + sum(size(x) for x in e if isinstance(x, tuple))
print('definitions read:', len(DEFS))
print('size of the unfolded formula: theirs %d, mine %d' % (size(theirs), size(mine)))
print('identical up to renaming of bound variables:', theirs == mine)
wrong = star(T.relF(fol.ALL(lambda m: fol.IMP(T.Le(T.TWO, m), T.Rar(m)))), {}, 0)
print('altered formula identical (must be False):', theirs == wrong)
