"""小类型检查器：依赖类型、数值宇宙、归纳类型（含索引与函数式递归参数）。
定义等式：beta、delta、iota、函数 eta、（可关闭的）证明无关性。没有公理，没有 K 式归约，没有结构 eta。
Prop = Sort 0，Type = Sort 1，Type 1 = Sort 2。它不是 Lean 内核。
不合格的输入一律抛出 Err。归纳类型在登记时核对，不通过就撤销；能否消去到 Prop 以外由这里计算，不由调用者声明。"""
import sys
sys.setrecursionlimit(200000)

class Err(Exception): pass
OPT = {'PI': True}            # 证明无关性开关
STAT = {'pi': 0}              # 证明无关性实际起作用的次数

class N:
    __slots__ = ('t', 'a', 'b', 'i', 'lb', 'mf', 'inf', 'wh', 'nm', 'op')
    def __call__(self, *xs):
        r = self
        for x in xs: r = A(r, x)
        return r
_tab = {}
def _mk(t, a, b, key, lb, mf):
    n = _tab.get(key)
    if n is None:
        n = N(); n.t = t; n.a = a; n.b = b; n.lb = lb; n.mf = mf
        n.i = len(_tab); n.inf = None; n.wh = None; n.nm = None; n.op = None
        _tab[key] = n
    return n
def V(i): return _mk('v', i, None, ('v', i), i + 1, 0)
def S(n):
    if type(n) is not int or n < 0: raise Err('层级不是自然数：%r' % (n,))
    return _mk('s', n, None, ('s', n), 0, 0)
def C(name, *lv): return _mk('c', name, lv, ('c', name, lv), 0, 0)
def A(f, x): return _mk('a', f, x, ('a', f.i, x.i), max(f.lb, x.lb), max(f.mf, x.mf))
def L(ty, b): return _mk('l', ty, b, ('l', ty.i, b.i), max(ty.lb, b.lb - 1, 0), max(ty.mf, b.mf))
def P(ty, b): return _mk('p', ty, b, ('p', ty.i, b.i), max(ty.lb, b.lb - 1, 0), max(ty.mf, b.mf))
_fv = [0]
def fresh(ty, name='x'):
    if ty.lb: raise Err('fvar type not closed')
    _fv[0] += 1; k = _fv[0]
    n = _mk('f', k, ty, ('f', k), 0, k); n.nm = name; return n
Prop, Type, Type1, Type2 = S(0), S(1), S(2), S(3)

def inst(t, val, k=0, memo=None):
    if t.lb <= k: return t
    if memo is None: memo = {}
    key = (t.i, k); r = memo.get(key)
    if r is not None: return r
    if t.t == 'v':
        if t.a != k: raise Err('inst')
        r = val
    elif t.t == 'a': r = A(inst(t.a, val, k, memo), inst(t.b, val, k, memo))
    elif t.t == 'l': r = L(inst(t.a, val, k, memo), inst(t.b, val, k + 1, memo))
    elif t.t == 'p': r = P(inst(t.a, val, k, memo), inst(t.b, val, k + 1, memo))
    else: raise Err('inst')
    memo[key] = r; return r
def abst(t, x, k=0, memo=None):
    if t.mf < x.a: return t
    if memo is None: memo = {}
    key = (t.i, k); r = memo.get(key)
    if r is not None: return r
    if t is x: r = V(k)
    elif t.t == 'a': r = A(abst(t.a, x, k, memo), abst(t.b, x, k, memo))
    elif t.t == 'l': r = L(abst(t.a, x, k, memo), abst(t.b, x, k + 1, memo))
    elif t.t == 'p': r = P(abst(t.a, x, k, memo), abst(t.b, x, k + 1, memo))
    else: r = t
    memo[key] = r; return r
def lam(ty, fn, name='x'):
    x = fresh(ty, name); return L(ty, abst(fn(x), x))
def pi(ty, fn, name='x'):
    x = fresh(ty, name); return P(ty, abst(fn(x), x))
def arr(*ts):
    r = ts[-1]
    for t in reversed(ts[:-1]): r = P(t, r)
    return r
def lams(xs, body):
    for x in reversed(xs): body = L(x.b, abst(body, x))
    return body
def pis(xs, body):
    for x in reversed(xs): body = P(x.b, abst(body, x))
    return body
def spine(t):
    xs = []
    while t.t == 'a': xs.append(t.b); t = t.a
    xs.reverse(); return t, xs
def opened(t):                                   # 打开一个绑定子，固定使用同一个自由变元
    if t.op is None:
        x = fresh(t.a); t.op = (x, inst(t.b, x))
    return t.op

ENV = {}                                         # name -> dict(ty, val, h, nl, kind...)
_no = [0]
def number(): _no[0] += 1; return _no[0]          # 登记次序：归纳类型的声明只能提到比自己先登记的常量
_cty, _cval = {}, {}
_inst = {}                                       # (归纳类型, 层级) -> 'busy' | 'ok' | 'bad'
def ensure(name, lv):                            # 归纳类型的一个实例第一次用到时核对；不通过则永久作废，并清掉核对期间留下的缓存
    st = _inst.get((name, lv))
    if st in ('ok', 'busy'): return
    if st == 'bad': raise Err('归纳类型没有通过核对：' + name)
    _inst[name, lv] = 'busy'
    try: ENV[name]['chk'](*lv)
    except BaseException: _inst[name, lv] = 'bad'; reset(); raise
    _inst[name, lv] = 'ok'
def cty(c):
    r = _cty.get(c.i)
    if r is None:
        e = ENV.get(c.a)
        if e is None: raise Err('unknown ' + c.a)
        if len(c.b) != e.get('nl', 0): raise Err('层级个数不符：' + c.a)
        if 'ind' in e: ensure(e['ind'], c.b[1:] if 'rec' in e else c.b)      # 先核对，通过之后才记下类型
        r = e['ty'](*c.b)
        if 'rec' in e: sortof(r)                 # 递归子的类型由程序造出，也核对一遍
        _cty[c.i] = r
    return r
def cval(c):
    e = ENV[c.a]
    if e.get('val') is None: return None
    r = _cval.get(c.i)
    if r is None: r = _cval[c.i] = e['val'](*c.b)
    return r

def whcore(t):
    while True:
        if t.t != 'a': return t
        h, xs = spine(t)
        if h.t == 'l':
            k = 0
            while h.t == 'l' and k < len(xs): h = inst(h.b, xs[k]); k += 1
            t = h(*xs[k:]); continue
        if h.t == 'c' and ENV[h.a].get('rec'):
            r = ENV[h.a]['rec'](h, xs)
            if r is not None: t = r; continue
        return t
def delta(t):
    h, xs = spine(t)
    if h.t == 'c':
        v = cval(h)
        if v is not None: return v(*xs)
    return None
def whnf(t):
    if t.wh is not None: return t.wh
    r = t
    while True:
        r = whcore(r); d = delta(r)
        if d is None: break
        r = d
    t.wh = r; r.wh = r; return r
def height(t):
    h, _ = spine(t)
    if h.t == 'c' and ENV[h.a].get('val') is not None: return ENV[h.a]['h']
    return -1

def sortof(ty):
    s = whnf(infer(ty))
    if s.t != 's': raise Err('not a type: ' + show(ty))
    return s.a
def infer(t):
    if t.inf is not None: return t.inf
    if t.lb: raise Err('loose bvar')
    k = t.t
    if k == 'f': r = t.b
    elif k == 's': r = S(t.a + 1)
    elif k == 'c': r = cty(t)
    elif k == 'a':
        ft = whnf(infer(t.a))
        if ft.t != 'p': raise Err('not a function: %s : %s' % (show(t.a), show(ft)))
        at = infer(t.b)
        if not defeq(at, ft.a):
            raise Err('type mismatch\n  arg   %s\n  has   %s\n  want  %s\n  in    %s' % (show(t.b), show(at), show(ft.a), show(t.a)))
        r = inst(ft.b, t.b)
    elif k == 'l':
        sortof(t.a); x, b = opened(t); r = P(t.a, abst(infer(b), x))
    elif k == 'p':
        s1 = sortof(t.a); x, b = opened(t); s2 = sortof(b); r = S(0 if s2 == 0 else max(s1, s2))
    else: raise Err('infer')
    t.inf = r; return r

_eqT, _eqF = set(), set()
def is_prop(ty): 
    s = whnf(infer(ty)); return s.t == 's' and s.a == 0
def defeq(a, b):
    if a is b: return True
    key = (a.i, b.i) if a.i < b.i else (b.i, a.i)
    if key in _eqT: return True
    if key in _eqF: return False
    r = _defeq(a, b)
    (_eqT if r else _eqF).add(key); return r
def _args(xs, ys): return len(xs) == len(ys) and all(defeq(x, y) for x, y in zip(xs, ys))
def openfor(t, other):                           # 打开 t；若 other 里已有 t 的固定变元，改用全新的变元，避免误判相等
    x, b = opened(t)
    if other.mf >= x.a and abst(other, x) is not other:
        x = fresh(t.a); b = inst(t.b, x)
    return x, b
def _defeq(a, b):
    a = whcore(a); b = whcore(b)
    if a is b: return True
    if a.t == b.t and a.t in 'lp':
        x, ba = openfor(a, b); return defeq(a.a, b.a) and defeq(ba, inst(b.b, x))
    if a.t == 's' and b.t == 's': return a.a == b.a
    if OPT['PI'] and a.t not in 'sp' and b.t not in 'sp':
        ta = infer(a)
        if is_prop(ta) and defeq(ta, infer(b)):
            STAT['pi'] += 1; return True
    while True:
        ha, xa = spine(a); hb, xb = spine(b)
        if ha is hb and xa and _args(xa, xb): return True
        la, lb = height(a), height(b)
        if la < 0 and lb < 0: break
        if la >= lb: a = whcore(delta(a))
        if lb >= la: b = whcore(delta(b))
        if a is b: return True
        if a.t in 'lps' or b.t in 'lps':
            if a.t == b.t: return defeq(a, b)
    if a.t == 'l' and b.t != 'l':
        x, ba = openfor(a, b); return defeq(ba, A(b, x))
    if b.t == 'l' and a.t != 'l':
        x, bb = openfor(b, a); return defeq(A(a, x), bb)
    if a.t == b.t == 'a':
        ha, xa = spine(a); hb, xb = spine(b)
        return defeq(ha, hb) and _args(xa, xb) if (ha is hb) else False
    return False

def define(name, ty, val, thm=False):
    if name in ENV: raise Err('duplicate ' + name)
    if ty.lb or val.lb or ty.mf or val.mf: raise Err('not closed: ' + name)
    sortof(ty); vt = infer(val)
    if not defeq(vt, ty): raise Err('def %s\n has  %s\n want %s' % (name, show(vt), show(ty)))
    if thm and not is_prop(ty): raise Err('theorem not a Prop: ' + name)
    ENV[name] = dict(ty=lambda: ty, val=None if thm else (lambda: val), h=1 + maxh(val), thm=thm, no=number())
    return C(name)
def assume(name, ty):                            # 抽象参数（记号系统的数据与假设），单独登记
    if name in ENV: raise Err('duplicate ' + name)
    if ty.lb or ty.mf: raise Err('not closed: ' + name)
    sortof(ty); ENV[name] = dict(ty=lambda: ty, val=None, h=0, assumed=True, no=number()); return C(name)
def maxh(t, seen=None):
    seen = set() if seen is None else seen
    m = 0; st = [t]
    while st:
        u = st.pop()
        if u.i in seen: continue
        seen.add(u.i)
        if u.t == 'c': m = max(m, ENV[u.a].get('h', 0))
        elif u.t in 'alp': st += [u.a, u.b]
    return m

def show(t, d=0):
    if d > 9: return '…'
    k = t.t
    if k == 'v': return '#%d' % t.a
    if k == 'f': return '%s%d' % (t.nm or 'x', t.a)
    if k == 's': return {0: 'Prop', 1: 'Type'}.get(t.a, 'Type%d' % (t.a - 1))
    if k == 'c': return t.a
    if k == 'a':
        h, xs = spine(t); return '(' + ' '.join(show(u, d + 1) for u in [h] + xs) + ')'
    return '(%s %s, %s)' % ('fun' if k == 'l' else 'Pi', show(t.a, d + 1), show(t.b, d + 1))

def add_ind(name, nl, np, ity, ctors):
    """ity(*lv)、每个构造子类型(*lv) 都是闭项；nl 个层级，np 个参数在最前。登记后立刻核对一个实例（nl = 0 时就是它自己），
    不通过则撤销登记并抛出 Err。其余实例在第一次用到时核对。能否消去到 Prop 以外由 large 计算。"""
    names = [cn for cn, _ in ctors]; own = [name, name + '.rec'] + names; gen = (1,) * nl
    if len(set(own)) != len(own): raise Err('构造子重名：' + name)
    for x in own:
        if x in ENV: raise Err('duplicate ' + x)
    def tele(t, n=None):
        xs = []
        while (n is None or len(xs) < n):
            t = whnf(t)
            if t.t != 'p': break
            x = fresh(t.a); xs.append(x); t = inst(t.b, x)
        return xs, t
    def recarg(ty):                              # 递归参数：Pi ys, I p is
        ys, r = tele(ty); h, xs = spine(r)
        return (ys, xs) if h.t == 'c' and h.a == name else None
    def occurs(t, lv=None):                      # 给出 lv 时，只看层级与 lv 不同的出现
        if t.t == 'c': return t.a == name and (lv is None or t.b != lv)
        return t.t in 'alp' and (occurs(t.a, lv) or occurs(t.b, lv))
    def late(t, me=None):                        # t 里除名字 me 以外，有没有不比自己先登记的常量
        if t.t == 'c': return t.a != me and (t.a not in ENV or ENV[t.a]['no'] >= no)
        return t.t in 'alp' and (late(t.a, me) or late(t.b, me))
    def check(*lv):                              # 宇宙、严格正性、参数一致
        t = ity(*lv)
        if t.lb or t.mf: raise Err('not closed: ' + name)
        if late(t): raise Err('类型里提到不比自己先登记的常量：' + name)
        sortof(t); ix, s = tele(t)
        if s.t != 's': raise Err('不以 Sort 结尾：' + name)
        if not 0 <= np <= len(ix): raise Err('参数个数超出类型的自变量个数：' + name)
        for cn, ct in ctors:
            c = ct(*lv)
            if c.lb or c.mf: raise Err('not closed: ' + cn)
            if occurs(c, lv): raise Err('在自己的声明里换了层级：' + cn)
            if late(c, name): raise Err('构造子里提到不比自己先登记的常量：' + cn)
            sortof(c); ps, r = tele(c, np); xs, res = tele(r); h, ra = spine(res)
            if h.t != 'c' or h.a != name or len(ps) != np or len(ra) != len(ix) or any(u is not v for u, v in zip(ra[:np], ps)): raise Err('结果类型不对：' + cn)
            if any(occurs(u) for u in ra): raise Err('结果类型的自变量里出现自己：' + cn)
            for x in xs:
                if s.a > 0 and sortof(x.b) > s.a: raise Err('universe too small: ' + cn)
                ra2 = recarg(x.b)
                if ra2:
                    if any(u is not v for u, v in zip(ra2[1][:np], ps)): raise Err('参数在递归字段里改变：' + cn)
                    if any(occurs(y.b) for y in ra2[0]) or any(occurs(u) for u in ra2[1]): raise Err('非严格正：' + cn)
                elif occurs(x.b): raise Err('非严格正：' + cn)
    def big(lv):                                 # Prop 以外的类型都可以；Prop 里至多一个构造子，且每个字段是证明，或作为指标出现在结果类型里
        _, s = tele(ity(*lv))
        if s.a > 0: return True
        if len(ctors) != 1: return not ctors
        ps, r = tele(ctors[0][1](*lv), np); xs, res = tele(r); ra = spine(res)[1]
        return all(sortof(x.b) == 0 or any(u is x for u in ra[np:]) for x in xs)
    def large(*lv): return big(lv) and big(gen)  # 带层级参数的类型，还要在一般层级上成立
    def recty(v, *lv):
        if v != 0 and not large(*lv): raise Err('no large elimination: ' + name)
        ps, r = tele(ity(*lv), np); ix, s = tele(r)
        I = C(name, *lv)
        mot = fresh(pis(ix, P(I(*ps, *ix), S(v))), 'C'); minors = []
        for cn, ct in ctors:
            t = ct(*lv)
            for p in ps: t = inst(whnf(t).b, p)
            xs, res = tele(t); _, ra = spine(res); ihs = []
            for x in xs:
                q = recarg(x.b)
                if q: ihs.append(fresh(pis(q[0], mot(*q[1][np:], x(*q[0]))), 'ih'))
            minors.append(fresh(pis(xs + ihs, mot(*ra[np:], C(cn, *lv)(*ps, *xs))), 'm'))
        maj = fresh(I(*ps, *ix), 'major')
        return pis(ps + [mot] + minors + ix + [maj], mot(*ix, maj))
    shape = {}
    def recshape(j, lv):                         # 第 j 个构造子的哪些参数是递归的、带几个自变量；在一般的参数上判断
        if (j, lv) not in shape:
            _, r = tele(ctors[j][1](*lv), np); xs, _ = tele(r)
            shape[j, lv] = [(lambda q: None if q is None else len(q[0]))(recarg(x.b)) for x in xs]
        return shape[j, lv]
    nix = {}
    def nindices(lv):                            # 指标个数按层级分别计算
        if lv not in nix: nix[lv] = len(tele(ity(*lv))[0]) - np
        return nix[lv]
    def red(h, xs):
        lv = h.b[1:]; ni = nindices(lv); k = np + 1 + len(ctors) + ni
        if len(xs) <= k: return None
        mj = whnf(xs[k]); ch, ca = spine(mj)
        if ch.t != 'c' or ch.a not in names: return None
        j = names.index(ch.a); t = ctors[j][1](*lv)
        for p in xs[:np]: t = inst(whnf(t).b, p)
        args = ca[np:]; ihs = []; sh = recshape(j, lv)
        if len(args) != len(sh): return None
        for a, m in zip(args, sh):
            t = whnf(t)
            if m is not None:
                ys, res = tele(t.a, m); _, ra = spine(whnf(res))
                ihs.append(lams(ys, h(*xs[:np + 1 + len(ctors)], *ra[np:], a(*ys))))
            t = inst(t.b, a)
        return xs[np + 1 + j](*args, *ihs)(*xs[k + 1:])
    no = number()
    ENV[name] = dict(ty=ity, val=None, h=0, nl=nl, ind=name, chk=check, large=large, no=no)
    for cn, ct in ctors: ENV[cn] = dict(ty=ct, val=None, h=0, nl=nl, ind=name, no=no)
    ENV[name + '.rec'] = dict(ty=recty, val=None, h=0, nl=nl + 1, ind=name, rec=red, no=no)
    try: ensure(name, gen)
    except BaseException:                        # 撤销登记；之后同名声明从头核对
        for x in own: del ENV[x]
        for k in [k for k in _inst if k[0] == name]: del _inst[k]
        reset(); raise

def reset():
    """清掉类型、值与相等的缓存（归纳类型没有通过核对，或切换证明无关性开关时用）。"""
    _eqT.clear(); _eqF.clear(); _cty.clear(); _cval.clear()
    for n in _tab.values():
        if n.t != 'f': n.inf = None
        n.wh = None
