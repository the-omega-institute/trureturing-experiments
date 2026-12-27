"""提醒：Quot 的陈述里同一个 S 出现两次，两处必须是同一个级；擦去标注以后再比较，看不出这一点。

第 3.4 节的陈述是 Quot : ∀ {α : S}, (α → α → Prop) → S，S 是同一个级，所以下面的环境不是 L♯ 的环境，说明没有错。
但第 2.4 节第 2 条说的是“擦去级的标注以后逐字相同”。只照这一句比对的检查器会收下
    Quot : ∀ {α : Type⟨2⟩}, (α → α → Prop) → Type⟨1⟩ ，
它擦去标注以后与标准的陈述一字不差，却把 Type⟨2⟩ 里的类型原样放进 Type⟨1⟩，由康托尔引理得到 False。

玩具检查器对 Quot 一律用 (R-Q)，不看声明的类型。这里另算一次：层数照声明的类型读，即 (Const)(App)(R-E)。
用法：python3 quot_two_grades.py        （用到同目录的 prooflib.py、standard_list.py 与 lib.py）
"""
import sys

from prooflib import *

sys.setrecursionlimit(20000)


class ByType(Checker):
    def rank(self, ctx, T_):
        self.typed(ctx, T_)
        t = self.whnf(T_)
        if spine(t)[0] == C('Quot'):
            return r_of_grade(self.g(self.whnf(self.infer(ctx, t))[1]))
        return Checker.rank(self, ctx, T_)


def quot_constants(src, out):
    """Quot : ∀ {α : src}, (α → α → Prop) → out，其余三个照第 3.4 节。"""
    r_of = lambda A: arrow(A, A, PROP)
    return [
        ('Quot', pi('A', src, lambda A: arrow(r_of(A), out))),
        ('Quot.mk', pi('A', src, lambda A: pi('r', r_of(A), lambda r: arrow(A, quot(A, r))))),
        ('Quot.lift', pi('A', src, lambda A: pi('r', r_of(A), lambda r: pi('B', TYPE2, lambda B_: pi(
            'f', arrow(A, B_), lambda f: arrow(pi('a', A, lambda a: pi('b', A, lambda b: arrow(
                app(r, a, b), eq(B_, app(f, a), app(f, b))))), quot(A, r), B_))))))]


def build(src, out):
    e = std_env()
    e.inductive(LIB.inds['Sigma'])
    for n, t in quot_constants(src, out):
        e.axiom(n, t)
    add_cantor(e)
    r_eq = lambda A: lams(('a', A), ('b', A), lambda a, b: eq(A, a, b))
    same = lambda A: quot(A, r_eq(A))
    back = lambda A, q: app(C('Quot.lift'), A, r_eq(A), A, lam('a', A, lambda a: a), lams(
        ('a', A), ('b', A), lambda a, b: lam('h', eq(A, a, b), lambda h: h)), q)
    e.define('U', TYPE1, same(TYPE1))
    U = C('U')
    e.define('el', arrow(U, TYPE1), lam('q', U, lambda q: back(TYPE1, q)))
    el = C('el')
    P = arrow(app(C('Sigma'), U, el), PROP)
    e.define('V', TYPE1, same(P))
    u = mk(TYPE1, r_eq(TYPE1), C('V'))
    fibre = app(el, u)
    g = lam('y', fibre, lambda y: back(P, y))
    onto = lam('S', P, lambda S: ex_intro(fibre, lam('y', fibre, lambda y: eq(P, app(g, y), S)), mk(P, r_eq(P), S), refl(P, S)))
    e.define('bad', FALSE, app(C('cantor'), U, el, u, g, onto))
    return e


def run(cls, e):
    ck = cls(e, {})
    ck.visible = set()
    try:
        for d in e.order:
            ck.check_decl(d)
    except Reject as r:
        return False, str(r).split('\n')[0][:110]
    return True, ''


def erase(t):
    k = t[0]
    if k == 'Type':
        return ('Type',)
    if k in ('Pi', 'Lam'):
        return (k, erase(t[2]), erase(t[3]))
    if k == 'App':
        return ('App', erase(t[1]), erase(t[2]))
    return t


bad = 0
for src, out, cls, words, want in (
        (TYPE2, TYPE1, ByType, 'Type⟨2⟩ → Type⟨1⟩，层数照声明的类型读', True),
        (TYPE2, TYPE1, Checker, 'Type⟨2⟩ → Type⟨1⟩，层数用 (R-Q)', False),
        (TYPE2, TYPE2, ByType, 'Type⟨2⟩ → Type⟨2⟩，层数照声明的类型读', False),
        (TYPE1, TYPE1, ByType, 'Type⟨1⟩ → Type⟨1⟩，层数照声明的类型读', False)):
    got, why = run(cls, build(src, out))
    bad += got != want
    print('%s Quot : %s：False 的闭项%s%s' % ('ok  ' if got == want else 'BAD ', words, '通过' if got else '被拒绝', '，' + why if why else ''))
a = [erase(t) for _, t in quot_constants(TYPE2, TYPE1)]
b = [erase(t) for _, t in quot_constants(TYPE2, TYPE2)]
bad += a != b
print('%s 两种陈述擦去标注以后逐字相同：%s' % ('ok  ' if a == b else 'BAD ', a == b))
print('RESULT: as stated' if not bad else 'RESULT: FAILED')
sys.exit(1 if bad else 0)
