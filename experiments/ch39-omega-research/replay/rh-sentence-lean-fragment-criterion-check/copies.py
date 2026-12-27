"""反例二：定值句要逐个副本证。

同一条声明可以有几个标注不同的副本，而副本的值可以不同。取闭命题
    Cov⟨g,h⟩ := ∀ X : Type⟨g⟩, ∃ Y : Type⟨h⟩, ∃ f : Y → X, f 是满射。
擦去标注以后只有一条 Cov（Lean 里取 Y := X 就证明了）。带级以后 Cov⟨1,1⟩ 可证，Cov⟨2,1⟩ 可驳（康托尔）。再令
    Nat.pow⟨g,h⟩ m n := if Cov⟨g,h⟩ then m ^ n else 0。
副本 ⟨1,1⟩ 有定值句的闭证明；副本 ⟨2,1⟩ 恒为 0。
若第 3 条读成“某个副本证过定值句就行”，⟨2,1⟩ 也可以直接求值，得到 Nat.pow⟨2,1⟩ 2 1 ≡ 2，于是
  (甲) 得到 Cov⟨2,1⟩ 的闭证明，这时每条声明都是原环境某条声明的带级实例，判据第 1 条也满足；
  (乙) 再加上 ¬ Cov⟨2,1⟩ 的证明，得到 False 的闭项。
读成“这个副本自己证过才行”，两项都被拒绝。

玩具检查器没有直接求值，这里在副本上加一条：被加速的常量作用在两个数字上时，按 policy 决定能不能换成算出的数字。
用法：python3 copies.py        （用到同目录的 prooflib.py、standard_list.py 与 lib.py）
"""
import sys

from prooflib import *

sys.setrecursionlimit(20000)
POW = {(1, 1): 'Nat.pow⟨1,1⟩', (2, 1): 'Nat.pow⟨2,1⟩'}
COV = {(1, 1): 'Cov⟨1,1⟩', (2, 1): 'Cov⟨2,1⟩'}


def pinned(c):
    """Nat.pow 的定值句：∀ m n, c m 0 = 1 ∧ c m (succ n) = c m n * m"""
    return pi('m', N, lambda m: pi('n', N, lambda n: conj(
        eq(N, app(c, m, zero), num(1)), eq(N, app(c, m, app(succ, n)), MUL(app(c, m, n), m)))))


class LitChecker(Checker):
    """policy：None 不许直接求值；'any' 某个副本证过定值句就行；'same' 要这个副本自己证过。"""

    def __init__(self, env, policy):
        Checker.__init__(self, env, {})
        self.policy, self.visible = policy, set()

    def licensed(self, name):
        copies = [x for x in self.visible if x.startswith('Nat.pow⟨')] if self.policy == 'any' else [name]
        return any(self.env.types[t] == pinned(C(c)) for t in self.visible for c in copies)

    def numeral(self, t):
        n = 0
        while True:
            h, args = spine(self.whnf(t))
            if h == zero and not args:
                return n
            if h != succ or len(args) != 1:
                return None
            n, t = n + 1, args[0]

    def whnf(self, t):
        while True:
            h, args = spine(t)
            if self.policy and h[0] == 'c' and h[1].startswith('Nat.pow⟨') and len(args) == 2 and self.licensed(h[1]):
                a, b = self.numeral(args[0]), self.numeral(args[1])
                if a is not None and b is not None:
                    return num(a ** b)
            if h[0] == 'Lam' and args:
                t = app(instantiate(h[3], args[0]), *args[1:])
            elif h[0] == 'c' and h[1] in self.env.defs:
                t = app(self.env.defs[h[1]], *args)
            else:
                t2 = Checker.whnf(self, t)
                if t2 == t:
                    return t
                t = t2


def run(e, policy):
    ck = LitChecker(e, policy)
    try:
        for d in e.order:
            ck.check_decl(d)
    except Reject as r:
        return False, str(r).split('\n')[0][:110]
    return True, ''


def onto(Y, X):
    F = arrow(Y, X)
    return ex(F, lam('f', F, lambda f: pi('x', X, lambda x: ex(Y, lam('y', Y, lambda y: eq(X, app(f, y), x))))))


def build(upto):
    e = std_env()
    add_axioms(e)
    add_em(e)
    add_ite(e)
    cantor_type = add_cantor(e)
    for g, h in COV:
        e.define(COV[g, h], PROP, pi('X', Ty((0, g)), lambda X: ex(Ty((0, h)), lam('Y', Ty((0, h)), lambda Y: onto(Y, X)))))
        e.define(POW[g, h], arrow(N, N, N), lams(('m', N), ('n', N), lambda m, n: app(C('ite'), C(COV[g, h]), PW(m, n), zero)))

    # Cov⟨1,1⟩：取 Y := X，f := id
    def identity(X):
        F = arrow(X, X)
        body = lam('f', F, lambda f: pi('x', X, lambda x: ex(X, lam('y', X, lambda y: eq(X, app(f, y), x)))))
        surj = lam('x', X, lambda x: ex_intro(X, lam('y', X, lambda y: eq(X, y, x)), x, refl(X, x)))
        return ex_intro(TYPE1, lam('Y', TYPE1, lambda Y: onto(Y, X)), X, ex_intro(F, body, lam('x', X, lambda x: x), surj))

    e.define('cov11', C(COV[1, 1]), lam('X', TYPE1, identity))
    # 副本 ⟨1,1⟩ 的定值句
    c = C(POW[1, 1])
    e.define('pow11_eq', pi('m', N, lambda m: pi('n', N, lambda n: eq(N, app(c, m, n), PW(m, n)))),
             lams(('m', N), ('n', N), lambda m, n: app(C('ite_pos'), C(COV[1, 1]), PW(m, n), zero, C('cov11'))))
    same = lambda m, n: app(C('pow11_eq'), m, n)
    e.define('pow11_pinned', pinned(c), lams(('m', N), ('n', N), lambda m, n: pair(
        eq(N, app(c, m, zero), num(1)), eq(N, app(c, m, app(succ, n)), MUL(app(c, m, n), m)),
        same(m, zero),
        rewrite(PROP, N, PW(m, n), lambda z: eq(N, app(c, m, app(succ, n)), MUL(z, m)), same(m, app(succ, n)),
                app(c, m, n), symm(N, app(c, m, n), PW(m, n), same(m, n))))))
    if upto == 'pinned':
        return e

    # (甲) Cov⟨2,1⟩：若不成立，则 Nat.pow⟨2,1⟩ 2 1 = 0；直接求值说它是 2
    c, cov = C(POW[2, 1]), C(COV[2, 1])
    zeros = pi('m', N, lambda m: pi('n', N, lambda n: eq(N, app(c, m, n), zero)))
    e.define('pow21_else', arrow(neg(cov), zeros), lam('h', neg(cov), lambda h: lams(
        ('m', N), ('n', N), lambda m, n: app(C('ite_neg'), cov, PW(m, n), zero, h))))
    e.define('cov21', cov, cases(cov, neg(cov), cov, app(C('em'), cov), lambda h: h, lambda hn: absurd(cov, rewrite(
        PROP, N, num(2), positive, C('True.intro'), zero, app(C('pow21_else'), hn, num(2), num(1))))))
    if upto == 'cov21':
        return e

    # ¬ Cov⟨2,1⟩：先用在 X := Type⟨1⟩ 上得到 U、el，再用在 X := (Σ u, el u) → Prop 上得到 Y、g；Y = el u
    def refute(h):
        surj = lambda Y, X: lam('f', arrow(Y, X), lambda f: pi('x', X, lambda x: ex(Y, lam('y', Y, lambda y: eq(X, app(f, y), x)))))

        def with_u(U, el, hel):
            P = arrow(app(C('Sigma'), U, el), PROP)

            def with_y(Y, g, hg):
                goal_at = lambda Z: pi('g', arrow(Z, P), lambda g: arrow(
                    pi('S', P, lambda S: ex(Z, lam('y', Z, lambda y: eq(P, app(g, y), S)))), FALSE))
                return ex_elim(U, lam('u', U, lambda u: eq(TYPE1, app(el, u), Y)), FALSE, app(hel, Y), lambda u, hu: app(
                    rewrite(PROP, TYPE1, app(el, u), goal_at, app(C('cantor'), U, el, u), Y, hu), g, hg))
            return ex_elim(TYPE1, lam('Y', TYPE1, lambda Y: onto(Y, P)), FALSE, app(h, P), lambda Y, hY: ex_elim(
                arrow(Y, P), surj(Y, P), FALSE, hY, lambda g, hg: with_y(Y, g, hg)))
        return ex_elim(TYPE1, lam('Y', TYPE1, lambda Y: onto(Y, TYPE1)), FALSE, app(h, TYPE1), lambda U, hU: ex_elim(
            arrow(U, TYPE1), surj(U, TYPE1), FALSE, hU, lambda el, hel: with_u(U, el, hel)))

    not_cov = lam('h', cov, refute)
    if upto == 'refuted':                            # 不经过 (甲)，只看 ¬ Cov⟨2,1⟩ 自己
        e = build('pinned')
        e.define('not_cov21', neg(cov), not_cov)
        e.define('pow21_zero', pi('m', N, lambda m: pi('n', N, lambda n: eq(N, app(c, m, n), zero))),
                 lams(('m', N), ('n', N), lambda m, n: app(C('ite_neg'), cov, PW(m, n), zero, C('not_cov21'))))
        return e
    e.define('bad', FALSE, app(not_cov, C('cov21')))
    return e


def erase(t):
    """擦去级的标注，合并副本。"""
    k = t[0]
    if k == 'Type':
        return ('Type',)
    if k == 'c':
        return ('c', t[1].split('⟨')[0])
    if k in ('Pi', 'Lam'):
        return (k, erase(t[2]), erase(t[3]))
    if k == 'App':
        return ('App', erase(t[1]), erase(t[2]))
    if k == 'rec':
        return ('rec', t[1], erase(t[2]))
    return t


bad = 0


def report(what, got, want, why=''):
    global bad
    bad += got != want
    print('%s %s：%s%s' % ('ok  ' if got == want else 'BAD ', what, '通过' if got else '拒绝', '，' + why if why else ''))


e = build('refuted')
report('不用直接求值：副本 ⟨1,1⟩ 的定值句，¬ Cov⟨2,1⟩，∀ m n, Nat.pow⟨2,1⟩ m n = 0', *[run(e, None)[0], True])
for a, b in ((COV[1, 1], COV[2, 1]), (POW[1, 1], POW[2, 1])):
    eqv = erase(e.defs[a]) == erase(e.defs[b]) and erase(e.types[a]) == erase(e.types[b]) and e.defs[a] != e.defs[b]
    bad += not eqv
    print('%s %s 与 %s 擦去标注以后逐字相同，标注不同：%s' % ('ok  ' if eqv else 'BAD ', a, b, eqv))
for upto, what in (('cov21', '(甲) Cov⟨2,1⟩ 的闭证明'), ('bad', '(乙) False 的闭项')):
    e = build(upto)
    for policy, words, want in ((None, '不许直接求值', False), ('any', '某个副本证过定值句就行', True),
                                ('same', '要这个副本自己证过', False)):
        got, why = run(e, policy)
        report('%s，%s' % (what, words), got, want, why)
# 对照：副本自己证过时，直接求值照常可用
e = build('pinned')
e.define('ok', eq(N, app(C(POW[1, 1]), num(3), num(4)), num(81)), refl(N, num(81)))
report('对照：Nat.pow⟨1,1⟩ 3 4 = 81 由 rfl，要这个副本自己证过', run(e, 'same')[0], True)
print('RESULT: as stated' if not bad else 'RESULT: FAILED')
sys.exit(1 if bad else 0)
