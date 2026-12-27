"""三处热点的层数约束：逐条写出，对一切标注穷举，找最小矛盾子集，并核对改后的写法有解。
只用标准库。规则取自 rh-sentence-lean-fragment-criterion.md 第 3.2、3.4 节；多个极限级按第 12.1 节处理。

级写成 (k, n)，表示 omega*k + n。k=0 时 n>=1。极限级是 n=0、k>=1。
层数式：('c', (k, n)) 是常数；('phi', k, 变元集) 是“低于 omega*k 的某一层，只依赖这些变元”。
两种办法互相核对：命题 7.1 的单调迭代（最高极限级 omega*KMAX），与小范围穷举（k<=2，n<=nmax）。
两者都不是对一切塔长的证明；一般的论证写在 ../rh-sentence-frozen-proof-level-survey-review.md，它只用到“l+c <= l 不可能”与
“极限级处取无界族的上确界得到极限本身”两件事，与塔长无关。
"""
from itertools import combinations

KMAX = 3
FAILS = []


def show(g):
    k, n = g
    if k == 0:
        return str(n)
    head = 'w' if k == 1 else 'w*%d' % k
    return head if n == 0 else '%s+%d' % (head, n)


def limit(a):
    return a[0] >= 1 and a[1] == 0


# ---------- 层数式的运算 ----------
def c(n):
    return ('c', (0, n))


def lev(g, *names):
    """级为 g 的类型变元（或卡住的项）的层数：(R-E) 与 (R-Ew)。"""
    return ('phi', g[0], frozenset(names)) if limit(g) else ('c', g)


def mx(*es):
    best = c(1)
    for e in es:
        best = _mx2(best, e)
    return best


def _mx2(a, b):
    if a[0] == 'c' and b[0] == 'c':
        return a if a[1] >= b[1] else b
    if a[0] == 'phi' and b[0] == 'phi':
        if a[1] == b[1]:
            return ('phi', a[1], a[2] | b[2])
        return a if a[1] > b[1] else b
    if a[0] == 'c':
        a, b = b, a
    # a 是 phi，b 是常数
    return b if b[1] >= (a[1], 0) else a


def succ(e):
    return e if e[0] == 'phi' else ('c', (e[1][0], e[1][1] + 1))


def sup(e, *names):
    if e[0] == 'phi' and e[2] & set(names):
        return ('c', (e[1], 0))
    return e


def sigma(e):
    return ('c', (e[1][0], 1)) if e[0] == 'c' and limit(e[1]) else e


def sharp(e):
    if e[0] == 'c' and e[1][0] >= 1 and e[1][1] in (0, 1):
        return ('c', (e[1][0], 2))
    return e


def pi_(a, b, *bound):
    """(R-Pi)：a 是定义域的层数，b 是余域的层数，bound 是被约束的变元名。"""
    return mx(succ(a), sharp(sup(b, *bound)))


def fin(*fields):
    """(R-I) 有限分支：字段层数已经对前面的字段取过上确界。"""
    return sigma(mx(*fields))


def tree(z, *fields):
    """(R-I) 一般分支：z 是分支类型的层数。"""
    return mx(c(2), succ(sigma(z)), sharp(mx(*fields)))


def fits(e, g):
    """T : Type<g>：(T-S) 与 (T-Sw)。"""
    return g >= (e[1], 0) if e[0] == 'phi' else e[1] <= g


def text(e):
    return show(e[1]) if e[0] == 'c' else 'phi_%s{%s}' % (show((e[1], 0)), ','.join(sorted(e[2])))


# ---------- 源码里用到的构造（Mathlib 定义凭记忆） ----------
NAT = c(1)
PROP = c(1)


def finsupp(a, m):
    """structure Finsupp：support : Finset a（表的商），toFun : a -> M，一条证明。"""
    return fin(a, pi_(a, m))


def mvpoly(s, r):
    return finsupp(finsupp(s, NAT), r)


def set_(a):
    return pi_(a, PROP)


def solution_name(b):
    """TestEnvelope.lean:35。字段 o、n、P : forall k, MvPolynomial (Fin (n k)) B；分支 k : N 与 Fin (n k)。"""
    return tree(NAT, NAT, pi_(NAT, NAT), pi_(NAT, mvpoly(NAT, b), 'k'))


def envelope(jj, ro, s):
    """TestEnvelope.lean:72：Pi x : (Sigma q : {q : Sigma o, Ideal (MvPolynomial (SolutionName (R o)) (R o)) // _},
    S -> _/q), _/x。jj 是 J 的层数，ro 是 R o 的层数（可以含变元 o），s 是 S 的层数。"""
    poly = mvpoly(solution_name(ro), ro)
    q = fin(jj, sup(set_(poly), 'o'))
    x = fin(q, sup(pi_(s, poly), 'o'))
    return pi_(x, poly, 'o')


# ---------- 求解 ----------
# 一条约束写成 (名字, 目标变元, 读到的变元, 函数)：函数给出层数式或级，要求它 <= 目标变元的级。
def floor_(e):
    """使 e <= g 的最小的级 g。"""
    return (e[1], 0) if e[0] == 'phi' else e[1]


def need(con, a):
    v = con[3](a)
    return floor_(v) if v[0] in ('c', 'phi') else v


def least(names, cons, kmax, bound=40):
    """命题 7.1 的单调迭代：从最小值起，越过有限的界就跳到下一个极限级，越过最后一个极限级的界就无解。"""
    a = {x: (0, 1) for x in names}
    while True:
        bad = next((q for q in cons if need(q, a) > a[q[1]]), None)
        if bad is None:
            return a
        v = need(bad, a)
        if v[1] > bound:
            v = (v[0] + 1, 0)
        if v[0] > kmax:
            return None
        a[bad[1]] = v


def brute(names, cons, kmax, nmax):
    """逐个变元取值，一条约束读到的变元都有值时立刻检查。返回第一组解或 None。"""
    grades = [(0, n) for n in range(1, nmax + 1)] + [(k, n) for k in range(1, kmax + 1) for n in range(0, nmax + 1)]
    ready = [[] for _ in names]
    for q in cons:
        ready[max(names.index(x) for x in set(q[2]) | {q[1]})].append(q)
    a = {}

    def go(i):
        if i == len(names):
            return dict(a)
        for g in grades:
            a[names[i]] = g
            if all(need(q, a) <= a[q[1]] for q in ready[i]):
                r = go(i + 1)
                if r:
                    return r
        a.pop(names[i], None)
        return None
    return go(0)


def minimal_conflicts(names, cons, kmax):
    out = []
    for size in range(1, len(cons) + 1):
        for sub in combinations(cons, size):
            tags = {q[0] for q in sub}
            if any(o <= tags for o in out):
                continue
            if least(names, list(sub), kmax) is None:
                out.append(tags)
    return out


def report(title, names, cons, expect, nmax=8):
    a = least(names, cons, KMAX)
    b = brute(names, cons, 2, nmax)
    ok = (a is not None) is expect and (b is not None) is expect
    FAILS.extend([] if ok else [title])
    print('%s %s：迭代%s，穷举%s' % ('ok  ' if ok else 'FAIL', title, '有解' if a else '无解', '有解' if b else '无解'))
    if a:
        print('       最小解 ' + ', '.join('%s=%s' % (k, show(v)) for k, v in a.items()))
    else:
        for m in minimal_conflicts(names, cons, KMAX):
            print('       极小矛盾子集 {' + ', '.join(sorted(m)) + '}')
    return a


def main():
    print('== 每步抬高的数值（级为有限数 g 时，结果减 g）==')
    for g in (3, 4, 5):
        G = lev((0, g))
        row = [('SolutionName(R)', solution_name(G)), ('MvPolynomial (SolutionName R) R', mvpoly(solution_name(G), G)),
               ('Ideal', set_(mvpoly(solution_name(G), G))), ('E(S), J,R,S 同级', envelope(G, G, G)),
               ('S -> S -> Prop', pi_(G, pi_(G, PROP))), ('Pi t:c, B t（c 是关系的集合）', pi_(pi_(G, pi_(G, PROP)), G)),
               ('热点 3 的胞腔 P/q', mvpoly(solution_name(G), G)),
               ('热点 3 的 ProdRing', pi_(set_(mvpoly(solution_name(G), G)), mvpoly(solution_name(G), G)))]
        print('  g=%d  ' % g + '；'.join('%s %+d' % (n, e[1][1] - g) for n, e in row))
    W = (1, 0)
    print('  g=w   E(S)，族 R o 无公共上界：%s；有公共载体 U：%s' % (
        text(envelope(lev(W, 'J'), lev(W, 'R', 'o'), lev(W, 'S'))), text(envelope(lev(W, 'J'), lev(W, 'U'), lev(W, 'S')))))
    print('  g=w   colimit B，无公共上界：%s；有公共载体 U：%s' % (
        text(fin(lev(W, 'J'), sup(lev(W, 'B', 'j'), 'j'))), text(fin(lev(W, 'J'), lev(W, 'U')))))
    print('  g=w   Pi t:c, B t，无公共上界：%s' % text(pi_(pi_(lev(W, 'a'), pi_(lev(W, 'a'), PROP)), lev(W, 'B', 't'), 't')))
    print('  g=w+2 colimit B：%s；g=w+1 时 N -> X：%s' % (
        text(fin(lev((1, 2), 'J'), sup(lev((1, 2), 'B', 'j'), 'j'))), text(pi_(NAT, lev((1, 1))))))

    # ---- 热点 1。c 站点；r 族 R 的值；s,e 是 E 的定义域与值域；j 是 J
    print('\n== 热点 1：IsCohomContinuous.of_atlas ==')
    names = ['c', 'r', 's', 'e', 'j']
    colim = lambda a: fin(lev(a['j'], 'J'), sup(lev(a['c'], 'B', 'j'), 'j'))
    h1 = [
        ('a:B_j 在 R 的值域里', 'r', 'c', lambda a: lev(a['c'], 'B', 'j')),
        ('b:colimit B 在站点里', 'c', 'cj', colim),
        ('b2:colimit B 在 R 的值域里', 'r', 'cj', colim),
        ('c:E 作用在 B_j 上', 's', 'c', lambda a: a['c']),
        ('d:theta 从恒等函子出发', 'e', 's', lambda a: a['s']),
        ('f:E(S) 的层数', 'e', 'jrs', lambda a: envelope(lev(a['j'], 'J'), lev(a['r'], 'R', 'o'), lev(a['s'], 'S'))),
        ('g:E(B_j) 表示站点上的函子', 'c', 'e', lambda a: a['e']),
    ]
    report('照原样', names, h1, False, nmax=6)
    report('只看引理 exists_functorial_test（d、f）', ['r', 's', 'e', 'j'], [h1[4], h1[5]], True)
    # 改法 A：族装在公共载体 U 里，B_j 是 U 的子集
    env_u = lambda a: envelope(lev(a['j'], 'J'), lev(a['c'], 'U'), lev(a['c'], 'U'))
    placeprod = ('w:赋值环的乘积在站点里（ValuativeDensity:80）', 'c', 'c', lambda a: pi_(set_(lev(a['c'], 'T')), lev(a['c'], 'T')))
    h1a = [
        ('b:colimit B 在站点里', 'c', 'cj', lambda a: fin(lev(a['j'], 'J'), lev(a['c'], 'U'))),
        ('f:E(B_j) 在站点里', 'c', 'cj', env_u),
        ('u:新载体 Sigma j, E(B_j)', 'c', 'cj', lambda a: fin(lev(a['j'], 'J'), env_u(a))),
        placeprod,
    ]
    a = report('改法 A（公共载体）', ['c', 'j'], h1a, True)
    if a and a['c'] != (1, 0):
        FAILS.append('改法 A 的站点级不是 w')
    # 改法 B：E 换成代价为零的项类型的商，族仍然任意
    e0 = lambda a: fin(NAT, lev(a['c'], 'B', 'j'))
    h1b = [
        ('b:colimit B 在站点里', 'c', 'cj', colim),
        ('f:E(B_j) 在站点里', 'c', 'c', e0),
        ('v:colimit (E B) 在站点里', 'c', 'cj', lambda a: fin(lev(a['j'], 'J'), sup(e0(a), 'j'))),
    ]
    report('改法 B（E 的代价为零，族任意）', ['c', 'j'], h1b, True)
    report('改法 B 加上赋值环的乘积', ['c', 'j'], h1b + [placeprod], False)
    # 只有一个环的用法（LerayHirschBasis:93-97）：站点取 w，族是 ![B]
    one = lambda bounded: [
        ('f:E(B) 在站点里', 'g', 'g', lambda a: envelope(NAT, lev(a['g'], 'B') if bounded else lev(a['g'], 'R', 'o'), lev(a['g'], 'B')))]
    report('单个环的用法 ![B]，引理按一般的族标注', ['g'], one(False), False)
    report('单个环的用法 ![B]，引理按单个环特化', ['g'], one(True), True)

    # ---- 热点 2。e 是动机里 E 的级；f 是“存在 B”里 B 的级
    print('\n== 热点 2：exists_maximal_tensorPush_ne_zero 与 isCover_of_points ==')
    names = ['e', 'f']
    chain = lambda a: pi_(pi_(lev(a['e'], 'a'), pi_(lev(a['e'], 'a'), PROP)), lev(a['f'], 'B', 't'), 't')
    ih = ('d:归纳假设用在 B0 上', 'e', 'f', lambda a: lev(a['f'], 'B0'))
    h2 = [
        ('a:取 B := a', 'f', 'e', lambda a: lev(a['e'], 'a')),
        ('c:链的上界 Localization of Pi', 'f', 'ef', chain),
        ih,
    ]
    report('照原样', names, h2, False)
    report('只看引理（a、c）', names, h2[:2], True)
    h2fix = [h2[0], ('c:由 a 的像与整除见证生成的子代数', 'f', 'e', lambda a: fin(NAT, lev(a['e'], 'a'))), ih]
    report('改后（上界取生成的子代数）', names, h2fix, True)
    report('改后，另要求 e 至少是 w', names, h2fix + [('w', 'e', '', lambda a: (1, 0))], True)

    # ---- 热点 3。i,w：Index 与 Cell；g：algFunctor 的值域；b：覆盖命题里 B 的级（用 (X2) 时可以低于 g）
    print('\n== 热点 3：PadicTest 的胞腔族 ==')
    names = ['i', 'w', 'g', 'b']
    poly = lambda a: mvpoly(solution_name(lev(a['b'], 'B')), lev(a['b'], 'B'))
    h3 = [
        ('a:B 在值域范畴里', 'g', 'b', lambda a: a['b']),
        ('b:指标 {q : Ideal _}', 'i', 'b', lambda a: set_(poly(a))),
        ('c:胞腔 _/q', 'w', 'b', poly),
        ('d:ProdRing 在值域里', 'g', 'iw', lambda a: pi_(lev(a['i'], 'c'), lev(a['w'], 'c', 'i'), 'i')),
        ('e:devissage 把 iota c 的余积送回 B', 'b', 'g', lambda a: fin(NAT, lev(a['g'], 'c'))),
    ]
    same = ('同级', 'b', 'g', lambda a: a['g'])
    report('照原样', names, h3, False)
    report('只看实例 exists_padicTest_cover，B 与值域同级', names, h3[:4] + [same], False)
    report('只看实例 exists_padicTest_cover，用 (X2) 让 B 低于值域', names, h3[:4], True)
    h3fix = [h3[0], h3[1],
             ('c:公共载体（各 _/q 的不交并）', 'w', 'b', lambda a: fin(set_(poly(a)), poly(a))),
             ('d:Pi i, 载体的子集', 'g', 'iw', lambda a: pi_(lev(a['i'], 'c'), lev(a['w'], 'c'))), h3[4]]
    report('改后（公共载体）', names, h3fix, True)

    print('\n== 塔更长时照原样的三处（迭代；最高极限级 w*k）==')
    for k in (0, 1, 2, 5, 20):
        res = [least(['c', 'r', 's', 'e', 'j'], h1, k) is None, least(['e', 'f'], h2, k) is None,
               least(['i', 'w', 'g', 'b'], h3, k) is None]
        print('  k=%d：三处无解 %s' % (k, res))
        if not all(res):
            FAILS.append('塔长 %d' % k)

    print('\nRESULT: ' + ('FAILED ' + '；'.join(FAILS) if FAILS else 'as stated'))
    return 1 if FAILS else 0


if __name__ == '__main__':
    raise SystemExit(main())
