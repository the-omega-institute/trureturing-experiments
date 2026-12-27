#!/usr/bin/env python3
"""第 8 节“造出的结构”与凝聚（引理 8.8）的有限玩具。只用标准库，整数位运算。

位置是 0..N-1，前 m0 个是自然数。之后每个位置实现当前结构中字典序最小的、
还没有被实现的键 (z, t, e, params)：
  Suc(t)：描述 { b < z : ly(b) = pd(t), M_{<z} |= e[b, params] }；
  Lim(t)：描述 params[0] 在 t 处的标签。
没有这样的键时（结构对清单中的公式封闭），加一个新的层 0 原子。这一条是玩具独有的：
证明里壳 H 的最小缺口 p 必定是“第一分量 < p 的键都已实现”的阶段，有限的带类型
宇宙里几乎没有这种阶段，不加原子时每个壳都是前段，坍缩是恒等，检验没有内容。
原子只提供这种阶段；引理 8.8 的论证对它照样适用（z 处没有候选，当且仅当 pi(z) 处没有）。
然后随机取初始集合 P，按证明用到的闭包条件取壳 H，令 pi 是 H 的坍缩（按次序编号），
核对引理 8.8 的 D(z)：层号、属于、标签在 pi 之下都保持。

闭包条件（都是 F1 对具体公式的值）：
  h1 键的各分量；       h2 清单中存在公式的最小见证；
  h3 分量在 H 中的键若已被实现，实现它的位置；
  h4 分量在 H 中的键与 H 中同层位置不同时，最小的差异元素。
对照：去掉 h1、h3 或 h4，应当能找到违反 D(z) 的例子。在这个玩具里 h2 的见证总已由
其余三条得到（去掉 h2 后壳不变），所以单独去掉 h2 不会出错；h2 的作用用另一个对照看：
去掉 h4 时壳仍然合格、再去掉 h2 就不合格的例子。
玩具不涉及穷尽引理 8.7（那里用到无穷与基数的论证），也不涉及内部公式的编码。
样本数固定，输出不依赖机器快慢；正常运行约五分钟。
用法：python3 condense_toy.py          正常运行，末行应是 RESULT: as stated
      python3 condense_toy.py wrong    把缺 h1 的闭包当作完整的闭包，只取 3 份清单，
                                       末行必须是 RESULT: FAILED
"""
import random
import sys

KD = {0: 0, 1: 1, 4: 1, 2: 2, 3: 1}
PD = {1: 0, 4: 1, 3: 2}
ORDER = [0, 1, 4, 2, 3]
RANK = {c: i for i, c in enumerate(ORDER)}
TS = [1, 2, 3, 4]                                # 键中 t 按自然数大小


def bits(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m ^= b


class Toy:
    def __init__(self, m0, forms, N):
        self.m0, self.forms = m0, forms
        self.lev = [0] * m0
        self.E = [0] * m0
        self.lab = [None] * m0                   # (l, preimage)
        self.key = [None] * m0
        self.setpos = {}                         # (t, mask) -> 位置
        self.labpos = {}                         # (l, a) -> 位置
        self.levmask = {c: 0 for c in KD}
        self.levmask[0] = (1 << m0) - 1
        self.dc, self.wc = {}, {}               # 缓存：z 以下的结构造好后不再变
        self.build(N)

    # ---------- 公式：给出满足它的 x 的位掩码（量词限制在 < z） ----------
    def sat(self, name, z, par):
        lo = (1 << z) - 1
        E, lab = self.E, self.lab
        if name == 'x=a':
            return 1 << par[0]
        if name == 'x!=a':
            return lo & ~(1 << par[0])
        if name == 'x in a':
            return E[par[0]]
        if name == 'x<a':
            return (1 << par[0]) - 1
        if name == 'x=a|x=b':
            return (1 << par[0]) | (1 << par[1])
        if name == 'x in a & x notin b':
            return E[par[0]] & ~E[par[1]]
        m = 0
        if name == 'Ey x in y':
            for y in range(z):
                m |= E[y]
        elif name == 'Ey: a,x in y':
            for y in range(z):
                if E[y] >> par[0] & 1:
                    m |= E[y]
        elif name == 'Ey: y label of x':
            for y in range(z):
                if lab[y]:
                    m |= 1 << lab[y][1]
        elif name == 'Ey>x: ly y = ly a':
            last = (self.levmask[self.lev[par[0]]] & lo).bit_length() - 1
            m = (1 << last) - 1
        elif name == 'Ay<z: x in y -> a in y':
            m = lo
            for y in range(z):
                if not E[y] >> par[0] & 1:
                    m &= ~E[y]
        else:
            raise KeyError(name)
        return m

    def witness(self, name, z, x, par):
        c = (name, z, x, par)
        if c not in self.wc:
            self.wc[c] = self.witness0(name, z, x, par)
        return self.wc[c]

    def witness0(self, name, z, x, par):
        """存在公式（或其否定）在 (x, par) 处的最小见证；没有则 None。"""
        E, lab, lev = self.E, self.lab, self.lev
        for y in range(z):
            if name == 'Ey x in y' and E[y] >> x & 1:
                return y
            if name == 'Ey: a,x in y' and E[y] >> par[0] & 1 and E[y] >> x & 1:
                return y
            if name == 'Ey: y label of x' and lab[y] and lab[y][1] == x:
                return y
            if name == 'Ey>x: ly y = ly a' and y > x and lev[y] == lev[par[0]]:
                return y
            if name == 'Ay<z: x in y -> a in y' and E[y] >> x & 1 and not E[y] >> par[0] & 1:
                return y
        return None

    ARITY = {'x=a': 1, 'x!=a': 1, 'x in a': 1, 'x<a': 1, 'x=a|x=b': 2, 'x in a & x notin b': 2,
             'Ey x in y': 0, 'Ey: a,x in y': 1, 'Ey: y label of x': 0, 'Ey>x: ly y = ly a': 1,
             'Ay<z: x in y -> a in y': 1}
    EXIST = ('Ey x in y', 'Ey: a,x in y', 'Ey: y label of x', 'Ey>x: ly y = ly a',
             'Ay<z: x in y -> a in y')

    def D(self, z, t, e, par):
        c = (z, t, e, par)
        if c not in self.dc:
            self.dc[c] = self.levmask[PD[t]] & ((1 << z) - 1) & self.sat(e, z, par)
        return self.dc[c]

    def pars(self, pool, n):
        if n == 0:
            yield ()
        elif n == 1:
            for a in pool:
                yield (a,)
        else:
            for a in pool:
                for b in pool:
                    yield (a, b)

    def keys(self, z, pool):
        """第一分量是 z、参数在 pool（< z 的递增列表）中的键，按字典序。"""
        for t in TS:
            if KD[t] == 2:
                for a in pool:
                    if RANK[self.lev[a]] < RANK[t]:
                        yield (z, t, 0, (a,))
            else:
                for i, e in enumerate(self.forms):
                    for par in self.pars(pool, self.ARITY[e]):
                        yield (z, t, i, par)

    def realizer(self, k):
        z, t, i, par = k
        if KD[t] == 2:
            return self.labpos.get((t, par[0]))
        return self.setpos.get((t, self.D(z, t, self.forms[i], par)))

    def add(self, k):
        z, t, i, par = k
        p = len(self.lev)
        self.lev.append(t)
        self.key.append(k)
        self.levmask[t] |= 1 << p
        if KD[t] == 2:
            self.E.append(0)
            self.lab.append((t, par[0]))
            self.labpos[(t, par[0])] = p
        else:
            m = self.D(z, t, self.forms[i], par)
            self.E.append(m)
            self.lab.append(None)
            self.setpos[(t, m)] = p

    def build(self, N):
        z = self.m0
        self.atoms = 0
        while len(self.lev) < N:
            if z > len(self.lev):                # 封闭：加一个原子
                self.key.append((len(self.lev), None, None, ()))
                self.levmask[0] |= 1 << len(self.lev)
                self.lev.append(0)
                self.E.append(0)
                self.lab.append(None)
                self.atoms += 1
                continue
            for k in self.keys(z, range(z)):
                if self.realizer(k) is None:
                    self.add(k)
                    if len(self.lev) >= N:
                        return
            z += 1

    # ---------- 壳 ----------
    def hull(self, P, drop=()):
        H = set(range(self.m0)) | set(P)
        while True:
            new = set()
            hs = sorted(H)
            top = hs[-1]
            nn = [z for z in hs if z >= self.m0]
            if 'h1' not in drop:
                for z in nn:
                    k = self.key[z]
                    new.add(k[0])
                    new.update(k[3])
            for z in nn:
                low = [a for a in hs if a < z]
                if 'h2' not in drop:
                    for e in self.forms:
                        if e in self.EXIST:
                            for par in self.pars(low, self.ARITY[e]):
                                for x in low:
                                    y = self.witness(e, z, x, par)
                                    if y is not None:
                                        new.add(y)
                if 'h3' not in drop or 'h4' not in drop:
                    for k in self.keys(z, low):
                        y = self.realizer(k)
                        if y is not None and y < top and 'h3' not in drop:
                            new.add(y)
                        if 'h4' not in drop and KD[k[1]] == 1:
                            m = self.D(z, k[1], self.forms[k[2]], k[3])
                            for v in nn:
                                if self.lev[v] == k[1] and self.E[v] != m:
                                    diff = self.E[v] ^ m
                                    new.add((diff & -diff).bit_length() - 1)
            new.discard(None)
            if new <= H:
                return sorted(H)
            H |= new

    def check_sat(self, H):
        """(8.1)：清单中的公式在 M_{<z} 与 M_{<pi(z)} 中对 H 的元素取同样的真值。"""
        pi = {h: i for i, h in enumerate(H)}
        for z in H:
            if z < self.m0:
                continue
            low = [a for a in H if a < z]
            for e in self.forms:
                for par in self.pars(low, self.ARITY[e]):
                    m = self.sat(e, z, par)
                    w = self.sat(e, pi[z], tuple(pi[a] for a in par))
                    if any((m >> b & 1) != (w >> pi[b] & 1) for b in low):
                        return z, e, par
        return None

    def check_D(self, H):
        """返回第一个违反 D(z) 的 z；没有则 None。"""
        pi = {h: i for i, h in enumerate(H)}
        for z in H:
            w = pi[z]
            if self.lev[w] != self.lev[z]:
                return z, 'level'
            for b in H:
                if b >= z:
                    break
                if (self.E[z] >> b & 1) != (self.E[w] >> pi[b] & 1):
                    return z, 'member'
            lz, lw = self.lab[z], self.lab[w]
            if (self.key[z] is not None and self.key[z][1] is None) != \
                    (self.key[w] is not None and self.key[w][1] is None):
                return z, 'atom'
            if (lz is None) != (lw is None):
                return z, 'label'
            if lz and lz[1] in pi and (lz[0], pi[lz[1]]) != lw:
                return z, 'label'
        return None

    def low_fixed(self, H, l):
        """引理 8.9：若层 < l 的位置都在 H 中，pi 不动它们所代表的对象。"""
        low = [p for p in range(H[-1] + 1) if RANK[self.lev[p]] < RANK[l]]
        if not set(low) <= set(H):
            return None
        pi = {h: i for i, h in enumerate(H)}
        memo = {}

        def val(p):
            if p not in memo:
                if self.lev[p] == 0:             # 自然数与原子：按层 0 中的序号
                    memo[p] = (self.levmask[0] & ((1 << p) - 1)).bit_count()
                elif self.lab[p]:
                    memo[p] = ('i', self.lev[p], val(self.lab[p][1]))
                else:
                    memo[p] = ('s', self.lev[p], frozenset(val(b) for b in bits(self.E[p])))
            return memo[p]
        return all(val(pi[p]) == val(p) for p in low)


def main():
    wrong = sys.argv[1:] == ['wrong']
    if sys.argv[1:] and not wrong:
        sys.exit('usage: condense_toy.py [wrong]')
    lists = 3 if wrong else 45
    rng = random.Random(1690)
    names1 = [n for n in Toy.ARITY if Toy.ARITY[n] <= 1]
    stats, first_bad = {}, {}
    trials = nontrivial = sat_bad = used = 0
    fixed_checked = fixed_ok = 0
    drops = ((), ('h1',), ('h2',), ('h3',), ('h4',), ('h2', 'h4'))
    h2_same = h2_only = 0
    while used < lists:
        fs = rng.sample(names1, rng.randint(1, 3))
        m0 = rng.choice([1, 2])
        T = Toy(m0, fs, 90)
        n = len(T.lev)
        if T.atoms < 3:                          # 没有几处封闭阶段，壳多半平凡
            continue
        used += 1
        for _ in range(8):
            P = rng.sample(range(m0, n), rng.choice([1, 1, 2, 3]))
            full, good4 = None, None
            for d in drops:
                H = T.hull(P, ('h1',) if wrong and d == () else d)
                r = T.check_D(H)
                if d == ():
                    full = H
                elif d == ('h2',):
                    h2_same += H == full
                elif d == ('h4',):
                    good4 = r is None
                elif d == ('h2', 'h4'):
                    h2_only += good4 and r is not None
                s = stats.setdefault(d, [0, 0])
                s[0] += 1
                if d == ():
                    trials += 1
                    nontrivial += H != list(range(len(H)))
                    sat_bad += T.check_sat(H) is not None
                if r is not None:
                    s[1] += 1
                    first_bad.setdefault(d, (m0, fs, P, r))
        # 引理 8.9：P 含 max 以下全部层 < 4 的位置，再加几个高层位置
        extra = rng.sample(range(m0, n), 2)
        low = [p for p in range(max(extra)) if RANK[T.lev[p]] < RANK[4]]
        H = T.hull(low + extra)
        r = T.low_fixed(H, 4)
        if r is not None:
            fixed_checked += 1
            fixed_ok += r
    print(f'formula lists used: {used}')
    print(f'hulls computed: {trials}, of which not an initial segment: {nontrivial}')
    print(f'full closure: {stats[()][1]} violations of D(z), {sat_bad} violations of (8.1)')
    ok = nontrivial * 5 > trials and stats[()][1] == 0 and sat_bad == 0
    print(f'without h2: hull unchanged in {h2_same}/{trials} cases (redundant in this toy)')
    print(f'fine without h4 but broken without h2 and h4: {h2_only} cases')
    ok &= stats[('h2',)][1] == 0 and h2_same == trials and h2_only > 0
    for d in (('h1',), ('h3',), ('h4',)):
        print(f'control without {d[0]}: {stats[d][1]} violations in {stats[d][0]} hulls'
              + (f'; first: m0={first_bad[d][0]}, forms={first_bad[d][1]}, P={first_bad[d][2]}, '
                 f'at {first_bad[d][3]}' if d in first_bad else ''))
        ok &= stats[d][1] > 0
    print(f'Lemma 8.9 on low layers: {fixed_ok}/{fixed_checked}')
    ok &= fixed_ok == fixed_checked > 0
    print('RESULT: as stated' if ok else 'RESULT: FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
