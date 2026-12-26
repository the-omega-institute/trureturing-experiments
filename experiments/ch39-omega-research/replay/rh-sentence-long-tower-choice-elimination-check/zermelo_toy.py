#!/usr/bin/env python3
"""第 4 节“逐个加进新对象”的有限玩具。只用标准库，整数与集合的精确计算。

玩具里自然数只有 m0 个，记号只有 5 个，公式只取一个小清单，所以过程在有限步后
停住。停住以后逐条核对引理 4.4 与命题 5.1 对这个清单的断言：
  V1 自然数排在最前，按通常次序；
  V2 对加标签封闭；        V3 传递，元素排在集合之前；
  V4 对去标签封闭；        V5 (G3)：加标签保持次序；
  V6 概括：清单中每个公式（量词跑遍整个 M）在每个后继层定义的集合都在 M 中；
  V7 好序：对每个 a，重新计算 gamma(R|a) = a；
  V8 (T3)：有元素的对象在后继层，它的元素都在这一层的前驱层。
对照（必须在所写的一条上失败）：
  xmax    标签取最大的 x             -> V5
  nolab   不加标签                   -> V2
  noparam 只用不带参数的公式就停     -> V6
  anylay  收集元素时不看层           -> V8，并且不会停（{a} 总是新的）
另有两个不应失败的变体：
  swap    (gamma2) 先于 (gamma1)     -> 全部成立（(G3) 不靠这个先后）
  last    (gamma2) 取最后一个候选    -> 全部成立（这里取最小只是为了使 gamma 可定义）
玩具没有也不能检查“全部好序的并仍是好序”这类无穷论证，那是引理 4.1-4.3 的证明。
用法：python3 zermelo_toy.py          正常运行，末行应是 RESULT: as stated
      python3 zermelo_toy.py wrong    主循环改用变体 xmax，末行必须是 RESULT: FAILED
"""
import random
import sys

# 记号编码故意不按次序：0 < 1 < 4 < 2 < 3
ORDER = [0, 1, 4, 2, 3]
RANK = {c: i for i, c in enumerate(ORDER)}
KD = {0: 0, 1: 1, 4: 1, 2: 2, 3: 1}
PD = {1: 0, 4: 1, 3: 2}
SUCS = sorted(c for c in KD if KD[c] == 1)      # gamma2 按自然数大小取最小的 q
LIMS = sorted(c for c in KD if KD[c] == 2)


def ly(x):
    return 0 if x[0] == 'n' else x[1]


def elems(x):
    return x[2] if x[0] == 's' else frozenset()


# ---------- 公式清单：f(x, params, O, pos) ----------
def F_eq(x, p, O, pos):
    return x == p[0]


def F_neq(x, p, O, pos):
    return x != p[0]


def F_in(x, p, O, pos):
    return x in elems(p[0])


def F_lt(x, p, O, pos):
    return pos[x] < pos[p[0]]


def F_cov(x, p, O, pos):                      # 有 y < a0 使 x 属于 y
    return any(x in elems(y) for y in O[:pos[p[0]]])


def F_first(x, p, O, pos):                    # x 是同层中最早的
    return not any(ly(y) == ly(x) for y in O[:pos[x]])


def F_labelled(x, p, O, pos):                 # x 的某个标签已经在 O 中（真值随阶段变化）
    return any(y[0] == 'i' and y[2] == x for y in O)


def F_nonempty(x, p, O, pos):                 # x 有元素
    return bool(elems(x))


def F_pair(x, p, O, pos):
    return x == p[0] or x == p[1]


POOL = [('x=a', 1, F_eq), ('x!=a', 1, F_neq), ('x in a', 1, F_in), ('x<a', 1, F_lt),
        ('Ey<a x in y', 1, F_cov), ('first in layer', 0, F_first),
        ('labelled', 0, F_labelled), ('nonempty', 0, F_nonempty), ('x=a|x=b', 2, F_pair)]


def tuples(O, n):
    if n == 0:
        yield ()
    elif n == 1:
        for a in O:
            yield (a,)
    else:
        for a in O:
            for b in O:
                yield (a, b)


def define(q, f, par, O, pos, bylayer, variant):
    pool = O if variant == 'anylay' else bylayer.get(PD[q], ())
    return ('s', q, frozenset(x for x in pool if f(x, par, O, pos)))


def gamma(O, forms, m0, variant):
    """返回下一个对象；没有则返回 None。O 是按次序排好的列表。"""
    pos = {x: i for i, x in enumerate(O)}
    bylayer = {}
    for x in O:
        bylayer.setdefault(ly(x), []).append(x)
    for n in range(m0):
        if ('n', n) not in pos:
            return ('n', n)

    def g1():
        if variant == 'nolab':
            return None
        for l in LIMS:
            cand = [x for x in O if RANK[ly(x)] < RANK[l] and ('i', l, x) not in pos]
            if cand:
                return ('i', l, cand[-1] if variant == 'xmax' else cand[0])
        return None

    def g2():
        found = None
        for q in SUCS:
            for _, n, f in forms:
                if variant == 'noparam' and n > 0:
                    continue
                for par in tuples(O, n):
                    y = define(q, f, par, O, pos, bylayer, variant)
                    if y not in pos:
                        if variant != 'last':
                            return y
                        found = y
        return found

    first, second = (g2, g1) if variant == 'swap' else (g1, g2)
    y = first()
    return y if y is not None else second()


def run(forms, m0, variant, cap):
    O = []
    while True:
        y = gamma(O, forms, m0, variant)
        if y is None:
            return O, True
        O.append(y)
        if len(O) > cap:
            return O, False


def verify(O, forms, m0, variant):
    pos = {x: i for i, x in enumerate(O)}
    bylayer = {}
    for x in O:
        bylayer.setdefault(ly(x), []).append(x)
    bad = set()
    if O[:m0] != [('n', i) for i in range(m0)]:
        bad.add('V1')
    for l in LIMS:
        low = [x for x in O if RANK[ly(x)] < RANK[l]]
        if any(('i', l, x) not in pos for x in low):
            bad.add('V2')
        lab = [pos[('i', l, x)] for x in low if ('i', l, x) in pos]
        if any(lab[i] >= lab[i + 1] for i in range(len(lab) - 1)):
            bad.add('V5')
    for x in O:
        if elems(x) and (KD[ly(x)] != 1 or any(ly(y) != PD[ly(x)] for y in elems(x))):
            bad.add('V8')
        if any(y not in pos or pos[y] >= pos[x] for y in elems(x)):
            bad.add('V3')
        if x[0] == 'i' and (x[2] not in pos or pos[x[2]] >= pos[x]):
            bad.add('V4')
    for q in SUCS:
        for _, n, f in forms:
            for par in tuples(O, n):
                if define(q, f, par, O, pos, bylayer, variant) not in pos:
                    bad.add('V6')
                    break
    for a in random.Random(1).sample(range(len(O)), min(12, len(O))):
        if gamma(O[:a], forms, m0, variant) != O[a]:
            bad.add('V7')
    return bad


def main():
    main_variant = 'xmax' if sys.argv[1:] == ['wrong'] else 'right'
    if sys.argv[1:] and main_variant == 'right':
        sys.exit('usage: zermelo_toy.py [wrong]')
    rng = random.Random(169)
    unary = [f for f in POOL if f[1] <= 1]
    configs = []
    for _ in range(14):
        k = rng.randint(2, 4)
        configs.append((rng.sample(unary, k), rng.choice([2, 3])))
    configs.append(([POOL[8], POOL[0]], 2))           # 带两个参数的公式
    ok = True
    for forms, m0 in configs:
        O, closed = run(forms, m0, main_variant, 260)
        names = ', '.join(f[0] for f in forms)
        if not closed:
            print(f'm0={m0} [{names}]: did not stop within 260 steps')
            ok = False
            continue
        bad = verify(O, forms, m0, main_variant)
        ok &= not bad
        print(f'm0={m0} [{names}]: closed at {len(O)} objects, violations: {sorted(bad) or "none"}')
    print('variants on [x=a, labelled, x<a], m0=2:')
    forms = [POOL[0], POOL[6], POOL[3]]
    expect = {'right': set(), 'swap': set(), 'last': set(), 'xmax': {'V5'}, 'nolab': {'V2'},
              'noparam': {'V6'}, 'anylay': {'V8'}}
    for v, want in expect.items():
        O, closed = run(forms, 2, v, 200)
        bad = verify(O, forms, 2, v)
        stops = v != 'anylay'
        good = closed == stops and (bad == want if not want else want <= bad)
        ok &= good
        print(f'  {v:8s} size {len(O):4d} stops={closed} violations {sorted(bad) or "none"}'
              f'  expected stops={stops} {sorted(want) or "none"}  -> {"ok" if good else "UNEXPECTED"}')
    print('RESULT: as stated' if ok else 'RESULT: FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
