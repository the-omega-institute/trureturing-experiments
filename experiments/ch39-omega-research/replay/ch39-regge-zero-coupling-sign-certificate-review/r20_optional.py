"""独立核对 20：book_wording 第三部分的可选段（单边条件律的支集与总变差），有理数核对加数值积分。
    python3 r20_optional.py
"""
import itertools, sys
from fractions import Fraction as Fr
import numpy as np
bad = 0
def rep(ok, t):
    global bad; bad += (not ok); print(('[ok]   ' if ok else '[BAD]  ') + t, flush=True)
def add(v, m): return tuple((v[k] + (m >> k & 1)) % 4 for k in range(4))
simp = []
for v in itertools.product(range(4), repeat=4):
    for p in itertools.permutations(range(4)):
        vs, cs = [v], [0]
        for a in p: vs.append(add(vs[-1], 1 << a)); cs.append(cs[-1] | 1 << a)
        simp.append([(vs[i], cs[j] ^ cs[i]) for i in range(5) for j in range(i + 1, 5)])          # 次序 01 02 03 04 12 13 14 23 24 34
IX = {p: k for k, p in enumerate(itertools.combinations(range(5), 2))}
def det_ok(q):
    """返回 (行列式, 是否允许)，全程有理数。"""
    g = lambda i, j: q[IX[min(i, j), max(i, j)]] if i != j else Fr(0)
    G = [[(g(0, a) + g(0, b) - g(a, b)) / 2 for b in range(1, 5)] for a in range(1, 5)]; d = Fr(1)
    for k in range(4):
        if G[k][k] <= 0: return d, False
        d *= G[k][k]
        for i in range(k + 1, 4):
            f = G[i][k] / G[k][k]
            for j in range(k, 4): G[i][j] -= f * G[k][j]
    return d, 16 * d >= max(q) ** 4
allres = []
for e0 in (((0, 0, 0, 0), 1), ((0, 0, 0, 0), 15), ((1, 2, 0, 3), 4)):                                # 三条短边：跨第一轴、跨四轴、跨第三轴
    star = [s for s in simp if e0 in s]; nb = sorted({e for s in star for e in s if e != e0})
    adm = lambda t, j=None: all(det_ok([t if e == e0 else (Fr(1, 6) if e == j else Fr(1)) for e in s])[1] for s in star)
    A = [adm(Fr(27, 200)), adm(Fr(1)), adm(Fr(3, 2))]; B = [(adm(Fr(1), j), adm(Fr(69, 100), j), adm(Fr(107, 100), j)) for j in nb]
    rep(len(star) == 24 and len(nb) == 64 and all(A) and all(b == (True, False, False) for b in B),
        f'短边 {e0}：在 {len(star)} 个单形里，邻边 {len(nb)} 条；等边背景下 t=27/200, 1, 3/2 都允许；任一邻边改成 1/6 后 t=1 仍允许、t=69/100 与 107/100 都不允许：{sum(b==(True,False,False) for b in B)}/64')
# 允许集是区间（凸锥的截线），所以改动后的支集在 (0.69,1.07) 内；零耦合条件密度 ~ e^{-V(t)}，V(t)=sum_24 sqrt(det)/24
star = [s for s in simp if ((0, 0, 0, 0), 1) in s]
def V(t): return sum(float(det_ok([Fr(t).limit_denominator(10**6) if e == ((0, 0, 0, 0), 1) else Fr(1) for e in s])[0]) ** .5 / 24 for s in star)
ts = np.linspace(.135, 1.5, 274); d = np.exp(-np.array([V(float(t)) for t in ts])); tz = getattr(np, 'trapezoid', None) or np.trapz
tot = tz(d, ts); tt = np.linspace(.69, 1.07, 77); mid = tz(np.exp(-np.array([V(float(t)) for t in tt])), tt)
rep(1 - mid / tot >= .70 and 64 * (1 - mid / tot) > 44, f'总变差 >= 1 - {mid:.5f}/{tot:.5f} = {1-mid/tot:.4f}（分母只取 [0.135,1.5]，是下界），行和 >= {64*(1-mid/tot):.2f}')
print('RESULT: as stated' if not bad else 'RESULT: FAILED'); sys.exit(bad > 0)
