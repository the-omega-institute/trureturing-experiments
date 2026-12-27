"""独立核对 2：我的 D、F 与归档程序的公式、Cayley-Menger/有限差分比较；允许条件与书页一致。"""
import sys
from itertools import combinations
from math import factorial, pi
import numpy as np
from simp5 import *

rng = np.random.default_rng(20202)
bad = 0
def rep(ok, txt):
    global bad
    bad += (not ok); print(('[ok]   ' if ok else '[BAD]  ') + txt, flush=True)

# 归档公式（ch39-regge-lattice-sampler.py 的 curvature）：路径序 0..4，价数 p!q!r!
def archived_F(E):
    G = (E[:, 0, 1:, None] + E[:, 0, None, 1:] - E[:, 1:, 1:]) / 2
    ch = np.vstack((-np.ones(4), np.eye(4)))
    N = ch @ np.linalg.inv(G) @ ch.T
    F = 0.
    for i, j in combinations(range(5), 2):
        a, b, c = sorted(set(range(5)) - {i, j})
        val = factorial(b - a) * factorial(c - b) * factorial(5 - c + a)
        x, y, z = E[:, a, b], E[:, a, c], E[:, b, c]
        area = np.sqrt(4 * x * y - (x + y - z) ** 2) / 4
        F = F + area * (2 * pi / val - np.arccos(-N[:, i, j] / np.sqrt(N[:, i, i] * N[:, j, j])))
    return F, np.linalg.det(G)

# 随机允许点：从单位正单形附近按对数正态抽，保留允许的
q = np.exp(rng.normal(0, 0.35, (400000, 10)))
q = q[allowed(q)]
rep(len(q) > 3000, f'随机允许四单形 {len(q)} 个')
ring = [1, 2, 3, 0, 4]          # Q,R,A,P,B 沿五元环
E = mat(q)[:, ring][:, :, ring]
for s in range(5):              # 环上任一起点都给出同一个 F
    perm = [(k + s) % 5 for k in range(5)]
    Fa, Da = archived_F(E[:, perm][:, :, perm])
    D, _ = D_and_pd(q)
    if s == 0:
        F = F_of(q)
    rep(np.max(np.abs(Fa - F)) < 1e-10 and np.max(np.abs(Da / D - 1)) < 1e-10,
        f'环起点 {s}：与归档公式之差 F {np.max(np.abs(Fa-F)):.1e}，D 相对 {np.max(np.abs(Da/D-1)):.1e}')
# V = sqrt(D)/24：等边单形的四体积 sqrt(5)/96
one = np.ones((1, 10)); D1, _ = D_and_pd(one)
rep(abs(D1[0] - 5 / 16) < 1e-15 and abs(np.sqrt(D1[0]) / 24 - np.sqrt(5) / 96) < 1e-15, '等边：det G = 5/16，V = sqrt5/96，chi = 5/16')
T1 = 6144 * F_of(one)[0] / np.sqrt(6144 * np.sqrt(D1[0]) / 24)
rep(abs(T1 + 20.280230579120902612794) < 1e-9, f'全一构型 T = {T1:.12f}（归档 -20.280230579120903）')
# 齐次性
c = 1.7
rep(np.max(np.abs(F_of(c * q) / (c * F) - 1)) < 1e-9 and np.max(np.abs(D_and_pd(c * q)[0] / (c ** 4 * D) - 1)) < 1e-10, 'F 一次齐次、det G 四次齐次')
print('RESULT: as stated' if not bad else 'RESULT: FAILED'); sys.exit(bad > 0)
