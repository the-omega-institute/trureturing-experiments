"""读者自己的四单形函数（numpy 向量版），从定义出发。

顶点次序 P,Q,R,A,B = 0,1,2,3,4；边次序 EDGES。短边 QR,RA,AP,PB,BQ（五元环 Q-R-A-P-B-Q）。
铰链关联数：含一条短边 4，含两条短边 6（r1_lattice.py 已由整数计数核对）。
"""
from itertools import combinations
import numpy as np

EDGES = list(combinations(range(5), 2))       # (0,1)=PQ (0,2)=PR (0,3)=PA (0,4)=PB (1,2)=QR (1,3)=QA (1,4)=QB (2,3)=RA (2,4)=RB (3,4)=AB
IDX = {e: k for k, e in enumerate(EDGES)}
PQ, PR, PA, PB, QR, QA, QB, RA, RB, AB = range(10)
SHORT = {(1, 2), (2, 3), (0, 3), (0, 4), (1, 4)}
TRI = list(combinations(range(5), 3))
VAL = {t: (4 if sum(e in SHORT for e in combinations(t, 2)) == 1 else 6) for t in TRI}


def mat(q):
    """[...,10] -> [...,5,5] 平方距离矩阵"""
    q = np.asarray(q)
    E = np.zeros(q.shape[:-1] + (5, 5), dtype=q.dtype)
    for (i, j), k in IDX.items():
        E[..., i, j] = E[..., j, i] = q[..., k]
    return E


def gram_at(E, o, vs):
    """以顶点 o 为原点、对顶点表 vs 的 Gram 矩阵"""
    G = np.empty(E.shape[:-2] + (len(vs), len(vs)), dtype=E.dtype)
    for a, i in enumerate(vs):
        for b, j in enumerate(vs):
            G[..., a, b] = (E[..., o, i] + E[..., o, j] - E[..., i, j]) / 2
    return G


def det_pd(G):
    """逐主元消元：返回 (行列式, 是否正定)"""
    G = G.copy(); n = G.shape[-1]
    d = np.ones(G.shape[:-2], dtype=G.dtype); pd = np.ones(G.shape[:-2], dtype=bool)
    with np.errstate(all='ignore'):
        for k in range(n):
            p = G[..., k, k]
            pd &= p > 0
            d = d * p
            f = G[..., k + 1:, k] / p[..., None]
            G[..., k + 1:, k + 1:] = G[..., k + 1:, k + 1:] - f[..., :, None] * G[..., k, None, k + 1:]
    return d, pd


def D_and_pd(q):
    return det_pd(gram_at(mat(q), 0, (1, 2, 3, 4)))


def allowed(q):
    D, pd = D_and_pd(q)
    return pd & (D >= np.max(q, axis=-1) ** 4 / 16)


def F_of(q):
    """F = sum_h A_h (2 pi/n_h - theta_h)。二面角：把外侧两点投影到铰链平面的正交补（不用逆矩阵）"""
    E = mat(q)
    F = np.zeros(E.shape[:-2], dtype=E.dtype)
    for t in TRI:
        i, j, k = t
        y, z = [v for v in range(5) if v not in t]
        G = gram_at(E, i, (j, k, y, z))
        a, b, c = G[..., 0, 0], G[..., 1, 1], G[..., 0, 1]
        dd = a * b - c * c
        area = np.sqrt(dd) / 2
        # 投影后的内积：<y,z>_N = <y,z> - (y.u)^T M^{-1} (z.u)
        def inn(p, r):
            y1, y2, z1, z2 = G[..., 0, p], G[..., 1, p], G[..., 0, r], G[..., 1, r]
            return G[..., p, r] - (b * y1 * z1 - c * (y1 * z2 + y2 * z1) + a * y2 * z2) / dd
        cosv = inn(2, 3) / np.sqrt(inn(2, 2) * inn(3, 3))
        F = F + area * (2 * np.pi / VAL[t] - np.arccos(np.clip(cosv, -1, 1)))
    return F


def r2_pt(q, X):
    """(顶点 X 到平面 PQR 的高的平方, t = 4|PQR|^2)"""
    E = mat(q)
    d3, _ = det_pd(gram_at(E, 0, (1, 2, X)))
    d2, _ = det_pd(gram_at(E, 0, (1, 2)))
    return d3 / d2, d2


def lam_tilde2(q):
    ra, t = r2_pt(q, 3); rb, _ = r2_pt(q, 4)
    Q9 = np.max(np.delete(np.asarray(q), AB, axis=-1), axis=-1)
    return np.maximum(16 * ra * rb - Q9 ** 4 / t, 0)
