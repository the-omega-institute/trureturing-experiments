"""独立核对 19：Nsup 的积分窗口 [L0,L1]=[max(c-2.4 rs,0), c+2.4 rs]（c、rs 在盒中心取）。
要用的事实：盒里若有锥内点 p，则它的 l=q_{XY}（A 到 Q，或 B 到 R）落在窗口内。这里在“锥内点 x 盒中心可能的偏移”上搜最小余量。
盒的对数宽 <=1/4，所以中心各坐标与 p 的比在 [(1+e^-1/4)/2,(1+e^1/4)/2]。
    python3 r19_window.py
"""
import itertools, sys
import numpy as np
np.seterr(invalid='ignore')
rng = np.random.default_rng(20270104); r0, r1 = (1 + np.exp(-.25)) / 2, (1 + np.exp(.25)) / 2
EL = list(itertools.combinations(range(5), 2)); EI = {}; 
for i, (a, b) in enumerate(EL): EI[a, b] = EI[b, a] = i          # P,Q,R,A,B=0..4
def tri(a, b, c): return a * b - (a + b - c) ** 2 / 4
def window(dX, dY, e, uX, uY):
    """轴 e=|XY|^2（两端 X,Y）；顶点 V 到两端平方距离 dX,dY；铰链第三点 W 到两端 uX,uY。返回 l=|VW|^2 的中心 c 与 2*rho*s。"""
    u = (e + dX - dY) / 2; v = (e + uX - uY) / 2; rho2 = tri(dX, e, dY) / e; s2 = tri(uX, e, uY) / e
    return (u - v) ** 2 / e + rho2 + s2, 2 * np.sqrt(rho2 * s2), rho2
def margins(q, R):
    """q:(n,10) 锥内点；R:(n,5) 中心与点的比。which=0: 轴 PR，V=A，W=Q；which=1: 轴 PQ，V=B，W=R。"""
    out = []
    for X, Y, V, W in ((0, 2, 3, 1), (0, 1, 4, 2)):
        g = lambda i, j: q[:, EI[i, j]]
        c, w, rho2 = window(g(V, X) * R[:, 0], g(V, Y) * R[:, 1], g(X, Y) * R[:, 2], g(W, X) * R[:, 3], g(W, Y) * R[:, 4])
        l = g(V, W); Q = q.max(1); up = (c + 1.2 * w - l) / Q; dn = np.where(c - 1.2 * w > 0, (l - c + 1.2 * w) / Q, 9.); up = np.where(rho2 > 0, up, -9); out += [up, dn]
    return np.array(out)
def chi(q):
    G = np.empty((len(q), 4, 4))
    for a in range(1, 5):
        for b in range(1, 5): G[:, a-1, b-1] = q[:, EI[0, a]] if a == b else (q[:, EI[0, a]] + q[:, EI[0, b]] - q[:, EI[a, b]]) / 2
    ok = np.linalg.eigvalsh(G)[:, 0] > 0; return np.where(ok, np.linalg.det(G) / q.max(1) ** 4, -1)
P = np.vstack([np.fromfile(f).reshape(-1, 10) for f in ('extpts.f64', 'conepts.f64', 'w0pts.f64')]); best = 9.
corners = np.array(list(itertools.product((r0, r1), repeat=5))); worst = []
for c in corners:
    m = margins(P, np.broadcast_to(c, (len(P), 5))).min(0); i = np.argsort(m)[:40]; worst += [(m[j], P[j], c) for j in i]; best = min(best, m.min())
print(f'{len(P)} 个锥内点 x 32 种角点偏移：最小余量（以 Q 为单位）{best:.4f}')
X = np.array([w[1] for w in worst]); R = np.array([w[2] for w in worst]); X /= X.max(1, keepdims=True); m0 = margins(X, R)   # 32 x 40 个起点，比值各自留在角点附近
cur = m0.min(0)
for it in range(40000):                                            # 逐点随机下降：点留在锥内，比值留在区间内；步长多档
    s = .06 * 10 ** (-5 * rng.random((len(X), 1))); mask = rng.random((len(X), 10)) < .4; Y = X * np.exp(s * mask * rng.normal(size=X.shape)); flip = rng.random(R.shape) < .01
    R2 = np.clip(R + s * (rng.random(R.shape) < .3) * rng.normal(size=R.shape), r0, r1); R2 = np.where(flip, r0 + r1 - R2, R2)
    m = margins(Y, R2).min(0); ok = (m < cur); ok[ok] &= chi(Y[ok]) >= 1 / 16; X[ok], R[ok], cur[ok] = Y[ok], R2[ok], m[ok]
print(f'局部下降之后的最小余量 {cur.min():.5f}（{len(X)} 个起点；最小的十个 {np.sort(cur)[:10].round(5)}）')
i = np.argsort(cur)[:64]; X, R, cur = np.repeat(X[i], 8, 0), np.repeat(R[i], 8, 0), np.repeat(cur[i], 8)      # 第二阶段：最好的 64 个各 8 份，小步长抛光
for it in range(120000):
    s = .02 * 10 ** (-6 * rng.random((len(X), 1))); mask = rng.random((len(X), 10)) < .5; Y = X * np.exp(s * mask * rng.normal(size=X.shape)); R2 = np.clip(R + s * (rng.random(R.shape) < .3) * rng.normal(size=R.shape), r0, r1)
    m = margins(Y, R2).min(0); ok = (m < cur); ok[ok] &= chi(Y[ok]) >= 1 / 16; X[ok], R[ok], cur[ok] = Y[ok], R2[ok], m[ok]
print(f'抛光之后的最小余量 {cur.min():.5f}（最小的十个 {np.sort(cur)[:10].round(5)}）')
j = cur.argmin(); print('最坏点 q/Q =', (X[j] / X[j].max()).round(4), ' 比 =', R[j].round(3), ' 16chi =', round(16 * float(chi(X[j:j+1])[0]), 4))
good = cur.min() > 0; print('RESULT: as stated' if good else 'RESULT: FAILED'); sys.exit(not good)
