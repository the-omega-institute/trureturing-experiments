"""独立核对 11：引理 11 两式、引理 12 第 3 条与铰链面积下界，用 mpmath/numpy 数值反例搜索。
    python3 r11_lemma.py
"""
import itertools, random, sys
import mpmath as mp
import numpy as np
mp.mp.dps = 40; random.seed(20270102); bad = 0
def rep(ok, t):
    global bad; bad += (not ok); print(('[ok]   ' if ok else '[BAD]  ') + t, flush=True)
V = range(5)
def gram(q, o=0):
    idx = [v for v in V if v != o]
    return mp.matrix([[(q[o, a] + q[o, b] - (q[min(a, b), max(a, b)] if a != b else 0)) / 2 for b in idx] for a in idx]), idx
def sym(d):
    q = dict(d)
    for (a, b), v in d.items(): q[b, a] = v
    return q
def bmat(q):
    G, idx = gram(q); Gi = G ** -1; B = {}
    for i, a in enumerate(idx):
        for j, b in enumerate(idx): B[a, b] = Gi[i, j]
    for a in idx: B[0, a] = B[a, 0] = -sum(B[a, b] for b in idx)
    B[0, 0] = sum(B[a, b] for a in idx for b in idx)
    return B, mp.det(G)
def tri(q, h):
    a, b, c = h; return q[a, b] * q[a, c] - (q[a, b] + q[a, c] - q[b, c]) ** 2 / 4
def theta(B, h):
    y, z = [v for v in V if v not in h]; return mp.acos(-B[y, z] / mp.sqrt(B[y, y] * B[z, z]))
SH = {(2, 3), (0, 3), (0, 4), (1, 4), (1, 2)}      # 顶点 P,Q,R,A,B=0..4；短边 RA,PA,PB,QB,QR
def val(h): return {1: 4, 2: 6}[sum((min(a, b), max(a, b)) in SH for a, b in itertools.combinations(h, 2))]
def Freg(q):
    B, _ = bmat(q); return sum(mp.sqrt(tri(q, h)) / 2 * (2 * mp.pi / val(h) - theta(B, h)) for h in itertools.combinations(V, 3))
def rnd():
    while True:
        q = {e: mp.mpf(random.uniform(.35, 1)) for e in itertools.combinations(V, 2)}
        qq = sym(q); G, _ = gram(qq)
        try: mp.cholesky(G)
        except Exception: continue
        if 16 * mp.det(G) >= max(q.values()) ** 4: return qq
H = list(itertools.combinations(V, 3)); e1 = e2 = mp.mpf(0); worst = mp.mpf(0); nn = 0
for trial in range(8):
    q = rnd(); B, D = bmat(q); h0 = mp.mpf(10) ** -13
    for a, b in itertools.combinations(V, 2):
        def sh(x):
            p = dict(q); p[a, b] = p[b, a] = q[a, b] + x; return p
        F2 = (Freg(sh(h0)) - 2 * Freg(q) + Freg(sh(-h0))) / h0 ** 2; S = mp.mpf(0)
        for h in H:
            if a in h and b in h:
                x = [v for v in h if v not in (a, b)][0]; th = theta(B, h); t = tri(q, h)
                dth = (theta(bmat(sh(h0))[0], h) - theta(bmat(sh(-h0))[0], h)) / (2 * h0)
                S += -(2 * mp.pi / val(h) - th) * q[a, x] * q[b, x] / (8 * t ** mp.mpf('1.5')) - dth * (q[a, x] + q[b, x] - q[a, b]) / (8 * mp.sqrt(t))
                bd = mp.sin(th) / 2 * mp.sqrt((B[a, a] - q[b, x] / t) * (B[b, b] - q[a, x] / t)); worst = max(worst, abs(dth) / bd); nn += 1
        e1 = max(e1, abs(F2 - S))
rep(e1 < mp.mpf(10) ** -9, f'引理 11 第一式：80 条边上差分与公式最大差 {mp.nstr(e1,3)}')
rep(worst <= 1 + mp.mpf(10) ** -15, f'引理 11 第二式：{nn} 个（铰链,边）上 |dtheta|/上界 最大 {mp.nstr(worst,8)}')
# --- 引理 12 第 3 条：min(theta,pi/2) 沿不在 h 里的边拟凹（中点不低于两端较小者）
def gramn(q):  # q: (...,10) 我的边次序
    EI = np.array([[-1,0,1,2,3],[0,-1,4,5,6],[1,4,-1,7,8],[2,5,7,-1,9],[3,6,8,9,-1]]); G = np.empty(q.shape[:-1] + (4, 4))
    for a in range(1, 5):
        for b in range(1, 5): G[..., a-1, b-1] = q[..., EI[0][a]] if a == b else (q[..., EI[0][a]] + q[..., EI[0][b]] - q[..., EI[a][b]]) / 2
    return G
EL = list(itertools.combinations(range(5), 2)); rng = np.random.default_rng(5)
def pdq(q): return np.linalg.eigvalsh(gramn(q))[..., 0] > 1e-3
def thn(q, h):
    G = gramn(q); Gi = np.linalg.inv(G); B = np.empty(q.shape[:-1] + (5, 5)); B[..., 1:, 1:] = Gi; s = -Gi.sum(-1); B[..., 0, 1:] = s; B[..., 1:, 0] = s; B[..., 0, 0] = Gi.sum((-1, -2)); y, z = [v for v in range(5) if v not in h]
    return np.arccos(np.clip(-B[..., y, z] / np.sqrt(B[..., y, y] * B[..., z, z]), -1, 1))
mn = 1.0; cnt = 0; mnfull = 1.0
for rep_ in range(6):
    q0 = rng.uniform(.2, 1, (12000, 10)); q0 = q0[pdq(q0)]
    for k in range(10):
        q1 = q0.copy(); q1[:, k] = rng.uniform(.05, 1.6, len(q0)); ok = pdq(q1); a, b = q0[ok], q1[ok]; lam = rng.uniform(0, 1, len(a))[:, None]; m = a * lam + b * (1 - lam)
        for h in H:
            if set(EL[k]) <= set(h): continue
            ta, tb, tm = (np.minimum(thn(x, h), np.pi / 2) for x in (a, b, m)); d = tm - np.minimum(ta, tb); mn = min(mn, d.min()); cnt += len(d)
            d2 = thn(m, h) - np.minimum(thn(a, h), thn(b, h)); mnfull = min(mnfull, d2.min())
rep(mn > -1e-9, f'引理 12 第 3 条：{cnt} 条随机线段上 min(theta,pi/2) 的拟凹性，最小余量 {mn:.2e}（不截在 pi/2 时最小余量 {mnfull:.2e}）')
# --- b_ii 沿盒的最大值在角点；det^{1/4}、sqrt(t_h) 凹
c1 = c2 = c3 = 1.0
for _ in range(10):
    a = rng.uniform(.2, 1, (40000, 10)); a = a[pdq(a)]; n = len(a) // 2; a, b = a[:n], a[n:2*n]; l = rng.uniform(0, 1, n); m = a * l[:, None] + b * (1 - l[:, None])
    Ga, Gb, Gm = gramn(a), gramn(b), gramn(m); d4 = [np.linalg.det(x) ** .25 for x in (Ga, Gb, Gm)]; c1 = min(c1, (d4[2] - l * d4[0] - (1 - l) * d4[1]).min())
    for i in range(4):
        v = [np.linalg.inv(x)[:, i, i] for x in (Ga, Gb, Gm)]; c2 = min(c2, ((l * v[0] + (1 - l) * v[1] - v[2]) / v[2]).min())
    v = [np.linalg.inv(x).sum((-1, -2)) for x in (Ga, Gb, Gm)]; c2 = min(c2, ((l * v[0] + (1 - l) * v[1] - v[2]) / v[2]).min())
    t = [np.sqrt(np.linalg.det(x[:, :2, :2])) for x in (Ga, Gb, Gm)]; c3 = min(c3, (t[2] - l * t[0] - (1 - l) * t[1]).min())
rep(min(c1, c2, c3) > -1e-9, f'凹凸性：det^(1/4) 凹 {c1:.1e}，b_ii 凸 {c2:.1e}，sqrt(t_h) 凹 {c3:.1e}（最小余量）')
# --- 锥内铰链面积下界 t_h>=1/(12-4q)（Q=1，q 为该三角形最长平方边），以及盒中心三角形不退化
P = np.fromfile('extpts.f64').reshape(-1, 10); P = np.vstack([P, np.fromfile('conepts.f64').reshape(-1, 10)]); P /= P.max(1, keepdims=True); ei = {e: i for i, e in enumerate(EL)}; mt = 1e9
for h in H:
    x, y, z = (P[:, ei[e]] for e in itertools.combinations(h, 2)); t = x * y - (x + y - z) ** 2 / 4; q = np.maximum(np.maximum(x, y), z); mt = min(mt, (t * (12 - 4 * q)).min())
rep(mt >= 1 - 1e-9, f'铰链面积：{len(P)} 个锥内点上 t_h*(12-4q) 的最小值 {mt:.6f}（应不小于 1）')
# 盒对数宽 <=1/4 时，中心与盒内点的坐标比在 [(1+e^-1/4)/2,(1+e^1/4)/2]；t 对每条边是凹二次函数，最小在比值区间的角点
r = [(1 + np.exp(-.25)) / 2, (1 + np.exp(.25)) / 2]; g = np.linspace(0.02, 1, 197); X, Y = np.meshgrid(g, g, indexing='ij'); low = 1e9
for q in np.linspace(.3, 1, 141):
    a, b = X * q, Y * q; t = a * b - (a + b - q) ** 2 / 4; ok = t >= 1 / (12 - 4 * q)
    if not ok.any(): continue
    for c in itertools.product(r, repeat=3): u, v, w = a * c[0], b * c[1], q * c[2]; tt = u * v - (u + v - w) ** 2 / 4; low = min(low, tt[ok].min())
rep(low > 0, f'盒中心的三角形：锥内点的铰链按比值区间扰动后 t_h 仍不小于 {low:.4f}（>0，所以含锥内点的盒中心三角形不退化）')
print('RESULT: as stated' if not bad else 'RESULT: FAILED'); sys.exit(bad > 0)
