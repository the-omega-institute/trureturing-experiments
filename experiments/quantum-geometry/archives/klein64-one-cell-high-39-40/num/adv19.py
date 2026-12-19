#!/usr/bin/env python3
"""r19 的对抗数值检验（NUM）：自己写的 5x5 约化模型，不用 s15/s17/r18 的程序。

模型（只依据 J.5.25 第 1-4 节的定义）：
  第一份 = 坐标 0..3，第二份的一格 f5 = 坐标 4。
  diag_F(M)：第一份的块在基 F（4x4 正交）里取对角，f5 的对角元保留，跨叶块置零。
  (P*) 态：S = (c M + eps diag_F0(M)) / M_55，M = G G^T 半正定。
  坐标：A = S[:4,:4]，beta = S[:4,4]，w = tr A/4，X = A - w I，x = |beta|/2，e = beta/|beta|，
        m = e^T X e / 3，Q = ||X||^2 - 12 x^2，yt^2 = ||X||^2 - 12 m^2，L = 4(w-1)，nu = 1 + 4x^2。
  区域 O：L >= 0，x >= xlo，m >= x，Q >= kappa yt^2；势 Psi = L + Theta Q。
  窗口：(W1) lam_max(S) <= LW，(W2) lam_max(S)^2 <= nu LW；间隙：c^2 w - x^2 >= Gamma(c)。
  一拍：T = S^2，S' = (c T + eps diag_F'(T)) / T_55，F' 由对手选。
目标（取最小）：psi = Psi'/Psi - g；xb = x' - xlo；mx = m' - x'；q = Q' - kappa yt'^2；L = L'。
搜索：在 (G, F0, F') 上做保持可行的随机爬山（步长自适应），起点是纯初态的轨道态，
      以及先把轨道态推向约束集的各个角（l=0、Delta_m=0、间隙边界、W2 边界、W1 边界、x=xlo）再爬山。
用法：python3 -I adv19.py CASE TIME_PER_RUN [gap|nogap] [objectives]
"""
import sys, json, time, os
import numpy as np
from fractions import Fraction as Fr

NOW2 = os.environ.get('NOW2') == '1'

CASES = {   # c 与所在矩形的常数（params17.txt）
    'c080': dict(c=0.80, rect='Q004', k=8, TH=17/32, g=1025/1024, xlo=195/256, LW=11269/2048),
    'c090': dict(c=0.90, rect='Q015', k=17, TH=17/32, g=1025/1024, xlo=7/8, LW=669/128),
    'c095a': dict(c=0.95, rect='Q032', k=37, TH=33/64, g=1025/1024, xlo=119/128, LW=10459/2048),
    'c095': dict(c=0.95, rect='Q033', k=37, TH=33/64, g=1025/1024, xlo=239/256, LW=20907/4096),
    'c097': dict(c=0.97, rect='Q054', k=60, TH=1043/2048, g=65537/65536, xlo=245/256, LW=20741/4096),
    'c0945': dict(c=0.945, rect='Q030', k=33, TH=33/64, g=1025/1024, xlo=237/256, LW=20963/4096),
    # 校准用的变异常数（不是 s17 的常数）：kappa 取上界的一半；g 取 1+2^-10
    'c080k4': dict(c=0.80, rect='Q004 kappa=4', k=4, TH=17/32, g=1025/1024, xlo=195/256, LW=11269/2048),
    'c097k31': dict(c=0.97, rect='Q054 kappa=31', k=31, TH=1043/2048, g=65537/65536, xlo=245/256, LW=20741/4096),
    'c0964g10': dict(c=0.964, rect='Q050 g=1025/1024', k=49, TH=1045/2048, g=1025/1024, xlo=61/64, LW=5199/1024),
}

def skew(k):
    K = np.zeros((4, 4))
    iu = np.triu_indices(4, 1)
    K[iu] = k
    return K - K.T

def cayley(k):
    K = skew(k)
    I = np.eye(4)
    return np.linalg.solve(I - K, I + K)

def Dg(T, F):
    B = T[:4, :4]
    d = np.einsum('ij,ik,kj->j', F, B, F)
    R = np.zeros((5, 5))
    R[:4, :4] = (F * d) @ F.T
    R[4, 4] = T[4, 4]
    return R

class Model:
    def __init__(self, P, use_gap=True):
        self.__dict__.update(P)
        self.eps = 1 - self.c
        c = self.c
        self.Gam = c * c * (1 - c * c) ** 2 / ((1 + c * c) * (1 + 4 * c * c))
        self.use_gap = use_gap

    def S_of(self, G, k0):
        M = G @ G.T
        return (self.c * M + self.eps * Dg(M, cayley(k0))) / M[4, 4]

    def coords(self, S):
        A = S[:4, :4]; beta = S[:4, 4]
        w = np.trace(A) / 4
        X = A - w * np.eye(4)
        xb = np.linalg.norm(beta) / 2
        e = beta / (2 * xb)
        m = e @ X @ e / 3
        nX2 = np.sum(X * X)
        return dict(w=w, L=4 * (w - 1), xb=xb, m=m, Q=nX2 - 12 * xb * xb, yt2=nX2 - 12 * m * m)

    def cons(self, S, co):
        lam = np.linalg.eigvalsh(S)[-1]
        nu = 1 + 4 * co['xb'] ** 2
        g = [co['L'], co['xb'] - self.xlo, co['m'] - co['xb'], co['Q'] - self.k * co['yt2'],
             self.LW - lam, nu * self.LW - lam * lam]
        if NOW2:      # 校准：去掉 (W2)，该位置填常数 1
            g[5] = 1.0
        if self.use_gap:
            g.append(self.c ** 2 * co['w'] - co['xb'] ** 2 - self.Gam)
        return np.array(g)

    def step(self, S, kp):
        T = S @ S
        return (self.c * T + self.eps * Dg(T, cayley(kp))) / T[4, 4]

    def obj(self, kind, co, co2):
        if kind == 'psi':
            P0 = co['L'] + self.TH * co['Q']
            P1 = co2['L'] + self.TH * co2['Q']
            return P1 / P0 - self.g if P0 > 0 else np.inf
        if kind == 'xb':
            return co2['xb'] - self.xlo
        if kind == 'mx':
            return co2['m'] - co2['xb']
        if kind == 'q':
            return co2['Q'] - self.k * co2['yt2']
        if kind == 'L':
            return co2['L']

    def evaluate(self, x, kind):
        G = x[:25].reshape(5, 5); k0 = x[25:31]; kp = x[31:37]
        S = self.S_of(G, k0)
        co = self.coords(S)
        cs = self.cons(S, co)
        if np.any(cs < 0) or not np.all(np.isfinite(cs)):
            return None, cs
        co2 = self.coords(self.step(S, kp))
        return self.obj(kind, co, co2), cs

def orbit_starts(md, rng, n_traj=60):
    """纯初态的轨道态：rho0 = v v^T，v = (sqrt(g1) a, sqrt(g2))，z0 = g1/g2 in (4, LW-1]。"""
    out = []
    for _ in range(n_traj):
        z0 = 4 + (md.LW - 5) * rng.random() ** 2
        g2 = 1 / (1 + z0); g1 = 1 - g2
        a = rng.normal(size=4); a /= np.linalg.norm(a)
        v = np.concatenate([np.sqrt(g1) * a, [np.sqrt(g2)]])
        rho = np.outer(v, v)
        for n in range(1, 6):
            k = rng.normal(size=6) * rng.choice([0.1, 0.5, 2.0])
            S = (md.c * rho + md.eps * Dg(rho, cayley(k))) / rho[4, 4]
            if n >= 2:
                # 状态 S 的 (P*) 参数：M = rho（与 S_{n-1}^2 成比例），F0 = cayley(k)
                L = np.linalg.cholesky(rho + 1e-15 * np.eye(5))
                x = np.concatenate([L.ravel(), k, rng.normal(size=6)])
                if md.evaluate(x, 'L')[0] is not None:
                    out.append(x)
            rho = S @ S
            rho /= rho[4, 4]
    return out

def climb(md, x, f, iters, rng, sig=0.05):
    """保持可行的随机爬山：f(x) -> 值或 None（不可行）。"""
    fx = f(x)
    if fx is None:
        return x, np.inf
    for it in range(iters):
        y = x.copy()
        r = rng.random()
        if r < 0.3:
            idx = rng.choice(37, size=rng.integers(1, 6), replace=False)
            y[idx] += sig * rng.normal(size=len(idx))
        elif r < 0.5:
            y[31:37] += sig * 3 * rng.normal(size=6)      # 只动对手的基
        else:
            y += sig * rng.normal(size=37) * (rng.random(37) < 0.5)
        fy = f(y)
        if fy is not None and fy < fx:
            x, fx = y, fy
            sig = min(sig * 1.5, 1.0)
        else:
            sig = max(sig * 0.97, 1e-7)
    return x, fx

CORNERS = {
    'orbit': None,
    'l0': lambda co, cs: cs[0],          # L -> 0
    'dm0': lambda co, cs: cs[2],         # m - x -> 0
    'gap': lambda co, cs: cs[6] if len(cs) > 6 else cs[2],
    'w2': lambda co, cs: cs[5],
    'w1': lambda co, cs: cs[4],
    'xlo': lambda co, cs: cs[1],
    'q': lambda co, cs: cs[3],
}

def run(case, tper, use_gap, kinds, seed=1):
    md = Model(CASES[case], use_gap)
    rng = np.random.default_rng(seed)
    starts = orbit_starts(md, rng)
    res = []
    for kind in kinds:
        best = None
        for cn, cf in CORNERS.items():
            t0 = time.time()
            x = starts[rng.integers(len(starts))].copy()
            if cf is not None:
                def fc(y):
                    v, cs = md.evaluate(y, 'L')
                    if v is None:
                        return None
                    S = md.S_of(y[:25].reshape(5, 5), y[25:31]); co = md.coords(S)
                    return cf(co, cs)
                x, _ = climb(md, x, fc, 1500, rng)
            def fo(y):
                return md.evaluate(y, kind)[0]
            while time.time() - t0 < tper:
                x, fx = climb(md, x, fo, 1500, rng)
            # 对手的基再独立重启 30 次
            fx = fo(x)
            for _ in range(30):
                y = x.copy(); y[31:37] = rng.normal(size=6) * rng.choice([0.3, 1, 3])
                y, fy = climb(md, y, lambda z: fo(np.concatenate([x[:31], z[31:37]])), 300, rng)
                if fy < fx:
                    x, fx = np.concatenate([x[:31], y[31:37]]), fy
            S = md.S_of(x[:25].reshape(5, 5), x[25:31]); co = md.coords(S); cs = md.cons(S, co)
            rec = dict(case=case, kind=kind, corner=cn, val=float(fx), L=float(co['L']), xb=float(co['xb']),
                       mm=float(co['m'] - co['xb']), Q=float(co['Q']), cons=[float(v) for v in cs], x=x.tolist())
            res.append(rec)
            print(f"{case} gap={use_gap} {kind:4s} {cn:5s} min {fx:.4e}  L {co['L']:.4g} x {co['xb']:.5f} m-x {co['m']-co['xb']:.3e} "
                  f"Q {co['Q']:.3e} cons-min {cs.min():.2e} ({time.time()-t0:.0f}s)", flush=True)
            if best is None or fx < best['val']:
                best = rec
    return res

if __name__ == '__main__':
    case = sys.argv[1]; tper = float(sys.argv[2])
    use_gap = (sys.argv[3] if len(sys.argv) > 3 else 'gap') == 'gap'
    kinds = (sys.argv[4] if len(sys.argv) > 4 else 'psi,xb,mx,q,L').split(',')
    res = run(case, tper, use_gap, kinds)
    fn = f"runs/adv/{case}{'_now2' if NOW2 else ''}_{'gap' if use_gap else 'nogap'}_{'-'.join(kinds)}.json"
    json.dump(res, open(fn, 'w'))
    print('saved', fn)
