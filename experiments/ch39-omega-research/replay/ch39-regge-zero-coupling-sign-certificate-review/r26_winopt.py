"""独立核对 26：r19 的最小余量用带约束的光滑优化再求一遍（r19 只是随机下降，可能没有到底）。
变量是锥内点的十条平方边 q（取 q<=1、16 det G>=1，即 Q<=1 的锥内点）与盒中心对该点的五个坐标比。
目标是余量 c+1.2w-l（窗口右端）与 l-c+1.2w（左端），which=0：A 到 Q；which=1：B 到 R。
两种口径：(a) 五个比都在 [(1+e^-1/4)/2,(1+e^1/4)/2]；(b) 另加 PQ 的比恒为 1（程序里 q_PQ=1，盒在这个方向退化）。
    python3 r26_winopt.py
"""
import itertools, sys, time
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(26); r0, r1 = (1 + np.exp(-.25)) / 2, (1 + np.exp(.25)) / 2
EL = list(itertools.combinations(range(5), 2)); EI = {}
for i, (a, b) in enumerate(EL): EI[a, b] = EI[b, a] = i          # P,Q,R,A,B=0..4
IX = {0: [EI[0, 3], EI[2, 3], EI[0, 2], EI[0, 1], EI[1, 2], EI[1, 3]], 1: [EI[0, 4], EI[1, 4], EI[0, 1], EI[0, 2], EI[1, 2], EI[2, 4]]}   # dX dY e uX uY l
PQ = {0: 3, 1: 2}                                                   # PQ 在上面五个里的位置
def margin(z, which, side):
    q = z[:10]; dX, dY, e, uX, uY = (q[i] * z[10 + j] for j, i in enumerate(IX[which][:5])); l = q[IX[which][5]]
    t1 = dX * e - (dX + e - dY) ** 2 / 4; t2 = uX * e - (uX + e - uY) ** 2 / 4; c = ((e + dX - dY) / 2 - (e + uX - uY) / 2) ** 2 / e + t1 / e + t2 / e
    w = 2 * np.sqrt(max(t1, 0) * max(t2, 0)) / e; return c + 1.2 * w - l if side else l - c + 1.2 * w
def gram(q):
    G = np.empty((4, 4))
    for a in range(1, 5):
        for b in range(1, 5): G[a-1, b-1] = q[EI[0, a]] if a == b else (q[EI[0, a]] + q[EI[0, b]] - q[EI[a, b]]) / 2
    return G
def h(z): return max(np.linalg.det(gram(z[:10])), 1e-12) ** .25 - .5            # 锥条件（q<=1 时）：det^{1/4}>=1/2，凹
C = np.vstack([np.fromfile(f).reshape(-1, 10) for f in ('extpts.f64', 'conepts.f64', 'w0pts.f64')]); C /= C.max(1, keepdims=True); C = C[rng.permutation(len(C))[:60000]]
t0 = time.time(); good = True
for fixed in (0, 1):
    for which in (0, 1):
        for side in (1, 0):
            lo = np.full(5, r0); hi = np.full(5, r1)
            if fixed: lo[PQ[which]] = hi[PQ[which]] = 1
            best = 9.; arg = None; vals = []
            starts = []; seen = set()
            for c in itertools.product((0, 1), repeat=5):              # 比值取遍全部角点；每个角点取最坏的六个点，再加四个随机点
                R = np.where(np.array(c), hi, lo)
                if tuple(R) in seen: continue
                seen.add(tuple(R)); P = C[rng.integers(len(C), size=1500)]; m = np.array([margin(np.concatenate([p, R]), which, side) for p in P]); starts += [np.concatenate([P[k], R]) for k in np.argsort(m)[:6]] + [np.concatenate([P[k], R]) for k in range(4)]
            for z0 in starts:
                try: s = minimize(margin, z0, args=(which, side), method='SLSQP', bounds=[(.02, 1.)] * 10 + list(zip(lo, hi)), constraints=[{'type': 'ineq', 'fun': h}], options={'maxiter': 300, 'ftol': 1e-12})
                except Exception: continue
                z = s.x; G = gram(z[:10])
                if np.linalg.eigvalsh(G)[0] <= 0 or h(z) < -1e-7: continue
                vals.append(s.fun)
                if s.fun < best: best, arg = s.fun, z
            vals.sort(); good &= best > 0
            print(f"[{'ok' if best > 0 else 'FAILED'}]   口径 {'ab'[fixed]}，which={which}，{'右' if side else '左'}端：最小余量 {best:.6f}（{len(vals)} 个起点收敛，最小的五个 {np.round(vals[:5], 6)}）；q={arg[:10].round(4)}，比={arg[10:].round(3)}，{time.time()-t0:.0f} 秒", flush=True)
print('RESULT: as stated' if good else 'RESULT: FAILED'); sys.exit(not good)
