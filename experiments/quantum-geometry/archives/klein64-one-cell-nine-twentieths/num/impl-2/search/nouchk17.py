"""r17: the 'noU' mutation drops U > 0; are there window states (U <= 0 allowed) with E = nu(U' - g U) < 0 ?"""
import sys, numpy as np
sys.argv = ['advgen17.py', '0.42', '0', '11']
src = open('advgen17.py').read().split("res = {}")[0]
exec(src)
def f2(p, O):
    S = build(p); d = coords(S); ok, bad = hyp(S, c, d)
    if not ok: return np.inf, None
    U = U_of(d, c, des); Un = U_of(coords(step(S, c, O)), c, des)
    return d['nu'] * (Un - G * U), (U, d)
best = (np.inf, None)
for t in range(3000):
    x = rng.uniform(0.01, 0.4); m = x * rng.uniform(-1, 1)
    p = np.array([rng.uniform(0, 0.05), x, m] + list(1e-3 * rng.normal(size=8)))
    O = np.linalg.qr(rng.normal(size=(4, 4)))[0]
    E, info = f2(p, O)
    if info is not None and E < best[0]:
        best = (E, info, p)
E, (U, d), p = best
print(f"c=0.42 d1, window state without U>0: E = {E:.5g}, U = {U:.4g}, L={d['L']:.3g} x={d['x']:.3g} m={d['m']:.3g} y={d['y']:.2g} Q={d['Q']:.3g}")
