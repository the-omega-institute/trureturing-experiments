"""r17: look for real counterexamples to the mutated one-step claim near a failing box of the mutated certificate.
Usage: mutchk17.py c mut x sig psi theta seconds   (region-1 coordinates of the failing box; L is set just above the U>0 boundary)"""
import sys, numpy as np, mpmath as mp
c, mut, x0, sg0, ps0, th0, secs = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])
sys.argv = ['advgen17.py', str(c), '0', '7', mut]
src = open('advgen17.py').read().split("res = {}")[0]
exec(src)
best = (np.inf, None)
for trial in range(200):
    x = x0 * (1 + 0.2 * rng.normal()); m = sg0 * x * (1 + 0.01 * rng.normal()); y = ps0 * x * abs(1 + 0.3 * rng.normal())
    th = min(1.0, max(0.0, th0 + 0.01 * rng.normal()))
    rr = y * np.sqrt(max(0, (1 - th * th) / 2)); R = th * y
    u = rng.normal(size=3); u /= np.linalg.norm(u)
    ev = rng.normal(size=3); ev -= ev.mean(); ev *= R / np.linalg.norm(ev)
    Q3 = np.linalg.qr(rng.normal(size=(3, 3)))[0]; Rm = Q3 @ np.diag(ev) @ Q3.T
    p = np.array([0.0, x, m] + list(rr * u) + [Rm[0, 0], Rm[1, 1], Rm[0, 1], Rm[0, 2], Rm[1, 2]])
    d = coords(build(p)); U0 = U_of(d, c, des)
    p[0] = max(0.0, -U0) * 1.000001 + 1e-15
    O0 = np.linalg.qr(rng.normal(size=(4, 4)))[0]
    v, info = f(p, O0, np.zeros(6))
    if not np.isfinite(v):
        continue
    v, info = descend(p, O0, secs / 200)
    if info is not None and v < best[0]:
        best = (v, info)
v, info = best
if info is None:
    print('no admissible start'); sys.exit()
d = info['d']
print(f"c={c} mut={mut}: min E/(L+|Q|+c^2xy^2) = {v:.5g}, E = {info['E']:.4g}, U = {info['U']:.3g}, L={d['L']:.3g} x={d['x']:.4g} m/x={d['m']/d['x']:.4g} y/x={d['y']/d['x']:.3g} th={d['th']:.3g} Q={d['Q']:.3g}")
import json
json.dump([dict(c=c, des=des, S=info['S'].tolist(), O=info['O'].tolist(), v=v)], open(f'mut/cex_{mut}_c{c}.json', 'w'))
