"""r17: adversarial search over general states that satisfy all hypotheses of the one-step lemma (Lemma 6X is
stated for such states, reachable or not): memory inequality A >= beta beta^T / c, beta != 0, W1-W4, S >= 0, U > 0.
State coordinates: e = first basis vector, X = m T_e + e r^T + r e^T + R_perp, A = X + w I, beta = 2 x e.
Joint coordinate descent over (L, x, m, r, R_perp, next basis) minimising E/(L+|Q|+c^2 x y^2), E = nu (U' - g U),
from structured starts in each region (incl. Q < 0 with U -> 0+, the near-tie point, and region 2).
Usage: advgen17.py c seconds seed"""
import sys, time, json
import numpy as np
from model17 import DES, G, ELL, LQ, xplus, coords, U_of, step, hyp, region, design_for

c = float(sys.argv[1]); budget = float(sys.argv[2]); seed = int(sys.argv[3])
MUT = sys.argv[4] if len(sys.argv) > 4 else 'none'
des = design_for(c); rng = np.random.default_rng(seed)
if MUT == 'k125': DES[des]['k'] *= 1.25
if MUT == 'khalf': DES[des]['k'] *= 0.5
if MUT == 'b045': DES[des]['knots'][0] = (0, 0.8)
if MUT == 'g43': G = 4.0 / 3.0
lq = LQ(c); xpc = xplus(c)
t0 = time.time()
iu = np.triu_indices(4, 1)


def cayley(Kv):
    K = np.zeros((4, 4)); K[iu] = Kv; K = K - K.T
    return np.linalg.solve(np.eye(4) - K, np.eye(4) + K)


def build(p):
    """p = [L, x, m, r1, r2, r3, R11, R22, R12, R13, R23]"""
    L, x, m = p[0], p[1], p[2]
    w = 1 + L / 4
    e = np.array([1.0, 0, 0, 0])
    r = np.array([0.0, p[3], p[4], p[5]])
    Rp = np.zeros((4, 4))
    Rp[1, 1], Rp[2, 2] = p[6], p[7]; Rp[3, 3] = -p[6] - p[7]
    Rp[1, 2] = Rp[2, 1] = p[8]; Rp[1, 3] = Rp[3, 1] = p[9]; Rp[2, 3] = Rp[3, 2] = p[10]
    X = m * (4 * np.outer(e, e) - np.eye(4)) + np.outer(e, r) + np.outer(r, e) + Rp
    S = np.zeros((5, 5)); S[:4, :4] = X + w * np.eye(4); S[:4, 4] = 2 * x * e; S[4, :4] = 2 * x * e; S[4, 4] = 1
    return S


def f(p, O0, Kv):
    if p[1] <= 0:
        return np.inf, None
    S = build(p)
    d = coords(S)
    ok, bad = hyp(S, c, d)
    if not ok:
        return np.inf, None
    U = U_of(d, c, des)
    if not (U > 0):
        return np.inf, None
    O = O0 @ cayley(Kv)
    Un = U_of(coords(step(S, c, O)), c, des)
    E = d['nu'] * (Un - G * U)
    n1 = d['L'] + abs(d['Q']) + c * c * d['x'] * d['y2']
    return E / n1, dict(E=E, U=U, d=d, S=S, O=O)


def start(kind):
    for _ in range(2000):
        if kind == 'tie':        # near the tie point L=0, Q=0, y=0, m=x, x near x_+ (c > 4/9) or anywhere in (0, c]
            x = (xpc if np.isfinite(xpc) and rng.uniform() < 0.7 else rng.uniform(0.02, c)) * (1 + 0.05 * rng.normal())
            p = np.array([10 ** rng.uniform(-6, -1), x, x * (1 + 10 ** rng.uniform(-6, -1) * rng.normal())] +
                         list(10 ** rng.uniform(-6, -2) * rng.normal(size=8)))
        elif kind == 'Qneg':     # region 1, Q < 0, U small
            x = rng.uniform(0.02, 0.5); m = x * rng.uniform(-1, 1)
            y = x * rng.uniform(0, 1) * 3
            p = np.array([0.0, x, m] + list(y / 3 * rng.normal(size=8)))
            d = coords(build(p)); U0 = U_of(d, c, des)
            p[0] = max(0.0, -U0) * (1 + 10 ** rng.uniform(-6, -1))
        elif kind == 'reg2':     # y >= 4 x
            x = rng.uniform(0.0, 0.35); y = rng.uniform(4 * x, 1.6)
            v = rng.normal(size=8); v *= y / np.sqrt(2 * (v[:3] @ v[:3]) + 2 * (v[3] ** 2 + v[4] ** 2 + v[3] * v[4]) * 1 + 2 * (v[5:] @ v[5:]) + 1e-300)
            p = np.array([10 ** rng.uniform(-5, 0), x, rng.uniform(-0.3, 0.6)] + list(v))
        elif kind == 'hot':      # the certificate's tight spot in region 2 (L ~ 0, y ~ 1.36, x/y ~ 0.18, m ~ 0.19, theta ~ 0.75)
            y = 1.36 * (1 + 0.1 * rng.normal()); x = 0.18 * y * (1 + 0.1 * rng.normal()); th = min(0.99, 0.75 + 0.1 * rng.normal())
            rr = y * np.sqrt((1 - th * th) / 2); R = th * y
            u = rng.uniform(-1, 1, 3); u /= np.linalg.norm(u)
            ev = rng.normal(size=3); ev -= ev.mean(); ev *= R / np.linalg.norm(ev)
            Q3 = np.linalg.qr(rng.normal(size=(3, 3)))[0]; Rm = Q3 @ np.diag(ev) @ Q3.T
            p = np.array([10 ** rng.uniform(-5, -1), x, 0.19 * (1 + 0.1 * rng.normal())] + list(rr * u) +
                         [Rm[0, 0], Rm[1, 1], Rm[0, 1], Rm[0, 2], Rm[1, 2]])
        else:                    # generic
            x = rng.uniform(0.01, 0.52); p = np.array([rng.uniform(0, lq), x, rng.uniform(-0.3, 0.6)] + list(rng.normal(size=8) * 10 ** rng.uniform(-3, -0.3)))
        O0 = np.linalg.qr(rng.normal(size=(4, 4)))[0]
        v, info = f(p, O0, np.zeros(6))
        if np.isfinite(v):
            # best of a few bases
            for _ in range(10):
                O1 = np.linalg.qr(rng.normal(size=(4, 4)))[0]
                v1, _i = f(p, O1, np.zeros(6))
                if v1 < v:
                    v, O0 = v1, O1
            return p, O0
    return None, None


def descend(p, O0, tmax):
    Kv = np.zeros(6); v, info = f(p, O0, Kv)
    sp = np.maximum(np.abs(p) * 0.2, 1e-3); sk = 0.3
    tend = time.time() + tmax
    while time.time() < tend:
        imp = False
        for j in range(11):
            for sg in (-1, 1):
                q = p.copy(); q[j] += sg * sp[j]
                v2, i2 = f(q, O0, Kv)
                if v2 < v:
                    p, v, info, imp = q, v2, i2, True
        for j in range(6):
            for sg in (-1, 1):
                K2 = Kv.copy(); K2[j] += sg * sk
                v2, i2 = f(p, O0, K2)
                if v2 < v:
                    Kv, v, info, imp = K2, v2, i2, True
        if not imp:
            sp *= 0.5; sk *= 0.5
            if sk < 1e-9:
                break
    return v, info


res = {}
kinds = ['tie', 'Qneg', 'reg2', 'hot', 'gen']
k = 0
while time.time() - t0 < budget:
    kind = kinds[k % len(kinds)]; k += 1
    p, O0 = start(kind)
    if p is None:
        continue
    v, info = descend(p, O0, min(4.0, budget - (time.time() - t0)))
    if info is None:
        continue
    d = info['d']; reg = region(d)
    key = (kind, reg)
    if key not in res or v < res[key][0]:
        res[key] = (v, info)
print(f"c={c} design d{des} mut={MUT} L_Q={lq:.6f} x_+={xpc:.6f} descents={k} time={time.time()-t0:.0f}s")
out = []
neg = 0
for key in sorted(res):
    v, info = res[key]; d = info['d']
    sc = c * c * d['x'] * d['y2'] if region(d) == 1 else d['y2']
    print(f"  start {key[0]:5s} region {key[1]}: min E/(L+|Q|+c^2xy^2) = {v:.5g}  E/Sc = {info['E']/sc if sc>0 else float('inf'):.4g}  at L={d['L']:.4g} x={d['x']:.4g} m={d['m']:.4g} y={d['y']:.4g} th={d['th']:.3g} Q={d['Q']:.4g} U={info['U']:.3g}")
    if info['E'] < 0:
        neg += 1
    out.append(dict(c=c, des=des, S=info['S'].tolist(), O=info['O'].tolist(), v=v, kind=key[0], reg=key[1]))
print(f"  minima with E < 0: {neg}")
json.dump(out, open(f"adv/gen_c{c}_s{seed}{'' if MUT == 'none' else '_' + MUT}.json", "w"))
