"""Second implementation of the annealed importance sampling behind Lemma 6 (numpy, own lattice, pivots of the Gram matrix).

    python3 ais_second.py K R SEED TMAX STATE     runs R independent copies with K temperatures ; stops after TMAX seconds
                                                  and continues from STATE when it is called again ; a checkpoint is
                                                  written every minute, with a line of text in STATE.txt
STATE is an .npz file of plain arrays (step, positions, log weights); the state of the random generator is stored in it
as text.  It is read without pickle.
Path: 1_C exp(-V - beta sum (log q_e - c_e)^2) dq, beta from 600 to 0.  Every weight w satisfies E w = Z_0 for every K.
Edges of one of the fifteen axis classes never share a simplex, so a class is updated at once.
"""
import json
import math
import os
import sys
import time
import numpy as np
import checks as lat

PAIRS = lat.PAIRS
N, B0, B1 = 3840, 600.0, 1.2
SE = np.array(lat.SE)
SHORT = np.array([lat.KIND[e] for e in range(N)])
CENTRE = np.where(SHORT, 1.247, 1.42)


def classes():
    out = {}
    for path in lat.SIMP:
        for i, j in PAIRS:
            d = tuple((b - a) % 4 for a, b in zip(path[i], path[j]))
            out.setdefault(d, set()).add(lat.EDGE[frozenset((path[i], path[j]))])
    res = []
    for d, edges in sorted(out.items()):
        edges = np.array(sorted(edges))
        inc = np.array([lat.INC[e] for e in edges])                         # edges x incident simplices
        assert len(edges) == 256 and len(np.unique(inc)) == inc.size
        pos = (SE[inc] == edges[:, None, None]).argmax(2)
        res.append((edges, inc, pos))
    assert len(res) == 15
    return res


def volume(q):
    """q: list of ten arrays (order 01 02 03 04 12 13 14 23 24 34) ; sqrt(det)/24, nan outside of the cone"""
    a, b, c, d = q[0], q[1], q[2], q[3]
    g12, g13, g14 = (a + b - q[4]) / 2, (a + c - q[5]) / 2, (a + d - q[6]) / 2
    g23, g24, g34 = (b + c - q[7]) / 2, (b + d - q[8]) / 2, (c + d - q[9]) / 2
    l12, l13, l14 = g12 / a, g13 / a, g14 / a
    p2 = b - l12 * g12
    h23, h24 = g23 - l12 * g13, g24 - l12 * g14
    m23, m24 = h23 / p2, h24 / p2
    p3 = c - l13 * g13 - m23 * h23
    h34 = g34 - l13 * g14 - m23 * h24
    p4 = d - l14 * g14 - m24 * h24 - h34 * h34 / p3
    det = a * p2 * p3 * p4
    Q = q[0]
    for y in q[1:]:
        Q = np.maximum(Q, y)
    ok = (p2 > 0) & (p3 > 0) & (p4 > 0) & (16 * det >= Q ** 4)
    return np.where(ok, np.sqrt(np.where(ok, det, 1.0)) / 24, np.nan)


def schedule(K):
    K1 = int(K * .6)
    k = np.arange(K + 1)
    b = np.where(k <= K1, B0 * (B1 / B0) ** (k / K1), B1 * (1 - (k - K1) / (K - K1)))
    b[K] = 0
    return b


def save(path, k, x, lw, rng, K):
    np.savez(path + '.tmp.npz', k=k, x=x, lw=lw, rng=json.dumps(rng.bit_generator.state))
    os.replace(path + '.tmp.npz', path)
    with open(path + '.txt', 'a') as f:
        f.write(time.strftime('%H:%M:%S ', time.gmtime()) + f'step {k} of {K} log weights ' + ' '.join(f'{y:.3f}' for y in lw) + '\n')


def main():
    K, R, seed, tmax, path = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    t0 = time.time()
    np.seterr(all='ignore')
    beta = schedule(K)
    cls = classes()
    if os.path.exists(path):
        d = np.load(path, allow_pickle=False)
        k0, x, lw = int(d['k']), d['x'], d['lw']
        rng = np.random.default_rng()
        rng.bit_generator.state = json.loads(str(d['rng']))
    else:
        rng = np.random.default_rng(seed)
        x = CENTRE + rng.standard_normal((R, N)) / math.sqrt(2 * B0)
        V = volume([np.exp(x[:, SE[:, k]]) for k in range(10)])
        lw = np.where(np.isnan(V).any(1), -np.inf, -V.sum(1) + x.sum(1) + .5 * N * math.log(math.pi / B0))
        assert np.isfinite(lw).all()
        k0 = 0
    q = np.exp(x)
    V = volume([q[:, SE[:, k]] for k in range(10)])
    cols = [[SE[inc.ravel(), k] for k in range(10)] for _, inc, _ in cls]
    k = k0
    last = time.time()
    while k < K and time.time() - t0 < tmax:
        lw += (beta[k] - beta[k + 1]) * ((x - CENTRE) ** 2).sum(1)
        b = beta[k + 1]
        step = min(.42, 2.1 / math.sqrt(2 * b + 18))
        for (edges, inc, pos), col in zip(cls, cols):
            g = step * (2 * rng.random((R, 256)) - 1)
            old = x[:, edges]
            new = old + g
            qn = np.repeat(np.exp(new), inc.shape[1], axis=1)
            p = pos.ravel()
            V1 = volume([np.where(p == j, qn, q[:, col[j]]) for j in range(10)]).reshape(R, 256, -1)
            dV = (V1 - V[:, inc]).sum(2)
            c = CENTRE[edges]
            la = -dV - b * ((new - c) ** 2 - (old - c) ** 2) + g
            acc = np.log(rng.random((R, 256))) < la                          # nan compares as False: outside of the cone
            r, e = np.nonzero(acc)
            x[r, edges[e]] = new[r, e]
            q[r, edges[e]] = np.exp(new[r, e])
            V[r[:, None], inc[e]] = V1[r, e]
        g = .05 * (2 * rng.random(R) - 1)
        S = V.sum(1)
        la = N * g - S * np.expm1(2 * g) - b * (2 * g * (x - CENTRE).sum(1) + N * g * g)
        g = np.where(np.log(rng.random(R)) < la, g, 0)
        x += g[:, None]
        q *= np.exp(g)[:, None]
        V *= np.exp(2 * g)[:, None]
        k += 1
        if k % 500 == 0:
            q = np.exp(x)
            V = volume([q[:, SE[:, j]] for j in range(10)])
            assert np.isfinite(V).all()
        if time.time() - last > 60:
            save(path, k, x, lw, rng, K)
            last = time.time()
    save(path, k, x, lw, rng, K)
    print(f'step {k} of {K}, {time.time() - t0:.0f} s, V {np.round(V.sum(1)[:4], 1)}')
    if k == K:
        print('log w', ' '.join(f'{y:.3f}' for y in lw))


if __name__ == '__main__':
    main()
