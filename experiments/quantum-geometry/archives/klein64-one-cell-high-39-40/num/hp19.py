#!/usr/bin/env python3
"""对抗搜索终点的 50 位重算：从 (G, F0, F') 的同一组参数，用 mpmath 重新算矩阵、约束与目标。
用法：python3 -I hp19.py runs/adv/*.json"""
import sys, json
import mpmath as mp
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adv19 import CASES
mp.mp.dps = 50

def cay(k):
    K = mp.zeros(4, 4)
    idx = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    for v, (i, j) in zip(k, idx):
        K[i, j] = mp.mpf(v); K[j, i] = -mp.mpf(v)
    I = mp.eye(4)
    return mp.inverse(I - K) * (I + K)

def Dg(T, F):
    R = mp.zeros(5, 5)
    B = T[0:4, 0:4]
    d = [sum(F[i, j] * B[i, k] * F[k, j] for i in range(4) for k in range(4)) for j in range(4)]
    for i in range(4):
        for k in range(4):
            R[i, k] = sum(F[i, j] * d[j] * F[k, j] for j in range(4))
    R[4, 4] = T[4, 4]
    return R

def coords(S):
    w = sum(S[i, i] for i in range(4)) / 4
    beta = [S[i, 4] for i in range(4)]
    xb = mp.sqrt(sum(b * b for b in beta)) / 2
    e = [b / (2 * xb) for b in beta]
    X = mp.matrix(4, 4)
    for i in range(4):
        for j in range(4):
            X[i, j] = S[i, j] - (w if i == j else 0)
    m = sum(e[i] * X[i, j] * e[j] for i in range(4) for j in range(4)) / 3
    nX2 = sum(X[i, j] ** 2 for i in range(4) for j in range(4))
    return dict(w=w, L=4 * (w - 1), xb=xb, m=m, Q=nX2 - 12 * xb * xb, yt2=nX2 - 12 * m * m)

def main():
    for fn in sys.argv[1:]:
        for r in json.load(open(fn)):
            P = CASES[r['case']]
            c = mp.mpf(P['c']); eps = 1 - c
            k = mp.mpf(P['k']); TH = mp.mpf(P['TH']); g = mp.mpf(P['g']); xlo = mp.mpf(P['xlo']); LW = mp.mpf(P['LW'])
            Gam = c * c * (1 - c * c) ** 2 / ((1 + c * c) * (1 + 4 * c * c))
            x = r['x']
            G = mp.matrix(5, 5)
            for i in range(5):
                for j in range(5):
                    G[i, j] = mp.mpf(x[5 * i + j])
            M = G * G.T
            S = (c * M + eps * Dg(M, cay(x[25:31]))) / M[4, 4]
            co = coords(S)
            lam = max(mp.eigsy(S)[0])
            nu = 1 + 4 * co['xb'] ** 2
            cons = [co['L'], co['xb'] - xlo, co['m'] - co['xb'], co['Q'] - k * co['yt2'], LW - lam, nu * LW - lam * lam,
                    c * c * co['w'] - co['xb'] ** 2 - Gam]
            T = S * S
            S2 = (c * T + eps * Dg(T, cay(x[31:37]))) / T[4, 4]
            c2 = coords(S2)
            P0 = co['L'] + TH * co['Q']; P1 = c2['L'] + TH * c2['Q']
            vals = dict(psi=P1 / P0 - g, xb=c2['xb'] - xlo, mx=c2['m'] - c2['xb'], q=c2['Q'] - k * c2['yt2'], L=c2['L'])
            v = vals[r['kind']]
            print(f"{r['case']} {r['kind']:4s} {r['corner']:5s} float {r['val']:.6e}  mp50 {mp.nstr(v, 12)}  "
                  f"cons-min(gap incl.) {mp.nstr(min(cons), 4)} gap {mp.nstr(cons[6], 4)} W2 {mp.nstr(cons[5], 4)} L {mp.nstr(co['L'], 5)} "
                  f"m-x {mp.nstr(cons[2], 4)}")

if __name__ == '__main__':
    main()
