"""极点辐边色单态像上的全库仑广义谱，保留实际非正交内积。"""
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

local = run_path(str(Path(__file__).with_name("ch39-unmarked-site-chord-response.py")))
shell = local["shell"]
charges = (-9,4,5)
sectors = [[t for t in product(range(3),repeat=3) if sum(t)%3 == k] for k in range(3)]
positions = list(combinations_with_replacement(range(19),3))
ones = acb_mat([[1]*19 for _ in range(19)])


def green_cost(height,transport=None):
    neutral = (shell["laplacian"](0,height)+ones).inv()-ones/361
    greens = [(0,neutral)]
    for a,b in combinations(charges,2):
        greens.append((a-b,shell["laplacian"](a-b,height).inv()))
    if transport is None:
        transport = [acb(1)]*19
    pair = {(i,j):sum((g[i,i]+g[j,j]-2*g[i,j]*(transport[i]*transport[j].conjugate())**q).real
                      for q,g in greens)/3
            for i,j in combinations_with_replacement(range(19),2)}
    return [pair[i,j]+pair[j,k]+pair[i,k] for i,j,k in positions]


def singlet_blocks(height,transport=None):
    cost = green_cost(height,transport)
    frames = [local["light_basis"](height,q)[1] for q in charges]
    if transport is not None:
        for q,frame in zip(charges,frames):
            for i,phase in enumerate(transport):
                factor = phase**q
                for k in range(3):
                    frame[i,k] *= factor
    blocks = []
    for sector in sectors:
        rows = []
        weighted = []
        for sites,energy in zip(positions,cost):
            ordered = set(permutations(sites))
            scale = 1/arb(len(ordered)).sqrt()
            row = [scale*sum(frames[0][i,a]*frames[1][j,b]*frames[2][k,c] for i,j,k in ordered)
                   for a,b,c in sector]
            rows.append(row)
            weighted.append([v*energy for v in row])
        coordinates = acb_mat(rows)
        adjoint = coordinates.conjugate().transpose()
        blocks.append((adjoint*coordinates,adjoint*acb_mat(weighted)))
    return blocks


def certified_level(gram,hamiltonian):
    def floating(A):
        return np.array([[complex(A[i,j].mid()) for j in range(9)] for i in range(9)])
    chol_inverse = np.linalg.inv(np.linalg.cholesky(floating(gram)))
    mid = np.linalg.eigvalsh(chol_inverse@floating(hamiltonian)@chol_inverse.conj().T)[0]
    scale = 2**31
    tick = int(mid*scale)
    lo,hi = arb(tick-4)/scale,arb(tick+4)/scale
    for bound,expected in ((lo,0),(hi,1)):
        shifted = hamiltonian-gram*bound
        previous = 1
        count = 0
        for size in range(1,10):
            pivot = acb_mat([[shifted[i,j] for j in range(size)] for i in range(size)]).det().real
            assert pivot > 0 or pivot < 0
            sign = 1 if pivot > 0 else -1
            count += int(sign != previous)
            previous = sign
        assert count == expected
    return lo.union(hi)


def verify():
    ctx.prec = 192
    winners = []
    for n in range(2346312,2346345):
        blocks = singlet_blocks(acb.zeta_zero(n).imag)
        energies = [certified_level(G,H) for G,H in blocks]
        winner = min(range(3),key=lambda k:energies[k].upper())
        assert all(energies[winner] < energies[k] for k in range(3) if k != winner)
        winners.append(winner)
    changes = [2346312+i for i in range(32) if winners[i] != winners[i+1]]
    assert changes == [2346313,2346314,2346315,2346324,2346325,2346327,2346328,2346338,2346339,2346343]
    print("极点色单态像的三字符广义谱，端点改变的十个区间左编号",changes)
    print("33 枚实际零点的基态字符",winners)


if __name__ == "__main__":
    verify()
