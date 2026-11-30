"""在完整十三格上以三个有限补丁给出净指数三的区间证书。"""
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
source = run_path(str(ROOT / "ch39-weyl-full-clock-endpoint.py"))
SIZE = 13
STEPS = [tuple(int(i == j) for i in range(4)) for j in range(4)] + [(-1,) * 4]
BOX = list(product(range(2), repeat=4))
CENTERS = [(0, 0, 0, 0), (4, 4, 4, 4), (8, 8, 8, 8)]
PHASES = (8, 6, 11, 5, 10, 6, 2, 2, 0, 11, 8, 9, 6, 8, 4, 7, 12,
          9, 10, 6, 3, 10, 12, 0, 0, 9, 6, 0, 3, 10, 2, 5, 5)


def green_table(roots, spin):
    # H(p)^2 的动能为五维正弦向量在零和超平面上的投影模方。
    entries = []
    for k in product(range(SIZE), repeat=4):
        z = [roots[j % SIZE] for j in (*k, -sum(k))]
        scalar = arb(61)/40 - sum(t.real for t in z)
        sines = [t.imag for t in z]
        total = sum(sines)
        denom = scalar*scalar + sum(t*t for t in sines) - total*total/5
        assert denom > 0
        entries.extend(t/denom for t in (scalar, *sines))
    # 正指数有限 Fourier 变换。每次重排数据，把下一动量轴移到首位。
    transform = acb_mat([[roots[i*j % SIZE]/SIZE for j in range(SIZE)] for i in range(SIZE)])
    for _ in range(4):
        data = transform * acb_mat(SIZE, SIZE**3 * 6, entries)
        entries = [data[a, 6*((b*SIZE+c)*SIZE+d)+f]
                   for b,c,d,a in product(range(SIZE), repeat=4) for f in range(6)]
    def value(delta):
        a,b,c,d = (j % SIZE for j in delta)
        index = 6*(((a*SIZE+b)*SIZE+c)*SIZE+d)
        return sum((spin[j]*entries[index+j] for j in range(6)), acb_mat(4,4))
    return value


def inertia(mat):
    approx, basis = np.linalg.eigh(np.array(mat.tolist(), dtype=complex))
    counts = []
    for sign in (-1, 1):
        cols = acb_mat(basis[:, sign*approx > 0].tolist())
        reduced = cols.conjugate().transpose() * ((mat*cols)*sign)
        for i in range(reduced.nrows()):
            assert reduced[i,i].real > sum(abs(reduced[i,j]) for j in range(reduced.ncols()) if j != i)
        counts.append(cols.ncols())
    assert sum(counts) == mat.nrows()
    return counts


def verify():
    ctx.prec = 192
    roots = [acb(0, 2*arb.pi()*j/SIZE).exp() for j in range(SIZE)]
    _, doubled = source["transport"](None)
    coeff = [acb_mat([[t[2*i,2*j] for j in range(4)] for i in range(4)]) for t in doubled]
    g5 = acb_mat(np.diag([1,1,-1,-1]).tolist())
    spin = [g5] + [(t-t.conjugate().transpose())*acb(0,1) for t in coeff]
    green = green_table(roots, spin)
    sites = [tuple(x+y for x,y in zip(c,u)) for c in CENTERS for u in BOX]
    blocks = {}
    size = 4*len(sites)
    g = acb_mat(size,size)
    for i, x in enumerate(sites):
        for j, y in enumerate(sites):
            delta = tuple(a-b for a,b in zip(x,y))
            if delta not in blocks:
                blocks[delta] = green(delta)
            block = blocks[delta]
            for a,b in product(range(4), repeat=2):
                g[4*i+a,4*j+b] = block[a,b]
    local = {x:i for i,x in enumerate(BOX)}
    edges = [(i,local[y],j) for i,x in enumerate(BOX) for j,s in enumerate(STEPS)
             if (y := tuple(a+b for a,b in zip(x,s))) in local]
    assert len(edges)==len(PHASES)==33 and len(sites)==48
    e = acb_mat(size,size)
    for patch in range(3):
        for (i,j,step), phase in zip(edges, PHASES):
            row, col = 4*(16*patch+i), 4*(16*patch+j)
            v = coeff[step]*(roots[phase]-1)
            for a,b in product(range(4), repeat=2):
                e[row+a,col+b] += v[a,b]
                e[col+b,row+a] += v[a,b].conjugate()
    for k in range(1,4):
        d = 64*k
        local_g = acb_mat([[g[i,j] for j in range(d)] for i in range(d)])
        defect = acb_mat([[e[i,j] for j in range(d)] for i in range(d)])
        original = local_g.inv()
        old, new = inertia(original), inertia(original+defect)
        print("补丁数、自由与改边 Schur 块负正惯性、整格净指数", k, old, new, new[0]-old[0], flush=True)
        assert new[0]-old[0] == k
    print("每补丁真正改边数", sum(p != 0 for p in PHASES))


if __name__ == "__main__":
    verify()
