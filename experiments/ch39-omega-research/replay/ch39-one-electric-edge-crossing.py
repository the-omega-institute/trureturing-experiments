"""用单条原电场边的电导导数和完整谱验证受保护交叉的局部打开。"""
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

ctx.prec = 160
path = Path(__file__).parent
pub = run_path(str(path / "ch39-full-su3-quantum-coulomb.py"))
full_blocks = pub["full_blocks"]
q, sectors = pub["charges"], pub["sectors"]
shell = pub["native"]["shell"]
w = acb(-arb(1)/2, arb(3).sqrt()/2)
F = acb_mat([[w**(j*k) for k in range(3)] for j in range(3)])
J = acb_mat([[1]*19 for _ in range(19)])

def adj(A):
    return A.conjugate().transpose()

def norm(A):
    return sum(abs(x).upper()**2 for x in A.entries()).sqrt().upper()

def below(A, threshold):
    B = acb_mat(A)
    for i in range(B.nrows()):
        B[i,i] -= threshold
    signs = [False]
    for n in range(1, B.nrows()+1):
        d = acb_mat([[B[i,j] for j in range(n)] for i in range(n)]).det().real
        assert d > 0 or d < 0
        signs.append(d < 0)
    return sum(a != b for a,b in zip(signs, signs[1:]))

def seed(A):
    _, V = np.linalg.eigh([[complex(A[i,j].mid()) for j in range(9)]
                           for i in range(9)])
    v = acb_mat([[acb(float(x.real), float(x.imag))] for x in V[:,0]])
    return v / (adj(v)*v)[0,0].real.sqrt()

def enclosure(A, v, floor=None):
    floor = arb(".38") if floor is None else floor
    rho = (adj(v)*A*v)[0,0].real
    r = norm(A*v-rho*v)
    assert rho+r < floor
    return rho+arb(0,r), 2*r/(floor-rho)

def electric_response(height, strength, groups):
    # strength=None 给电导的一阶导数，其余给精确的有限电导格林函数。
    kernels = {}
    for charge in (0, q[0]-q[1], q[0]-q[2], q[1]-q[2]):
        lap = shell["laplacian"](charge,height)
        edge = acb_mat(19,1)
        edge[0,0], edge[2,0] = 1, lap[2,0]
        green = (lap+J).inv()-J/361 if charge == 0 else lap.inv()
        field = green*edge
        derivative = -field*adj(field)
        if strength is None:
            kernels[charge] = derivative
        else:
            resistance = (adj(edge)*field)[0,0].real
            kernels[charge] = green + strength*derivative/(1+strength*resistance)
    return pub["charge_blocks"](height,F,kernels[0],kernels,groups)[0]

def verify():
    a,b = map(arb, ("1310647.40186339169", "1310647.40186339172"))
    assert acb.zeta_zero(2346321).imag < a < b < acb.zeta_zero(2346322).imag
    assert sum((i,j,d) == (0,2,32) for i,j,d,_ in shell["geo"]["edges"]) == 1
    box = a.union(b)
    M = full_blocks(box,F)
    assert below(M[0],arb(".2496")) == 0
    assert [below(M[k],arb(".38")) for k in (1,2)] == [1,1]

    for h,sign in ((a,1),(b,-1)):
        A = full_blocks(h,F)
        e1,e2 = [enclosure(A[k],seed(A[k]))[0] for k in (1,2)]
        assert sign*(e1-e2) > 0

    mid = full_blocks((a+b)/2,F)
    v = {k: seed(mid[k]) for k in (1,2)}
    ev = {k: enclosure(M[k],v[k]) for k in (1,2)}
    assert all(arb(".22234827") < E < arb(".22234829") for E,_ in ev.values())
    D = electric_response(box,None,[sectors[1]+sectors[2]])
    values = {}
    for k,l,lo,hi in (
        (1,1,"-.00143434","-.00143431"),
        (1,2,".00013627",".00013630"),
        (2,2,"-.00144450","-.00144448"),
    ):
        B = acb_mat([[D[9*(k-1)+i,9*(l-1)+j] for j in range(9)]
                     for i in range(9)])
        x = (adj(v[k])*B*v[l])[0,0]
        error = (ev[k][1]+ev[l][1])*norm(B)
        y = (x.real if k == l else abs(x)) + arb(0,error.upper())
        assert arb(lo) < y < arb(hi)
        values[k,l] = y
        print(k,l,y)

    s = ((values[1,1]-values[2,2])**2 + 4*values[1,2]**2).sqrt()
    assert arb(".0002727") < s < arb(".0002729")
    print(s)

    # 用完整 27 阶矩阵检验实际增加 1% 电导后的两条最低能级。
    all_labels = sum(sectors,[])
    changed = electric_response(box, arb(1)/100, [all_labels])
    center = acb_mat([[changed[i,j].mid() for j in range(27)] for i in range(27)])
    hermitian = (center+adj(center))/2
    radius = norm(changed-hermitian)
    seed_levels = np.linalg.eigvalsh([[complex(hermitian[i,j]) for j in range(27)] for i in range(27)])
    bounds = []
    for index in range(2):
        grid = 2**36
        middle = int(seed_levels[index]*grid)
        lo, hi = arb(middle-2)/grid, arb(middle+2)/grid
        # 中点先厄米化，再用区间惯性定理和 Weyl 扰动界覆盖整个高度盒。
        assert below(hermitian,lo) == index and below(hermitian,hi) == index+1
        bounds.append((lo-radius,hi+radius))
    gap_lower = bounds[1][0]-bounds[0][1]
    gap_upper = bounds[1][1]-bounds[0][0]
    assert arb("2.72e-6") < gap_lower < gap_upper < arb("2.73e-6")
    print("增加百分之一电导后，整个高度盒的第一谱隙界",gap_lower.str(12), gap_upper.str(12))


if __name__ == "__main__":
    verify()
