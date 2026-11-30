"""在十三格的全部动量纤维验证两种非共线极小联络的无质量重叠算子最小奇异值。"""
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
homotopy = run_path(str(ROOT/"ch39-selected-overlap-mass-homotopy.py"))
native = homotopy["source"]
kernel = run_path(str(ROOT/"ch39-weyl-full-clock-endpoint.py"))
ground = run_path(str(ROOT/"ch39-thirteen-regge-ground-clock-control.py"))
eye, adj, kron = [kernel[k] for k in ("eye","adj","kron")]
N = 13


def shifted_tables(a,b):
    phases = [a,b,-a,-b,arb(0)]
    return [[[(2*arb.pi()*k/N+color*offset).sin_cos() for k in range(N)]
             for offset in phases] for color in (-1,1)]


def fiber_floor(k, tables, cost):
    ids = (*k, -sum(k)%N)
    gaps, singular = [], []
    for color in tables:
        phases = [row[j] for row,j in zip(color,ids)]
        w = arb(61)/40-sum(c for _,c in phases)
        mean = sum(s for s,_ in phases)/5
        g = (w*w+sum((s-mean)*(s-mean) for s,_ in phases)).sqrt()
        assert g.is_finite() and g > cost
        gaps.append(g.lower())
        singular.append((2+2*w/g).nonnegative_part().sqrt().lower())
        assert singular[-1].is_finite()
    return (min(singular)-cost/(min(gaps)-cost)).lower()


def noncommuting_terms(height):
    words, _ = ground["links"](height)
    ident = eye(2)
    sx = acb_mat([[0,1],[1,0]])
    sy = acb_mat([[0,-1j],[1j,0]])
    sz = acb_mat([[1,0],[0,-1]])
    free, hops = kernel["transport"](None)
    quaternion = acb_mat([[0,1],[-1,0]])
    conjugator = kron(kron(eye(2),quaternion),quaternion)
    lifted = []
    for hop,(c,(x,y,z)) in zip(hops,words):
        link = c*ident+acb(0,1)*(x*sx+y*sy+z*sz)
        full = hop*kron(eye(4),link)
        difference = conjugator*full.conjugate()*adj(conjugator)-full
        assert all(z.contains(0) and abs(z)<arb("1e-24") for row in difference.tolist() for z in row)
        lifted.append([(acb(0,2*arb.pi()*k/N).exp())*full for k in range(N)])
    return free,lifted


def at_fiber(k, terms):
    h, lifted = terms
    for row,j in zip(lifted,(*k,-sum(k)%N)):
        hopping = row[j]
        h = h+hopping+adj(hopping)
    sign, _ = kernel["matrix_sign"](h,[],arb(11).sqrt(),8)
    up = 2*(eye(4)+kernel["submatrix"](sign,0,0))
    down = 2*(eye(4)-kernel["submatrix"](sign,4,4))
    return (up,down)


def positive(mat, bound):
    test = mat-eye(mat.nrows())*bound**2
    # 厄米矩阵的正定性由全部顺序主子式严格为正判定。
    signs = []
    for length in range(1,mat.nrows()+1):
        minor = acb_mat([[test[i,j] for j in range(length)] for i in range(length)]).det()
        assert minor.imag.contains(0) and not minor.real.contains(0)
        signs.append(minor.real > 0)
    return all(signs)


def bracket(blocks):
    # 浮点只给出这两个待证端点，最终证书核验两侧的严格矩阵惯性。
    def estimate(block):
        data = np.array([[complex(z) for z in row] for row in block.tolist()])
        return float(np.sqrt(max(0,np.linalg.eigvalsh(data)[0])))
    center = arb(str(min(estimate(block) for block in blocks)))
    lo,hi = center-arb("1e-10"),center+arb("1e-10")
    assert lo > 0 and all(positive(block,lo) for block in blocks)
    assert not all(positive(block,hi) for block in blocks)
    return lo,hi


def verify():
    ctx.prec = 224
    cases = ((6342,True,(2,0,11,0),".00170516322",".00170516344"),
             (1870,False,(0,1,0,12),".00339144978",".00339145000"))
    for index,actual,mode,lower,upper in cases:
        height = acb.zeta_zero(index).imag if actual else homotopy["smooth"](index)
        a,b = [height*native[key] for key in ("a","b")]
        x,y = abs(a.sin()),abs(b.sin())
        c = (arb(8741547)/12563572).sqrt()
        cost = (4*min(x,y)*((1-c)/2).sqrt()+2*x*y*(1-c*c).sqrt()).upper()
        tables = shifted_tables(a,b)
        target = arb(".02")
        unresolved = []
        for k in product(range(N),repeat=4):
            if fiber_floor(k,tables,cost) < target:
                unresolved.append(k)
        terms = noncommuting_terms(height)
        records = [(k,bracket(at_fiber(k,terms))) for k in unresolved]
        ceiling = min(hi for _,(_,hi) in records)
        bottom = [(k,lo,hi) for k,(lo,hi) in records if not lo>ceiling]
        pair = {mode, tuple(-j % N for j in mode)}
        assert len(unresolved) == 2 and {k for k,_,_ in bottom} == pair and ceiling < target
        assert all(arb(lower)<lo<hi<arb(upper) for _,lo,hi in bottom)
        print(index,"细核数",len(unresolved),"极小动量及包围",
              [(k,lo.str(14),hi.str(14)) for k,lo,hi in bottom],flush=True)


if __name__ == "__main__":
    verify()
