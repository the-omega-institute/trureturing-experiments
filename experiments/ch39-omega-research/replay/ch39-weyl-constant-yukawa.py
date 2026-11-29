"""在指定有限常数汤川桥下直接认证完整左右手算子的横截零点。"""

import csv
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx


replay = Path(__file__).resolve().parent
kernel = run_path(str(replay/"ch39-weyl-full-clock-endpoint.py"))
eye, kron = kernel["eye"], kernel["kron"]


def square_root(mat, derivatives):
    def lifted(upper, identity):
        return acb_mat([[upper[i,j-4] if i<4<=j else int(identity and i-4==j)
                         for j in range(8)] for i in range(8)])
    g, dg = kernel["matrix_sign"](lifted(mat,True), [lifted(x,False) for x in derivatives], arb(1),8)
    return kernel["submatrix"](g,0,4), [kernel["submatrix"](x,0,4) for x in dg]


def free_adjoint_inverse(point, axes, onsite=False):
    k = [*point,-sum(point)]
    sine, cosine = zip(*[(2*arb.pi()*x).sin_cos() for x in k])
    rows = [(arb(x)/2, arb(y)/2, arb(z)/2, (-1 if i<4 else 4)/(2*arb(5).sqrt()))
            for i,(x,y,z) in enumerate(((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1),(0,0,0)))]
    def vector(values):
        return [sum(v*row[j] for row,v in zip(rows,values)) for j in range(4)]
    def block(v):
        x,y,z,s = v
        return acb_mat([[acb(s,z),acb(y,x)],[acb(-y,x),acb(s,-z)]])
    v = vector(sine)
    kinetic = sum(x*x for x in v)
    w = 5-arb(139)/40-sum(cosine)
    r = (w*w+kinetic).sqrt()
    # (A_free†)⁻¹ = i upper(v) sqrt((1-w/r)/2) r / |v|².
    p = (1-w/r)/2
    assert p > 0 and kinetic > 0
    scale = 1/(2*(r+w)) if onsite else r*p.sqrt()/kinetic
    upper = block(v)
    inverse = kron(acb(0,1)*scale*upper, eye(2))
    derivatives = []
    for axis in axes:
        dk = [2*arb.pi()*(int(i==axis)-int(i==4)) for i in range(5)]
        dv = vector([a*b for a,b in zip(dk,cosine)])
        dw = sum(a*b for a,b in zip(dk,sine))
        de = 2*sum(a*b for a,b in zip(dv,v))
        dr = (w*dw+de/2)/r
        dp = -(dw/r-w*dr/(r*r))/2
        ds = -scale*(dr+dw)/(r+w) if onsite else scale*(dr/r+dp/(2*p)-de/kinetic)
        derivatives.append(kron(acb(0,1)*(ds*upper+scale*block(dv)),eye(2)))
    return inverse, derivatives


def evaluate(point, matrices, axes, mass, onsite=False):
    p, block, dp, db = kernel["evaluate"](point,matrices,axes,5,lower_derivatives=True)
    root, dr = (p,dp) if onsite else square_root(p,dp)
    right, dy = free_adjoint_inverse(point,axes,onsite)
    schur = block+mass*mass*right*root
    deriv = [b+mass*mass*(y*root+right*r) for b,y,r in zip(db,dy,dr)]
    det = schur.det()
    jac = [kernel["determinant_derivative"](schur,d) for d in deriv]
    return arb_mat([[det.real],[det.imag]]), arb_mat([[x.real for x in jac],[x.imag for x in jac]])


def verify_dataset(filename, counts, onsite):
    with (replay/filename).open() as source:
        rows = list(csv.DictReader(source))
    cases = {(int(r["zero"]),int(r["reciprocal"])) for r in rows}
    assert len(rows) == len(cases) == sum(counts.values())
    assert all(35 <= i <= 58 for i,_ in cases)
    assert {d:sum(den == d for _,den in cases) for d in counts} == counts
    rates, shifts = [], []
    for row in rows:
        index = int(row["zero"])
        mass = arb(1)/int(row["reciprocal"])
        axes = tuple(int(row[k]) for k in ("axis1","axis2"))
        point = [arb(row[f"k{i}"]) for i in range(1,5)]
        matrices = kernel["transport"](index)
        value,jac = evaluate(point,matrices,axes,mass,onsite)
        inverse = arb_mat([[x.mid() for x in r] for r in jac.inv().tolist()])
        radius = arb("1e-27")
        box = [x+arb(0,radius.upper()) if i in axes else x for i,x in enumerate(point)]
        _, dj = evaluate(box,matrices,axes,mass,onsite)
        rate = kernel["norm"](arb_mat([[1,0],[0,1]])-inverse*dj)
        shift = kernel["norm"](inverse*value)
        assert rate < 1 and shift+radius*rate < radius
        rates.append(rate)
        shifts.append(shift)
    assert max(rates) < arb("0.20") and max(shifts) < arb("1e-40")
    print("站点常数桥" if onsite else "手征标架常数桥","横截证书数",len(rows),"最坏收缩率与中心校正",
          max(rates).str(7),max(shifts).str(7))


def verify():
    ctx.prec = 288
    verify_dataset("ch39-weyl-constant-yukawa.csv", {16:24,8:23,4:21,2:12}, False)
    verify_dataset("ch39-weyl-onsite-yukawa.csv", {16:24,8:23,4:21,2:14,1:6}, True)


if __name__ == "__main__":
    verify()
