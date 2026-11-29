"""十九站三射线手征重谱入双窗所需的五荷有限阈值响应极差。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq


def verify():
    ctx.prec = 224
    chiral = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    model, geo = chiral["model"], chiral["geo"]
    fermion = lambda m, R: model["sheet"](m, R, False)
    vector = lambda m, R: model["sheet"](m, R, True)
    scalar = model["scalar"]
    u = chiral["arc"]["first_arc"]()
    R = (geo["theta"](804)/geo["theta"](12))**2
    L = (arb("1e13")/model["mz"]).log()
    ref = R*(-2*L).exp()
    threshold = arb(667)/100
    # The model's group indices have common denominator 30.
    def rational_row(row):
        return tuple(fmpq(int((30*x).unique_fmpz()), 30) for x in row)

    def project(row):
        return -(115*row[0]-333*row[1]+218*row[2])/218

    pi = arb.pi()
    rows = [rational_row(w) for w in model["weyl"]]
    p = [project(w) for w in rows]
    a = [w[1]-w[0] for w in rows]
    assert sum(p) == sum(a) == 0
    assert [q for q,x in zip(model["charges"], p, strict=True) if x>0] == [1,3]
    assert all((x>0) == (y>0) for x,y in zip(p,a,strict=True))
    pf = sum(x for x in p if x>0)/pi
    r = sum(x for x in a if x>0)/sum(x for x in p if x>0)
    residual = [y-r*x for x,y in zip(p,a,strict=True)]
    assert sum(residual) == 0
    higgs = rational_row(model["higgs"])
    ph, ah = project(higgs)/(2*pi), (higgs[1]-higgs[0])/(2*pi)
    pv, av = 7*project((fmpq(0),2,3))/(4*pi), 14/(4*pi)
    g = av-r*pv
    b = (model["beta"][0]-model["beta"][1])/(2*pi)
    em, weak = arb("127.930"), arb(".23129")
    y, w = 3*(1-weak)*em/5, weak*em
    D, P0 = y-w, project((y,w,0))
    Amin, Amax = (P0-1/arb(alpha) for alpha in (".1171",".1189"))
    assert g > 0 and ah-r*ph < 0 and Amin > 0

    # A zero-sum linear form is at most its positive mass times the range.
    residual_mass = sum(c for c in residual if c>0)/pi
    vmax = (D+r*Amax-b*L+residual_mass*threshold)/g
    xmin = arb(1)/100000
    def vector_lower(left, right):
        return vector(u*right,R)-ref/(8*u*left)
    assert vector_lower(xmin,xmin) > vmax > 0

    t = fmpq(51,100)
    mixed = [x+t*z for x,z in zip(p,residual,strict=True)]
    assert sum(mixed) == 0
    assert sum(x for x in mixed if x>0) == sum(x for x in p if x>0)
    assert 1-t*r > 0
    h, v = ph+t*(ah-r*ph), pv+t*g
    assert h > 0 and v > 0
    required = (1-t*r)*Amin+t*(b*L-D)
    cap = arb(465)/1000
    assert (required-cap)/pf > threshold

    def d(x):
        return fermion(x*x/u,R)-fermion(u*x*x,R)

    def s(x):
        return scalar(x*x/u,R)

    root_fraction = (arb(3)/19).sqrt()
    # After interlacing, one unmatched mode from each cut remains.
    # For the fermion it is bounded using the compression of the square,
    # and for the Higgs using the unmagnetized Dirichlet principal block.
    def bounds(left,right):
        common = pf*d(left)+h*s(left)-v*vector_lower(left,right)
        extra = pf*d(left*root_fraction)+h*s(left/19)
        return common, common+extra

    tail = arb(100)
    pending = [(xmin,tail)]
    leaves = 0
    while pending:
        left,right = pending.pop()
        common, first = bounds(left,right)
        if common < 0 and first < cap:
            leaves += 1
        else:
            assert right-left > arb("1e-9")
            mid = (left+right)/2
            pending.extend(((left,mid),(mid,right)))

    # At x >= 100 the normalized vector angular mass on [0,1/2] is
    # 31/56. Use log(1+z) >= z/2 there, including the reference subtraction.
    assert R/(4*u*tail) < 1 and fmpq(31,56) > fmpq(1,2)
    assert arb(3)/128-ref/(8*R) > arb(1)/64
    assert (pf+h)*8*u*u/tail < v
    extra_tail = R*u/(8*tail**2)*(pf*19/3+h*19**2)
    assert extra_tail < cap
    print("假设五荷响应极差至多 6.67 时，中性矢量总暴露量上界",vmax.str(12))
    print("中性小本征值单项下界、紧区间子段数",vector_lower(xmin,xmin).str(12),leaves)
    print("双窗混合投影下界、无磁部分上界、归一化残差下界",
          required.str(12),cap.str(6),((required-cap)/pf).str(12))


if __name__ == "__main__":
    verify()
