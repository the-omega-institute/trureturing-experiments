"""共同边相位的三倍荷比较、十六个有序奇异值和中性阈值上限。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpq_poly


def verify():
    ctx.prec = 224
    # Squared denominator from Jensen on the fifteen remaining coordinates.
    # Replace sqrt(2) from above by 14143/10000 and use a rational Bernstein
    # certificate on [1/4,1] for the squared singular-value constant.
    z = fmpq_poly([0,1])
    bottom2 = z**6+(1-z*z)**3/225
    poly = 27**2*bottom2-(3*z*z+3*fmpq(14143,10000)*z)**2
    assert fmpq(14143,10000)**2 > 2
    from math import comb
    stack = [(fmpq(1,4),fmpq(1))]
    while stack:
        left,right = stack.pop()
        local = poly(fmpq_poly([left,right-left]))
        bern = [sum(local[j]*fmpq(comb(i,j),comb(6,j)) for j in range(i+1)) for i in range(7)]
        if min(bern)>0:
            continue
        assert right-left > fmpq(1,100000)
        mid = (left+right)/2
        stack.extend(((left,mid),(mid,right)))

    chiral = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    model, geo = chiral["model"], chiral["geo"]
    R = (geo["theta"](804)/geo["theta"](12))**2
    u = chiral["arc"]["first_arc"]()
    L = (arb("1e13")/model["mz"]).log()
    ref = R*(-2*L).exp()
    pi = arb.pi()
    def project(w):
        return -(115*w[0]-333*w[1]+218*w[2])/218
    rows = [tuple(fmpq(int((30*x).unique_fmpz()),30) for x in row) for row in model["weyl"]]
    p = [project(w) for w in rows]
    a = [w[1]-w[0] for w in rows]
    r = sum(x for x in a if x>0)/sum(x for x in p if x>0)
    residual = {q:aa-r*pp for q,aa,pp in zip(model["charges"],a,p,strict=True)}
    unit = residual[1]
    assert unit>0 and residual == {1:unit,2:unit,3:-unit,4:0,6:-unit}
    c = unit/pi
    g = (14-r*7*project((fmpq(0),2,3)))/(4*pi)
    b = (model["beta"][0]-model["beta"][1])/(2*pi)
    em,weak = arb("127.930"),arb(".23129")
    Y,W = 3*(1-weak)*em/5,weak*em
    base = Y-W+r*(project((Y,W,0))-1/arb(".1189"))-b*L

    eta,Q,cap = arb(3)/4,arb(256)/1000,arb(475)/1000
    coeffs = []
    for i in range(32):
        left,right = arb(i)/32,arb(i+1)/32
        mass = 3*(right-left-(right**3-left**3)/3)/2
        for scale in (1/u,u):
            B = R*(1-left*left)/(4*scale)
            A = B/27**2
            coeffs.append((mass*c/2,(1+eta*eta)*(B-A),eta*A.sqrt()))
    def f(x):
        return sum(w*(p/(x+a)**2).log1p() for w,p,a in coeffs)
    def vlow(left,right):
        return model["sheet"](u*right,R,True)-ref/(8*u*left)
    xmin,tail = arb("1.45e-8"),arb(100)
    pending = [(xmin,tail)]
    count = 0
    while pending:
        left,right = pending.pop()
        common = f(left)-Q*vlow(left,right)
        if common<0 and common+f(3*left/19)<cap:
            count += 1
        else:
            assert right-left>left*arb("1e-15")
            mid = (left+right)/2
            pending.extend(((left,mid),(mid,right)))
    tail_factor = sum(w*p for w,p,_ in coeffs)
    assert R/(4*u*tail)<1 and arb(3)/128-ref/(8*R)>arb(1)/64
    assert tail_factor/tail < Q*R/(64*u)
    assert tail_factor*(arb(19)/3)**2/tail**2 < cap
    ceiling = (base+cap)/(g-Q)
    assert g>Q and ceiling<arb("6.50")
    print("三倍荷的共同有序奇异值倍率上界",27)
    print("连续区间段数、双窗中性阈值上限",count,ceiling.str(12))


if __name__ == "__main__":
    verify()
