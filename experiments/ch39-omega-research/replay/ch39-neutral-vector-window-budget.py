"""任意非负电导与物质相位的中性矢量暴露量上限和分组割约束。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpq_mat


def verify():
    ctx.prec = 224
    chiral = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    model, geo = chiral["model"], chiral["geo"]
    u = chiral["arc"]["first_arc"]()
    R = (geo["theta"](804)/geo["theta"](12))**2
    Lmin,Lmax = [(arb(value)/model["mz"]).log() for value in ("1e13","1e17")]
    ref = R*(-2*Lmin).exp()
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
    h = model["higgs"]
    assert (h[1]-h[0])-r*project(h) < 0
    g = (14-r*7*project((fmpq(0),2,3)))/(4*pi)
    b = (model["beta"][0]-model["beta"][1])/(2*pi)
    em, weak = arb("127.930"), arb(".23129")
    Y,W = 3*(1-weak)*em/5, weak*em
    base = Y-W+r*(project((Y,W,0))-1/arb(".1189"))-b*Lmin

    eta = arb(1)/100
    quantum = arb(553)/1000
    cap = arb(1)/4
    xmin,tail = arb("1e-18"),arb(100)
    factor = 1+eta**2
    def vlow(left,right):
        return model["sheet"](u*right,R,True)-ref/(8*u*left)
    def f(x):
        return c*sum(model["sheet"](scale*x*x/factor,R,False) for scale in (1/u,u))

    # With the shifted positive heat mixture, even its zero eigenvalue is finite.
    each = Lmax+(1+1/eta**2).log()/2
    assert 4*c*each-quantum*vlow(xmin,xmin) < 0
    pending = [(xmin,tail)]
    count = 0
    while pending:
        left,right = pending.pop()
        common = f(left)-quantum*vlow(left,right)
        if common<0 and common+f(3*left/19)<cap:
            count += 1
        else:
            assert right-left > left*arb("1e-20")
            mid = (left+right)/2
            pending.extend(((left,mid),(mid,right)))
    # For x >= 100 the vector kernel is > R/(64*u*x).
    assert R/(4*u*tail)<1 and arb(3)/128-ref/(8*R)>arb(1)/64
    tail_factor = c*R*factor*(u+1/u)/8
    assert tail_factor/tail < quantum*R/(64*u)
    assert tail_factor*(arb(19)/3)**2/tail**2 < cap
    ceiling = (base+cap)/(g-quantum)
    assert g>quantum and ceiling<arb("9.69")
    assert vlow(arb("1.45e-8"),arb("1.45e-8")) > ceiling
    print("连续子区间数、中性矢量暴露量上限",count,ceiling.str(12))

    # Compression to vectors constant on each of the four groups, in their
    # unnormalized indicator basis. The Gram matrix is the diagonal of sizes.
    sets = ((0,2,9),(1,3,15),(4,5,16))
    group = {i:k for k,part in enumerate(sets,1) for i in part}
    sizes = [10,3,3,3]
    quotient = fmpq_mat(4,4)
    for i,j,_,_ in geo["edges"]:
        a,bg = group.get(i,0),group.get(j,0)
        if a != bg:
            quotient[a,a] += fmpq(1,sizes[a])
            quotient[a,bg] -= fmpq(1,sizes[a])
            quotient[bg,bg] += fmpq(1,sizes[bg])
            quotient[bg,a] -= fmpq(1,sizes[bg])
    roots = []
    for x,n in quotient.charpoly().complex_roots():
        if x != 0:
            assert x.imag.contains(0) and x.real>0
            roots.extend([x.real]*n)
    assert len(roots)==3
    def cut_total(k):
        return sum(vlow(k*x,k*x) for x in roots)
    lo,hi = arb("1e-5"),arb("1e-1")
    assert cut_total(lo)>ceiling>cut_total(hi)
    for _ in range(35):
        mid = (lo+hi)/2
        score = cut_total(mid)
        if score>ceiling:
            lo=mid
        else:
            assert score<ceiling
            hi=mid
    assert lo > arb(".00049215189")
    print("四组之间某条电导的必要下界所用端点",lo.str(13),hi.str(13))


if __name__ == "__main__":
    verify()
