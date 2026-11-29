"""完整整数壳在共同正电导倍率下的有限一圈双窗排除。"""
from functools import lru_cache
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpz, fmpz_mat

directory = Path(__file__).parent
contrast = fmpq(41,40)


def coefficients(model):
    def project(w):
        return -(115*w[0]-333*w[1]+218*w[2])/218

    def rational(row):
        return tuple(fmpq(int((30*x).unique_fmpz()), 30) for x in row)

    rows = [rational(w) for w in model["weyl"]]
    strong = [project(w) for w in rows]
    weak = [w[1]-w[0] for w in rows]
    t = fmpq(21, 25)
    left = 1-t*sum(x for x in weak if x>0)/sum(x for x in strong if x>0)
    weights = [left*x+t*y for x,y in zip(strong, weak, strict=True)]
    assert left>0 and sum(weights)==0
    assert [q for q,x in zip(model["charges"],weights,strict=True) if x>0]==[1,3]
    pf = sum(x for x in weights if x>0)/arb.pi()
    H = rational(model["higgs"])
    h = (left*project(H)+t*(H[1]-H[0]))/(2*arb.pi())
    v = (left*7*project((fmpq(0),2,3))+t*14)/(4*arb.pi())
    Y,W = 3*(1-arb(".23129"))*arb("127.930")/5, arb(".23129")*arb("127.930")
    b = (model["beta"][0]-model["beta"][1])/(2*arb.pi())
    required = left*(project((Y,W,0))-1/arb(".1171"))+t*(b*(arb("1e13")/model["mz"]).log()-Y+W)
    assert pf>0 and h>0 and v>0 and required>arb("1.48655")
    return pf,h,v,required


def large_shell(u, eps, pf, h, v, required):
    N = arb(327)
    k0 = arb("3.7974166")
    theta = (1-arb(804)/1734).acos()
    assert 1/arb(3).sqrt()>theta.cos() and 3*theta**2/8<arb(".4")
    w = pf+h
    mean = (8-arb(11)/3+arb(3)/5)/7
    assert (mean-arb(74)/105).contains(0)
    K = 4*u**2*contrast**2/(5*k0)
    g = w*K*36*N/(2*(N-17)**2)
    for upper in (arb(1)/10, arb(1)):
        d = v*(1-1/N)*mean*((1+upper).log()/upper-eps)/2-g
        peak = 3*w/d-1/K
        if upper<1:
            assert d>0 and peak>0
            y = peak
        else:
            y = N/10
            assert d>0 and peak<y
        score = 3*w*(1+K*y).log()-d*y
        assert score<(arb("1.47670") if upper<1 else arb("-1.0672"))<required
        print("角变量分段上端与联合投影上界",upper.str(6),score.str(12))

    c = arb(".4")*u*contrast**2/(5*k0**2)
    assert (1+c*N**2).log()>2
    per_site = 3*w*(1+c*N**2).log()/N+w*(1+36*c*(N/(N-17))**2).log()/2
    vector = v*(1-1/N)*mean*(2/(1+eps)).log()/2
    assert per_site<arb(".13172") and vector>arb(".22990")
    print("大角变量时每站正贡献上界、矢量贡献下界",per_site.str(12),vector.str(12))


def small_shell(m, sites, R, model, u, eps, pf, h, v, required):
    N = len(sites)
    core = fmpz_mat(N,N)
    for (i,a),(j,b) in combinations(enumerate(sites),2):
        if 289*sum((x-y)**2 for x,y in zip(a,b,strict=True))<=804*m*m:
            core[i,i] += 1
            core[j,j] += 1
            core[i,j] -= 1
            core[j,i] -= 1
    eig = []
    for z,count in core.charpoly().complex_roots():
        if z!=0:
            assert z.imag.contains(0) and z.real>0
            eig.extend([z.real]*count)
    eig.sort()
    assert len(eig)==N-1
    fermion = [3*eig[0]/N,*eig[:N-4]]
    scalar = [eig[0]/N,*eig[:N-2]]
    if m==7:
        # Exact principal spectra over the 35 triples and 7 singletons.
        def common_lower(boundary_count):
            all_spectra = []
            for keep in combinations(range(N),N-boundary_count):
                minor = fmpz_mat([[core[i,j] for j in keep] for i in keep])
                values = []
                for z,count in minor.charpoly().complex_roots():
                    assert z.imag.contains(0) and z.real>0
                    values.extend([z.real.lower()]*count)
                all_spectra.append(sorted(values))
            return [min(column) for column in zip(*all_spectra,strict=True)]
        fermion = common_lower(3)
        scalar = common_lower(1)
    moments = sorted(int(core[i,i])*(int(core[i,i])+1) for i in range(N))
    mean_square = arb(sum(moments[3:]))/(N-3)
    Lmax = (arb("1e17")/model["mz"]).log()
    sheet = model["sheet"]

    def finite(mass, vector):
        return sheet(mass,R,vector)-sheet(mass,eps*R,vector)

    @lru_cache(maxsize=None)
    def positive(exponent):
        k = arb(2)**exponent
        F = sum(sheet((k*x)**2/u,R,False) for x in fermion)
        H = sum(model["scalar"]((k*x)**2/u,R) for x in scalar)
        return pf*min((N-3)*Lmax,F)+h*min((N-1)*Lmax,H)

    @lru_cache(maxsize=None)
    def deductions(exponent):
        k = contrast*arb(2)**exponent
        neutral = sum(finite(u*k*x,True) for x in eig)
        even = (N-3)*finite(u*k*k*mean_square,False)
        return v*neutral+pf*even

    first = fmpq(-60)
    cap = (pf*(N-3)+h*(N-1))*Lmax
    assert cap-deductions(first)<required
    # The independent small-shell strong projection covers all k >= 1/4.
    pending = [(first,fmpq(-2))]
    boxes = 0
    high = cap-deductions(first)
    while pending:
        lo,hi = pending.pop()
        bound = positive(lo)-deductions(hi)
        if bound<required:
            high = max(high,bound.upper())
            boxes += 1
        else:
            assert hi-lo>fmpq(1,2**20)
            mid = (lo+hi)/2
            pending.extend(((lo,mid),(mid,hi)))
    print("小壳奇参数、站数、覆盖子段数、投影上界",m,N,boxes,high.str(12))


def verify():
    ctx.prec = 320
    chiral = run_path(str(directory/"ch39-three-ray-chiral-boundary.py"))
    model = chiral["model"]
    u = chiral["arc"]["first_arc"]()
    eps = (model["mz"]/arb("1e13"))**2
    coefs = coefficients(model)
    large_shell(u, eps, *coefs)

    local = run_path(str(directory/"ch39-nineteen-lattice-shells.py"))["odd_local_factor"]
    geo = run_path(str(directory/"ch39-enlarged-shell-angular-window.py"))
    R0 = (chiral["geo"]["theta"](804)/chiral["geo"]["theta"](12))**2
    counts = [0,0,0]
    exceptions = []
    for m in range(3,327,2):
        N = prod(local(int(p),int(j)) for p,j in fmpz(m).factor())
        assert N>=m
        if N>=327:
            continue
        sites = geo["points"](m)
        assert len(sites)==N
        R,data = geo["angle_ratio"](m,sites)
        if m==17:
            assert data==(12,804,135) and R.overlaps(R0)
        if N<=108 and (m==17 or R>R0):
            counts[0] += 1
        elif N<=300 and R>=490:
            counts[1] += 1
        elif N<=385 and R>=1400:
            counts[2] += 1
        else:
            exceptions.append(m)
            small_shell(m, sites, R, model, u, eps, *coefs)
    assert counts==[35,78,13]
    assert exceptions==[3,5,7,9,11,13,19,23,41]
    print("适用三项已有全电导证书的小壳计数",counts)


if __name__=="__main__":
    verify()
