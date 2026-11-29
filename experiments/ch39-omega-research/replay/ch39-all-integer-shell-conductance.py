"""任意正整数对角壳参数上的中等电导全族排除。"""
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz, fmpz_mat


def verify():
    ctx.prec = 224
    directory = Path(__file__).parent
    native = run_path(str(directory/"ch39-enlarged-shell-angular-window.py"))
    local = run_path(str(directory/"ch39-nineteen-lattice-shells.py"))["odd_local_factor"]
    chiral = run_path(str(directory/"ch39-three-ray-chiral-boundary.py"))
    model,geo = chiral["model"],chiral["geo"]
    u = chiral["arc"]["first_arc"]()
    R0 = (geo["theta"](804)/geo["theta"](12))**2
    def P(row):
        return -(115*row[0]-333*row[1]+218*row[2])/arb(218)
    p = sum(P(w) for w in model["weyl"] if P(w)>0)/arb.pi()
    h = P(model["higgs"])/(2*arb.pi())
    Y,W = 3*(1-arb(".23129"))*arb("127.930")/5,arb(".23129")*arb("127.930")
    baseline = P((Y,W,0))
    exceptions = []
    maxima = []
    for n in range(3,327,2):
        size = prod(local(int(prime),int(power)) for prime,power in fmpz(n).factor())
        assert size>=n
        if size>=327:
            continue
        sites = native["points"](n)
        assert len(sites)==size
        R,data = native["angle_ratio"](n,sites)
        if n==17:
            assert data==(12,804,135) and R.overlaps(R0)
            continue
        if R>R0:
            continue
        assert R<R0
        exceptions.append(n)
        core = fmpz_mat(size,size)
        for (i,a),(j,b) in combinations(enumerate(sites),2):
            d = sum((x-y)**2 for x,y in zip(a,b,strict=True))
            if 289*d<=804*n*n:
                core[i,i] += 1
                core[j,j] += 1
                core[i,j] -= 1
                core[j,i] -= 1
        eigen = []
        for z,count in core.charpoly().complex_roots():
            if z!=0:
                assert z.real>0 and z.imag.contains(0)
                eigen.extend([z.real.lower()]*count)
        eigen.sort()
        assert len(eigen)==size-1
        # One boundary-overlap estimate and interlacing for the rest.
        f = [3*eigen[0]/size,*eigen[:size-4]]
        s = [eigen[0]/size,*eigen[:size-2]]
        def strong_bound(k):
            F = sum(model["sheet"]((k*x)**2/u,R,False) for x in f)
            H = sum(model["scalar"]((k*x)**2/u,R) for x in s)
            inverse = baseline-p*F-h*H
            assert inverse>0
            return 1/inverse
        upper = strong_bound(arb(1)/4)
        assert upper<arb(".10532") and strong_bound(arb(1))<arb(".07787")
        maxima.append(upper.upper())
        print(n,size,"在每边至少四分之一时的强耦合上限",upper.str(10))
    assert exceptions==[3,5,7,9,11,13,19,23,41]
    print("九个低角比奇数参数的共同强耦合上限",max(maxima).str(12))


if __name__=="__main__":
    verify()
