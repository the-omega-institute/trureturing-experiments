"""双窗交汇对公共站点测度、站数与原壳弧长测度的限制。"""
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq


def verify():
    ctx.prec = 224
    chiral = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    model,geo = chiral["model"],chiral["geo"]
    def project(w):
        return -(115*w[0]-333*w[1]+218*w[2])/218
    def rational(row):
        return tuple(fmpq(int((30*x).unique_fmpz()),30) for x in row)
    rows = [rational(w) for w in model["weyl"]]
    p = [project(w) for w in rows]
    a = [w[1]-w[0] for w in rows]
    r = sum(x for x in a if x>0)/sum(x for x in p if x>0)
    t = fmpq(21,25)
    left = 1-r*t
    weights = [left*pp+t*aa for pp,aa in zip(p,a,strict=True)]
    pf = sum(x for x in weights if x>0)/arb.pi()
    H = rational(model["higgs"])
    h = (left*project(H)+t*(H[1]-H[0]))/(2*arb.pi())
    b = (model["beta"][0]-model["beta"][1])/(2*arb.pi())
    Y,W = 3*(1-arb(".23129"))*arb("127.930")/5,arb(".23129")*arb("127.930")
    target = left*(project((Y,W,0))-1/arb(".1171"))+t*(b*(arb("1e13")/model["mz"]).log()-Y+W)
    def cost(fraction,pole):
        return -pf*fraction.log()-h*pole.log()
    ncrit = ((target+pf*arb(3).log())/(pf+h)).exp()
    assert 108<ncrit<109
    # The convex boundary cost attains its maximum at one of four corners
    # in the logarithms of the aggregate boundary masses.
    def corner_costs(C):
        return [cost(x/(x+y+15*C),y/(x+y+15*C)) for x in (arb(3),3*C) for y in (arb(1),C)]
    cstar = ((target+pf*arb(3).log())/(pf+h)).exp()/15-arb(4)/15
    assert arb("6.9641173899")<cstar<arb("6.9641173900")
    assert all(x<target for x in corner_costs(cstar)[1:])
    assert max(corner_costs(arb("6.9641173899"))) < target
    fixed_pole = ((h*arb(19).log()-target)/pf).exp()
    fixed_fermion = ((pf*(arb(19)/3).log()-target)/h).exp()
    assert fixed_pole < arb(".025573") and fixed_fermion < arb("1.468e-19")

    boundary,pole = set(chiral["boundary_sites"]()),chiral["soft"]["pole"]
    counts = {}
    for i,j,dist,_ in geo["edges"]:
        row = counts.setdefault(dist,[0,0,0])
        row[0] += int(i in boundary)+int(j in boundary)
        row[1] += int(pole in (i,j))
        row[2] += 2
    for reverse in (False,True):
        fsum,total = 0,0
        for d in sorted(counts,reverse=reverse):
            fsum += counts[d][0]
            total += counts[d][2]
            assert 8*fsum>=total
    monotone_pole = ((pf*arb(8).log()-target)/h).exp()
    assert monotone_pole<arb("2.627e-17")
    for power in (-1,0,1):
        totals = [sum(geo["theta"](d)**power*row[j] for d,row in counts.items()) for j in range(3)]
        budget = cost(totals[0]/totals[2],totals[1]/totals[2])
        assert budget < target
        print("按弧长幂分配端点测度，幂与边界投影上限",power,budget.str(12))

    def shell_count(n):
        radius2 = 3*n*n
        count = 0
        for x in range(isqrt(radius2)+1):
            for y in range(isqrt(radius2-x*x)+1):
                z2 = radius2-x*x-y*y
                if isqrt(z2)**2 == z2:
                    count += 1
        return count
    counts_n = [shell_count(n) for n in range(1,76)]
    assert counts_n[16]==19 and max(counts_n[:-1])==100 and counts_n[-1]==148
    print("等测度所需站数的实数阈值、十九站测度对比度阈值",ncrit.str(13),cstar.str(13))
    print("受检的首个通过站数门槛的八分体整数球壳参数和站数",75,counts_n[-1])


if __name__=="__main__":
    verify()
