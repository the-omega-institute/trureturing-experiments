"""以一个 Grassmann 配分函数联合制备高度与色型，比较两种颜色置换计数。"""
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly, ctx

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def stabilizer_weight(row,coefficients):
    """对极大环面、二重或三重本征值的连续稳定子取 Haar 平均。"""
    x,y,z = row
    if x!=y and y!=z:
        return sum(a*b*c for a,b,c in zip(coefficients[x],coefficients[y],coefficients[z],strict=True))
    if x!=z:
        repeated,solo = (x,z) if x==y else (y,x)
        v = [arb(0)]+coefficients[repeated]+[arb(0)]
        return sum((v[i+1]**2-v[i]*v[i+2])*a for i,a in enumerate(coefficients[solo]))
    v = [arb(0)]*2+coefficients[0]+[arb(0)]*2
    total = arb(0)
    for i in range(2,len(v)-2):
        d,b,a,c,e = v[i-2:i+3]
        total += a**3-2*a*b*c+b*b*e+c*c*d-a*d*e
    return total


def verify():
    ctx.prec = 192
    cap = 64
    rows = [(x,y,-x-y) for x in range(-cap,1) for y in range(x,cap+1) if y<=-x-y<=cap]
    norms = [sum(k*k for k in r) for r in rows]
    orbits = [{1:1,2:3,3:6}[len(set(r))] for r in rows]
    degree = Counter(i for u,v,_,_ in shell["geo"]["edges"] for i in (u,v))
    keep = sorted(set(range(19))-set(shell["boundary_sites"]()))
    gap = (arb(3267)/3268).sqrt()/817
    weights = [arb(gap if i==shell["soft"]["pole"] else 18-degree[i]).sqrt() for i in keep]
    eye = acb_mat([[int(i==j) for j in keep] for i in keep])
    reference = 1470
    raw,projected,continuous,tail = [],[],[],[]
    first = cap+1
    ratio_bound = (arb(first+1)/first)**4*(-arb(".03")*(2*first+1)).exp()
    assert ratio_bound<arb(1)/2
    for z in acb.zeta_zeros(1,36):
        scores,minus,cycles = [],[],[]
        particles,conjugates = [],[]
        for q in range(cap+5):
            lap = shell["laplacian"](q,z.imag)
            d = acb_mat([[w*lap[i,k] for k in range(19)] for i,w in zip(keep,weights,strict=True)])
            squared = d*d.conjugate().transpose()
            gram = eye+squared
            det = gram.det()
            assert det.imag.contains(0) and det.real>0
            scores.append(det.real.log())
            coeff = (-squared).charpoly().coeffs()
            assert len(coeff)==17 and all(c.imag.contains(0) and c.real>0 for c in coeff)
            normalized = [c.real/det.real for c in coeff]
            particles.append(arb_poly(normalized[::-1]))
            conjugates.append(arb_poly(normalized))
            signed = (eye-squared).det()
            assert signed.imag.contains(0)
            minus.append(signed.real/det.real)
            if q in (1,4,2):
                cyclic = (eye+squared*squared*squared).det()
                assert cyclic.imag.contains(0) and cyclic.real>0
                cycles.append((q,cyclic.real/det.real**3))
            if q==0:
                ceiling = 15*sum(gram[i,i].real.log() for i in range(16))
        loss = 2*(2*first+1)**2*3*first**2*(ceiling-reference-arb(".03")*first**2).exp()
        assert loss<arb("1e-34")
        tail.append(loss)
        single = {k:2*scores[abs(1+k)]+scores[abs(4+k)]+scores[abs(2-k)] for k in range(-cap,cap+1)}
        values = [(sum(single[k] for k in r)+2*scores[3]+scores[6]-reference).exp() for r in rows]
        raw.append(values)
        cycle_ratio = dict(cycles)
        quarks = ((1,1),(1,1),(-4,-1),(2,-1))
        projected_row = []
        for r,value in zip(rows,values,strict=True):
            x,y,z = r
            factor = arb(1)
            if x==z:
                transposition = minus[1]**4*minus[4]**2*minus[2]**2
                cycle = cycle_ratio[1]**2*cycle_ratio[4]*cycle_ratio[2]
                factor = (1+3*transposition+2*cycle)/6
            elif x==y or y==z:
                repeated,singleton = (x,z) if x==y else (y,x)
                transposition = arb(1)
                for charge,sign in quarks:
                    transposition *= minus[abs(charge+sign*repeated)]*minus[abs(charge+sign*singleton)]
                factor = (1+transposition)/2
            assert factor>0
            projected_row.append(value*factor)
        projected.append(projected_row)
        coefficients = {k:(particles[abs(1+k)]**2*conjugates[abs(4+k)]*conjugates[abs(2-k)]).coeffs()
                        for k in range(-cap,cap+1)}
        singlets = [stabilizer_weight(r,coefficients) for r in rows]
        assert all(0<s<1 for s in singlets)
        continuous.append([value*s for value,s in zip(values,singlets,strict=True)])

    edges = {(i,j):(d,u) for i,j,d,u in shell["geo"]["edges"]}
    faces = []
    for i,j,k in combinations(range(19),3):
        pairs = (i,j),(j,k),(i,k)
        if any(pair not in edges for pair in pairs):
            continue
        ds,units = zip(*(edges[p] for p in pairs))
        if any((ds[0]==q)+(ds[1]==q)-(ds[2]==q) for q in (724,804)):
            continue
        z = units[0]*units[1]*units[2].conjugate()
        faces.append([(z**q).real for q in range(cap+1)])
    assert len(faces)==433
    settings = (("每轨一次",raw,[1]*len(rows),".02240537538",".02240537540",".36178471",".36178474",(2,)),
                ("逐排列",raw,orbits,".02590220864",".02590220866",".36324548",".36324552",tuple(range(1,37))),
                ("费米空间群平均",projected,[1]*len(rows),".02585477033",".02585477036",
                 ".36327068",".36327073",tuple(j for j in range(1,37) if j!=27)),
                ("连续颜色稳定子",continuous,[1]*len(rows),".02437999218",".02437999220",
                 ".36419220",".36419225",None))
    for rule,data,mult,lo,hi,pmin,pmax,negative in settings:
        left,right = arb(lo),arb(hi)
        assert left>arb(".02")
        def factors(t):
            boltzmann = {n:(-t*n).exp() for n in set(norms)}
            return [m*boltzmann[n] for m,n in zip(mult,norms,strict=True)]
        # 截掉的范数均超过 30，因此在两端的一阶矩差只增加。
        for t,sign in ((left,1),(right,-1)):
            f = [(n-30)*w for n,w in zip(norms,factors(t),strict=True)]
            moment = sum(sum(x*y for x,y in zip(s,f,strict=True)) for s in data)
            assert moment>0 if sign==1 else moment+sum(tail)<0
        f = factors(left.union(right))
        mass = []
        patterns = [[] for _ in faces]
        for j,(scores,error) in enumerate(zip(data,tail,strict=True),1):
            probabilities = [x*y for x,y in zip(scores,f,strict=True)]
            mass.append(sum(probabilities)+arb(0,error.upper()))
            bins = [arb(0) for _ in range(cap+1)]
            for r,p in zip(rows,probabilities,strict=True):
                for k in r:
                    bins[abs(k)] += p
            for pattern,face in zip(patterns,faces,strict=True):
                trace = sum(v*w for v,w in zip(bins,face,strict=True))/3
                assert abs(trace)>error
                if trace<0:
                    pattern.append(j)
        fraction = sum(mass[:14])/sum(mass)
        assert arb(pmin)<fraction<arb(pmax)
        counts = Counter(map(tuple,patterns))
        if negative is None:
            negative = (2,5,9,10,13,17,22,23,30,34)
            assert counts=={():363,tuple(sorted((*negative,16))):34,negative:36}
        else:
            assert counts=={():363,negative:70}
        for face,pattern in zip(faces,patterns,strict=True):
            # 用同一面上原主导低型的实迹锁定同一批七十面。
            base_trace = (2*face[1]+face[2])/3
            assert (base_trace<0 and pattern) or (base_trace>0 and not pattern)
        print("颜色计数、乘子、前十四枚占据、各组面出现负号的高度及面数",
              rule,left.union(right).str(12),fraction.str(11),counts)


if __name__=="__main__":
    verify()
