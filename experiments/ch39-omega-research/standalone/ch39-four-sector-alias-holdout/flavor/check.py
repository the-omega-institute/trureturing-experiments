"""Independent interval evaluation of the original six-edge Yukawa readout.

Inputs are the fixed part-825 and fcbd199db37 zero-height certificates.
Test the supplied height intervals, the original 11661 calibration, and both
singlet orientations. Eigenvalue candidates are independently certified by
strict signs of the Hermitian characteristic polynomial.
"""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path
import json

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).resolve().parent
ctx.prec = 320
ctx.threads = 1


def require(test, message):
    if not test:
        raise ValueError(message)


def load(name, digest):
    data = (HERE/name).read_bytes()
    require(sha256(data).hexdigest() == digest, name)
    return json.loads(data)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def det(a, b, c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))


def geometry():
    r = 867
    pole = (17,17,17)
    sites = sorted(set(permutations((1,5,29)))) + sorted(set(permutations((13,13,23))))
    sites += sorted(p for p in product(range(30), repeat=3) if dot(p,p) == r and p not in sites)
    edges = {(i,j): 2*(r-dot(sites[i],sites[j])) for i,j in combinations(range(19),2)
             if 2*(r-dot(sites[i],sites[j])) <= 804}
    require(len(sites) == 19 and len(edges) == 135, "shell")

    def walk(indices):
        x, y, a, b = 1, 0, 0, 0
        for i,j in zip(indices, indices[1:]):
            q = edges[min(i,j),max(i,j)]
            sign = 1 if i < j else -1
            a += sign*(q == 724)
            b += sign*(q == 804)
            p, s = sites[i], sites[j]
            u = r*(r+dot(pole,p)+dot(p,s)+dot(s,pole))
            v = -17*det(pole,p,s)
            if q == 200:
                u, v = -u, -v
            x,y = x*u-3*y*v, x*v+y*u
            g = gcd(x,y)
            x,y = x//g,y//g
        return x,y,a,b

    triangles = []
    for i,j,k in combinations(range(19),3):
        if sorted(edges.get(e,0) for e in ((i,j),(j,k),(i,k))) == [32,724,804]:
            x,y,a,b = walk((i,j,k,i))
            require(abs(a) == 1 and a == -b, "triangle clock")
            triangles.append((x,y*a))
    require(sorted(triangles) == [(816,-23)]*3 + [(816,23)]*3, "triangular phases")

    # Independent enumeration of all closed walks of the unmasked ordered word.
    word = (724,804,296,504,224,296)
    neighbors = {(i,q): [j for j in range(19) if edges.get((min(i,j),max(i,j))) == q]
                 for i in range(19) for q in set(word)}
    paths = [(i,) for i in range(19)]
    for q in word:
        paths = [p+(j,) for p in paths for j in neighbors[p[-1],q]]
    cycles = [p for p in paths if p[-1] == p[0]]
    phases = sorted(walk(p) for p in cycles)
    require(phases == [(9782883,-851122,1,-1)]*3 + [(9782883,851122,1,-1)]*3,
            "unmasked six-edge trace")
    # The original chosen orbit has the same phases with 224 and 504 exchanged.
    loop = (0,7,2,9,12,13,0)
    orbit = [tuple(sites.index(tuple(sites[i][j] for j in p)) for i in loop)
             for p in permutations(range(3))]
    require(sorted(walk(p) for p in orbit) == phases, "old orbit")
    a2 = Fraction(816**2,816**2+3*23**2)
    r2 = Fraction(9782883**2,9782883**2+3*851122**2)
    require(a2*r2 == Fraction(7080623907788318976,7258667016988758007), "factor")
    return a2, r2


def ball_fraction(f):
    return arb(f.numerator)/f.denominator


def height_box(lo, hi, scale):
    require(hi == lo+1, "adjacent dyadic endpoints")
    return (arb(lo)/scale).union(arb(hi)/scale)


def certified_heights():
    old = load("old-zero-certificate.json", "4c9d37ea786af4d0f0aad98c7c3fd036176437546838c434a6924de8ed5e4803")
    old = next(row for row in old["certificate"] if row["ordinal_n"] == 2852211511)
    require(old["endpoint_counts"] == [2852211510,2852211511], "old counts")
    require(old["height_scale"] == 2**80, "old scale")
    old_height = height_box(*old["height_words"], old["height_scale"])
    new = load("part-0825.json", "0d06c6cb96ce22039e2c87658ddafc1fdeb7c5a7bf529c7242a9ecb1eadb66d4")
    digest = new.pop("certificate_sha256")
    canonical = (json.dumps(new, sort_keys=True, separators=(",",":"), allow_nan=False)+"\n").encode("ascii")
    require(sha256(canonical).hexdigest() == digest == "db935faa662cd9f0cef68079368b66c1d1ec48b3441cd801091a74c0351145fd", "part digest")
    require(new["part"] == 825 and new["tick_exponent"] == -52 and len(new["hits"]) == 1, "part identity")
    hit = new["hits"][0]
    require(hit["ordinal"] == 766838725799 and hit["height_endpoint_counts"] == [766838725798,766838725799], "new counts")
    lo, hi, exponent = hit["dyadic_height"]
    require(exponent == -52 and new["height"][0]*2**52 < lo < hi < new["height"][1]*2**52, "new bracket")
    covering = [w for w in new["windows"] if hit in w.get("hits",[])]
    require(len(covering) == 1 and covering[0]["counts"] == hit["height_endpoint_counts"]
            and covering[0]["ticks"][0] <= lo < hi <= covering[0]["ticks"][1], "window identity")
    new_height = height_box(lo,hi,2**52)
    return old_height,new_height,old,hit


def clocks(gamma):
    theta = {q: (1-arb(q)/1734).acos() for q in (244,724,804)}
    first = gamma*(theta[724]-theta[244])/(2*arb.pi())
    diff = gamma*(theta[804]-theta[724])/(2*arb.pi())
    u_integer = first.floor().unique_fmpz()
    k = (diff+arb(1)/2).floor().unique_fmpz()
    require(u_integer is not None and k is not None, "unique lifts")
    return first-int(u_integer), int(k)-diff, int(k)


def phase(c, orientation=1):
    require(-1 < c < 1, "singlet cosine")
    return acb(0,orientation*c.acos()/3).exp()


def basis(s,i,j):
    if (i-j)%3 == 1:
        return s, s.conjugate()**2
    return s.conjugate(), s**2


def fixed_dictionary(ref_phase):
    # Source ch39-shell-clock-ckm-blocks.py at fcbd199db37.
    s,t,u,delta = map(arb,(".22501",".04183",".003732","1.147"))
    a,b,c = [(1-v*v).sqrt() for v in (s,t,u)]
    w = acb(0,delta).exp()
    v = ((a*c,s*c,u*w.conjugate()),
         (-s*b-a*t*u*w,a*b-s*t*u*w,t*c),
         (s*t-a*b*u*w,-a*t-s*b*u*w,b*c))
    masses = list(map(arb,(".0000135",".000268",".01401")))
    target = acb_mat([[v[i][j]*masses[j]*acb(v[j][j]).conjugate()/abs(v[j][j])
                       for j in range(3)] for i in range(3)])
    coeff = {}
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            x,y = basis(ref_phase,i,j)
            z = target[i,j]
            denominator = x.real*y.imag-x.imag*y.real
            require(not denominator.contains(0), "fixed real coefficient system")
            coeff[i,j] = ((z.real*y.imag-z.imag*y.real)/denominator,
                          (x.real*z.imag-x.imag*z.real)/denominator)

    def matrix(p):
        vals = []
        for i in range(3):
            row = []
            for j in range(3):
                if i == j:
                    row.append(target[i,j].real)
                else:
                    x,y = basis(p,i,j)
                    a,b = coeff[i,j]
                    row.append(a*x+b*y)
            vals.append(row)
        return acb_mat(vals)

    for i,j in product(range(3),repeat=2):
        require(matrix(ref_phase)[i,j].overlaps(target[i,j]), "calibration reproduction")
    return matrix, coeff, target, v, masses


def eigen_intervals(h):
    # The approximate solver only chooses candidate bracket centres. For every
    # exact matrix represented by h, the strict real cubic signs certify a
    # root in each of three disjoint positive intervals. A cubic has only 3.
    p = h.charpoly()
    require(all(x.imag.contains(0) for x in p.coeffs()), "real characteristic polynomial")
    def cubic(x):
        return ((p[3].real*x+p[2].real)*x+p[1].real)*x+p[0].real

    candidates = sorted((z.real.mid() for z in h.eig(algorithm="approx")),key=float)
    roots = []
    for i,m in enumerate(candidates):
        sign = 1 if i%2 == 0 else -1
        for exponent in range(-24,-8):
            radius = m*arb(10)**exponent
            lo,hi = (m-radius).lower(),(m+radius).upper()
            if 0 < lo < hi and sign*cubic(lo) < 0 < sign*cubic(hi):
                roots.append(lo.union(hi))
                break
        else:
            raise ValueError(f"cubic signs undecided at root {i}")
    require(0 < roots[0] < roots[1] < roots[2], "ordered positive simple spectrum")
    return roots


def readings(y):
    h = y*y.conjugate().transpose()
    eig = eigen_intervals(h)
    h2 = h*h
    values = {}
    rows, cols = ("u","c","t"), ("d","s","b")
    for j,m in enumerate(eig):
        l,r = [x for k,x in enumerate(eig) if k != j]
        for i in range(3):
            values["|V_"+rows[i]+cols[j]+"|^2"] = (h2[i,i].real-(l+r)*h[i,i].real+l*r)/((m-l)*(m-r))
    for j,m in enumerate(eig):
        values["y_"+cols[j]] = m.sqrt()
    values["J"] = (h[0,1]*h[1,2]*h[2,0]).imag/((eig[1]-eig[0])*(eig[2]-eig[0])*(eig[2]-eig[1]))
    return values


def compare(values, reference):
    results = {}
    for name,val in values.items():
        r = reference[name]
        require(r > 0, "positive calibration denominator")
        error = val/r-1
        if abs(error) < arb(".001"):
            status = "pass"
        elif abs(error) > arb(".001"):
            status = "fail"
        else:
            status = "undecided"
        results[name] = {"value":val.str(28), "relative_error":error.str(22),
                         "absolute_relative_error_upper":abs(error).upper().str(20), "status":status}
    return results


def main():
    a2,r2 = geometry()
    a = ball_fraction(a2).sqrt()
    kappa = ball_fraction(a2*r2).sqrt()
    old_height,new_height,old,hit = certified_heights()
    gamma_ref = acb.zeta_zero(11661).imag
    _,d_ref,_ = clocks(gamma_ref)
    ref_c = a*(2*arb.pi()*d_ref).cos()
    ref_phase = phase(ref_c)
    matrix,coeff,target,v,masses = fixed_dictionary(ref_phase)
    reference = readings(matrix(ref_phase))
    for j,col in enumerate(("d","s","b")):
        for i,row in enumerate(("u","c","t")):
            require(reference["|V_"+row+col+"|^2"].overlaps(abs(v[i][j])**2), "reference CKM")
        require(reference["y_"+col].overlaps(masses[j]), "reference singular value")
    j_ref = (v[0][0]*v[1][1]*acb(v[0][1]).conjugate()*acb(v[1][0]).conjugate()).imag
    require(reference["J"].overlaps(j_ref) and j_ref > 0, "reference positive CP")
    output = {"pin":"fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8",
              "precision_bits":ctx.prec, "geometry_squared":{"triangle":str(a2),"six_edge":str(r2),"product":str(a2*r2)},
              "reference":{"ordinal":11661,"gamma":gamma_ref.str(40),"d_turns":d_ref.str(30),
                           "c":ref_c.str(30),"observables":{n:x.str(28) for n,x in reference.items()},
                           "diagonal_coefficients":[target[i,i].real.str(40) for i in range(3)],
                           "off_diagonal_coefficients":{f"{i},{j}":[a.str(40),b.str(40)] for (i,j),(a,b) in coeff.items()}},
              "cases":{}}
    for n,height in [(2852211511,old_height),(766838725799,new_height)]:
        u,d,k = clocks(height)
        c = kappa*(2*arb.pi()*d).cos()
        if n == 2852211511:
            require(k == old["event_k"], "old clock lift")
            lo,hi = old["d_scaled_1e18"]
            require(d.overlaps((arb(lo)/10**18).union(arb(hi)/10**18)), "old certified difference")
        else:
            require((10**9*d).overlaps(arb(hit["difference_nanoturns"])), "new certified difference")
        plus = readings(matrix(phase(c)))
        minus = readings(matrix(phase(c,-1)))
        require(plus["J"] > 0 > minus["J"], "opposite CP")
        require(all((plus[name] if name != "J" else -plus[name]).overlaps(minus[name]) for name in plus),
                "conjugate spectra")
        pos_results,neg_results = compare(plus,reference),compare(minus,reference)
        require(all(row["status"] == "pass" for row in pos_results.values()), "positive branch windows")
        require(all(row["status"] == ("fail" if name == "J" else "pass") for name,row in neg_results.items()), "negative branch windows")
        stable_margin = min(abs(u-wall).lower() for wall in (arb(0),arb(1)/2,arb(1)))
        require(stable_margin > 0, "first clock away from walls")
        output["cases"][str(n)] = {"gamma":height.str(40),"first_clock":u.str(25),
                                    "nearest_difference_lift":k,"d_turns":d.str(25),"stable_first_clock_margin_lower":stable_margin.str(20),
                                    "sufficient_box": "inside" if abs(d)<arb("1e-7") else "outside" if abs(d)>arb("1e-7") else "undecided",
                                    "c":c.str(30),"positive":pos_results,"negative":neg_results}
    print(json.dumps(output,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
