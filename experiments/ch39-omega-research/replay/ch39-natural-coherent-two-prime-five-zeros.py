#!/usr/bin/env python3
"""Exhaust natural consecutive prime powers with arbitrary positive 2x2 kernel."""
import json
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ORDINALS = (1, 8533062591, 9246927185, 11261467729, 17407131733)
ANGLE_BOX = (("0.22622", "0.22786"), ("0.04233", "0.04317"),
             ("0.00369", "0.00385"), ("1.116", "1.162"))
PERMUTATIONS = tuple(permutations(range(3)))
LIMIT = 40000
MAX_DEPTH = 24
SCALE = 10**18
SOURCES = (
    ("ch39-two-clocks-prime-phases.py",
     "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab"),
    ("ch39-two-prime-schur-ckm.py",
     "7a3fe3882623062a9b5577b31d585a7380dcbac56f16c377a3b9e1bc4da68cf9"),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def source(name, digest):
    path = Path(__file__).with_name(name)
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest: {name}")
    return run_path(str(path))


def rational(x):
    f = Fraction(x)
    return arb(f.numerator) / f.denominator


def interval(endpoints):
    return rational(endpoints[0]).union(rational(endpoints[1]))


def outward(x):
    return [int((x * SCALE).lower().floor().unique_fmpz()),
            int((x * SCALE).upper().ceil().unique_fmpz())]


def complex_bounds(x):
    return [outward(x.real), outward(x.imag)]


def matrix_bounds(m):
    return [[complex_bounds(m[i,j]) for j in range(m.ncols())] for i in range(m.nrows())]


def dyadic(x):
    require(x.is_exact(), "exact dyadic point")
    return [int(n) for n in x.man_exp()]


def dyadic_bounds(x):
    return [dyadic(x.lower()), dyadic(x.upper())]


def height_for(n, hardy, records, denominator):
    if n == 1:
        z = acb.zeta_zero(1)
        require(z.real == arb(1)/2 and z.imag > 0, "first positive zero")
        return z.imag, {"method": "acb.zeta_zero(1)", "height": dyadic_bounds(z.imag)}
    outer = tuple(arb(value)/denominator for value in records[n])
    lo, hi = outer
    # Reuse the published local endpoints, with their full-strip count verifier.
    require((lo.zeta_nzeros(),hi.zeta_nzeros()) == (n-1,n), "full-strip endpoint counts")
    sign = hardy(lo)
    require(sign == -hardy(hi), "outer Hardy sign change")
    for _ in range(48):
        mid = (lo+hi)/2
        require(mid.is_exact(), "dyadic midpoint")
        if hardy(mid) == sign:
            lo = mid
        else:
            hi = mid
    require((hardy(lo),hardy(hi)) == (sign,-sign), "refined Hardy signs")
    height = lo.union(hi)
    return height, {"method": "published dyadic outer endpoints, Hardy-refined",
                    "count_source": "7ef93fa36", "recounted": True,
                    "outer": list(records[n]), "outer_denominator": denominator,
                    "counts": [n-1,n], "inner": [dyadic(lo),dyadic(hi)],
                    "hardy_signs": [sign,-sign], "height": dyadic_bounds(height)}


def light_squared(angles):
    t12,t23,t13,delta = angles
    s12,c12 = t12.sin_cos()
    s23,c23 = t23.sin_cos()
    s13,c13 = t13.sin_cos()
    a,b = s12*s23,c12*c23*s13
    c,d = s12*c23,c12*s23*s13
    return (c12**2*c13**2, c**2+d**2+2*c*d*delta.cos(),
            a**2+b**2-2*a*b*delta.cos())


def prime_pairs():
    limit = (LIMIT-1)//2
    flags = bytearray(b"\1")*(limit+1)
    flags[:2] = b"\0\0"
    for p in range(2,isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = b"\0"*((limit-p*p)//p+1)
    primes = [p for p in range(2,limit+1) if flags[p]]
    pairs = []
    for i,p in enumerate(primes):
        if p*p >= LIMIT:
            break
        for q in primes[i+1:]:
            if p*q >= LIMIT:
                break
            pairs.append((p,q))
    return primes,pairs


def endpoint_filter(pairs,target):
    survivors = []
    for p,q in pairs:
        for perm in PERMUTATIONS:
            # perm maps PDG rows to character indices 0,1,2.
            first,last = perm.index(0),perm.index(2)
            if (target[first]/target[last]).overlaps(arb(1)/(p*q)):
                survivors.append((p,q,perm))
    return survivors


def eliminated_angles(t23,t13,model):
    u2,_,t2 = model
    c12_squared = u2/t13.cos()**2
    if not (0 < c12_squared < 1):
        return None
    c12,s12 = c12_squared.sqrt(),(1-c12_squared).sqrt()
    a,b = s12*t23.sin(),c12*t23.cos()*t13.sin()
    require(a > 0 and b > 0, "positive PDG interference factors")
    return c12.acos(),(a**2+b**2-t2)/(2*a*b)


def cover_candidate(model,axes):
    t12_axis,_,_,delta_axis = axes
    cosine_axis = delta_axis.cos()
    start = tuple(tuple(Fraction(v) for v in ANGLE_BOX[i]) for i in (1,2))
    pending = [(start,0)]
    examined = excluded = 0
    unresolved = []
    while pending:
        bounds,depth = pending.pop()
        examined += 1
        derived = eliminated_angles(*map(interval,bounds),model)
        if derived is not None and (not derived[0].overlaps(t12_axis)
                                    or not derived[1].overlaps(cosine_axis)):
            excluded += 1
            continue
        point = tuple((lo+hi)/2 for lo,hi in bounds)
        t23,t13 = map(rational,point)
        derived = eliminated_angles(t23,t13,model)
        if derived is not None:
            t12,cosine = derived
            if -1 < cosine < 1:
                angles = (t12,t23,t13,cosine.acos())
                if all(rational(lo)<x<rational(hi)
                       for x,(lo,hi) in zip(angles,ANGLE_BOX)):
                    return {"status":"inside","boxes_examined":examined,
                            "boxes_excluded":excluded,
                            "free_coordinates":[str(v) for v in point]},angles
        if depth == MAX_DEPTH:
            unresolved.append([[str(lo),str(hi)] for lo,hi in bounds])
            continue
        axis = depth%2
        for segment in ((bounds[axis][0],point[axis]),(point[axis],bounds[axis][1])):
            child = list(bounds)
            child[axis] = segment
            pending.append((tuple(child),depth+1))
    return {"status":"unresolved" if unresolved else "outside",
            "boxes_examined":examined,"boxes_excluded":excluded,
            "unresolved_boxes_theta23_theta13":unresolved},None


def reconstruct(alpha,beta,perm,angles,matrix):
    rho = arb(1)/2500
    v,_,target = matrix((*angles,rho))
    v,target = acb_mat(v),acb_mat(target)
    kernel = ((alpha*beta).conjugate(),-(alpha+beta).conjugate(),acb(1))
    norm = sum(abs(x)**2 for x in kernel).sqrt()
    w = tuple(kernel[j]/norm for j in perm)
    phases = tuple(w[i]/v[i,0] for i in range(3))
    require(all(abs(x).contains(1) for x in phases),"unit row rephasing")
    require(all(abs(v[i,0]) > 0 for i in range(3)), "nonzero PDG light column")
    s = acb_mat([[alpha**j,beta**j] for j in perm])
    adj = s.conjugate().transpose()
    d = acb_mat([[phases[i] if i==j else 0 for j in range(3)] for i in range(3)])
    h = d*target*d.conjugate().transpose()
    left = (adj*s).inv()*adj
    k = left*h*left.conjugate().transpose()
    determinant = k.det()
    require(k[0,0].real>0 and determinant.real>0,"positive Hermitian kernel")
    require(all((k[i,j]-k[j,i].conjugate()).contains(0)
                for i in range(2) for j in range(2)), "Hermitian kernel enclosure")
    reconstructed = s*k*adj
    difference = reconstructed-h
    error = max(abs(difference[i,j]).upper() for i in range(3) for j in range(3))
    require(error<arb("1e-15"),"direct Gram reconstruction")
    tr = sum(reconstructed[i,i].real for i in range(3))
    product = sum((reconstructed[i,i]*reconstructed[j,j]
                   -reconstructed[i,j]*reconstructed[j,i]).real
                  for i in range(3) for j in range(i))
    gap = (tr**2-4*product).sqrt()
    high = (tr+gap)/2
    low = product/high
    require(product>0 and gap>0 and low.overlaps(rho) and high.contains(1),
            "nondegenerate physical spectrum")
    square = reconstructed*reconstructed
    ph = [(square[i,i].real-low*reconstructed[i,i].real)/(high*gap) for i in range(3)]
    pl = [(high*reconstructed[i,i].real-square[i,i].real)/(low*gap) for i in range(3)]
    mod2 = [[1-ph[i]-pl[i],pl[i],ph[i]] for i in range(3)]
    j = (reconstructed[0,1]*reconstructed[1,2]*reconstructed[2,0]).imag/(product*gap)
    require(j>0,"positive J")
    s13 = ph[0].sqrt()
    s12 = (pl[0]/(1-ph[0])).sqrt()
    s23 = (ph[1]/(1-ph[0])).sqrt()
    c12,c23 = (1-s12**2).sqrt(),(1-s23**2).sqrt()
    cos_scaled = (mod2[1][0]-(s12*c23)**2-(c12*s23*s13)**2)/2
    sin_scaled = j/(1-ph[0])
    readout = (s12.asin(),s23.asin(),s13.asin(),acb(cos_scaled,sin_scaled).arg())
    require(all(rational(lo)<x<rational(hi) for x,(lo,hi) in zip(readout,ANGLE_BOX)),
            "four physical angles strictly inside box")
    return {"angles":list(map(outward,angles)),"row_phases":list(map(complex_bounds,phases)),
            "alpha_beta":list(map(complex_bounds,(alpha,beta))),"K":matrix_bounds(k),
            "det_K":outward(determinant.real),"gram_residual_abs_upper":outward(error)[1],
            "eigenvalues":[outward(arb(0)),outward(low),outward(high)],
            "rho":outward(low/high),"J":outward(j),"readout_angles":list(map(outward,readout)),
            "CKM_modulus_squared":[list(map(outward,row)) for row in mod2]}


def scan(n,height,evidence,survivors,target,axes,matrix):
    phases,candidates = {},[]
    phase_exclusions = 0
    minimum_gap = None
    for p,q,perm in survivors:
        for prime in (p,q):
            if prime not in phases:
                phases[prime] = acb(0,-height*arb(prime).log()).exp()/arb(prime).sqrt()
        alpha,beta = phases[p],phases[q]
        a2,b2 = arb(1)/(p*q),abs(alpha+beta)**2
        norm2 = 1+a2+b2
        base = (a2/norm2,b2/norm2,1/norm2)
        model = tuple(base[j] for j in perm)
        if any(not x.overlaps(y) for x,y in zip(model,target)):
            phase_exclusions += 1
            gap = max(max(x.lower()-y.upper(),y.lower()-x.upper()).lower()
                      for x,y in zip(model,target))
            require(gap>0,"strict separating phase-screen coordinate")
            if minimum_gap is None or gap<minimum_gap:
                minimum_gap = gap
            continue
        result,angles = cover_candidate(model,axes)
        result.update({"p":p,"q":q,"permutation":perm,"light_moduli_squared":list(map(outward,model))})
        if angles is not None:
            result["witness"] = reconstruct(alpha,beta,perm,angles,matrix)
        candidates.append(result)
    require(phase_exclusions+len(candidates)==len(survivors), "complete endpoint-survivor accounting")
    return {"ordinal":n,"zero":evidence,"phase_excluded":phase_exclusions,
            "phase_minimum_separating_squared_gap":outward(minimum_gap) if minimum_gap is not None else None,
            "component_survivors":candidates,
            "status":"inside" if any(c["status"]=="inside" for c in candidates) else
                     "unresolved" if any(c["status"]=="unresolved" for c in candidates) else "outside"}


def main():
    ctx.prec,ctx.threads = 192,1
    phase,ckm = (source(*entry) for entry in SOURCES)
    outer,inner = (phase["load_source"](*entry) for entry in phase["SOURCES"])
    published = {row[2]: row for row in inner["WITNESSES"]}
    records = {n: row[4] for n, row in published.items()}
    axes = tuple(map(interval,ANGLE_BOX))
    target = light_squared(axes)
    require(all(x>arb(1)/40000 for x in target),"all light moduli strictly above 1/200")
    primes,pairs = prime_pairs()
    survivors = endpoint_filter(pairs,target)
    results = []
    for n in ORDINALS:
        h,evidence = height_for(n,outer["hardy_sign"],records,inner["DYADIC_DENOMINATOR"])
        evidence["height_decimal"] = h.str(25)
        result = scan(n,h,evidence,survivors,target,axes,ckm["matrix"])
        if n == 1:
            result["role"] = "low ordinal control"
        else:
            branch, scale, _, lift, _, angle, gauge_cap = published[n]
            result["role"] = "published high ordinal gauge candidate"
            result["original_gauge_context"] = {
                "branch": branch, "log_scale": scale, "difference_clock_lift": lift,
                "signed_difference_clock_turns": angle,
                "full_top_spread_strict_upper": gauge_cap,
                "source": "ch39-three-scale-reflected-zero-pairs.md",
            }
        results.append(result)
    output = {"source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
              "precision_bits":192,"bounds_denominator":SCALE,"angles_closed":ANGLE_BOX,
              "rho":"1/2500","light_target_squared":list(map(outward,target)),
              "prime_count":len(primes),"pair_count":len(pairs),"permutations":6,
              "endpoint_survivors":survivors,"endpoint_excluded":6*len(pairs)-len(survivors),
              "ordinals":results}
    print(json.dumps(output,indent=2))


if __name__ == "__main__":
    main()
