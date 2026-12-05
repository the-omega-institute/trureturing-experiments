#!/usr/bin/env python3
"""Cycle 10 Arb replay. Selected peak, zero-count and Jensen helpers are from
the analyticity-corrected Cycle 8 replay archived in trureturing-books #918.
Run under python-flint 0.9.0, with --prec and --gram-prec.
"""
import argparse
import json
from bisect import bisect_right
from functools import cache
from math import factorial
from pathlib import Path

from flint import acb, arb, arb_mat, ctx, fmpq_poly, fmpz_poly, __version__

I = acb(0, 1)
one = fmpz_poly([1])
X = fmpz_poly([0, 1])
D = one - X**2
derivatives = [one]
for m in range(8):
    numerator = derivatives[-1]
    derivatives.append(numerator.derivative()*D**2 + numerator*(4*m*X*D - 2*X))

TARGETS = (
    (("1", ".25"),), (("1", ".05"),), (("1", ".01"),),
    (("5", ".1"),), (("14.134725", ".1"),), (("14.134725", ".01"),),
    (("1", ".1"), ("2", ".1")), (("1", ".1"), ("1.1", ".1")),
    (("1", ".1"), ("1.01", ".1")),
)
WINDOWS = (50, 100, 200, 403, 500, 1000, 1500)
COUNTS = (10, 29, 79, 204, 269, 649, 1069)
ARCHIVE = Path("/tmp/burnol-cycle8/replay.log")

def polynomial_value(coefficients, x):
    total = acb(0)
    for c in reversed(coefficients):
        total = total*x+c
    return total

def quad(f, a, b, bits=185):
    tol = arb(2)**(-bits)
    result = acb.integral(f, a, b, rel_tol=tol, abs_tol=tol, eval_limit=300000, depth_limit=200)
    assert result.is_finite(), (a, b, bits)
    return result

def end_bound(m):
    v = 1/enddelta
    assert v > 2*m
    return 2*(1-cut)*factorial(m)*2**m*v**m*(-v/2).exp()

def bump(x, m=0):
    d = 1-x*x
    return (-1/d).exp()*derivatives[m](x)/d**(2*m)

def derivative_bound(m):
    if m == 0:
        return arb(1)
    return factorial(m)*(4*m/arb(1).exp())**m

def absolute_bump(coeff, order):
    midpoints = [c.mid() for c in coeff]
    degree = order+2*(len(coeff)-1)
    numerator = sum((fmpq_poly(derivatives[m])*fmpq_poly(D**(2*(degree-m)))
                     * c.fmpq() for j,c in enumerate(midpoints)
                     if not c.is_zero() for m in (order+2*j,)), fmpq_poly())
    roots = sorted((z.real for z,m in numerator.numer().complex_roots()
                    if z.imag.is_zero() and not z.real.is_zero()
                    and z.real > 0 and z.real < cut))
    def f(x,_):
        return sum(c*bump(x,order+2*j) for j,c in enumerate(midpoints)
                   if not c.is_zero())
    error = 2*sum(c.rad()*derivative_bound(order+2*j) for j,c in enumerate(coeff))
    size = sum(abs(c)*derivative_bound(order+2*j) for j,c in enumerate(midpoints))
    left, integral = arb(0), arb(0)
    for root in roots+[cut]:
        right = root.lower()
        assert left < right
        witness = numerator(((left+right)/2).mid().fmpq())
        assert witness != 0
        integral += (1 if witness > 0 else -1)*quad(f,left,right,137).real
        error += 2*(root.upper()-right)*size
        left = root.upper()
    error += sum(abs(c)*end_bound(order+2*j) for j,c in enumerate(midpoints))
    return 2*integral+arb(0,error.upper())

def even_integral(f, tail, bits=183):
    return 2*quad(f, 0, cut, bits) + acb(arb(0, tail.upper()))

def interpolate(nodes, values):
    coeff = [acb(0) for _ in nodes]
    for j, u in enumerate(nodes):
        p, den = [acb(1)], acb(1)
        for k, v in enumerate(nodes):
            if k == j:
                continue
            den *= u-v
            p = [-v*a+b for a,b in zip(p+[acb(0)], [acb(0)]+p)]
        for k, value in enumerate(p):
            coeff[k] += values[j]*value/den
    return coeff

def peak(zs):
    nodes = [w for z in zs for w in (z,z.conjugate())]
    R0 = max(abs(z) for z in zs)
    h = 1/(4*(R0+1))
    c = interpolate([z*z for z in nodes], [1/seed(h,z) for z in nodes])
    assert all(v.imag.contains(0) for v in c)
    for w in nodes:
        assert (polynomial_value(c,w*w)*seed(h,w)).contains(1)
    if len(zs) == 1:
        z = zs[0]
        # Evenness cancels the t*eta factor in the equal-target slope.
        assert abs(c[1]) < 2*h*h*(abs(z.imag)*h).cosh()
    results = []
    for m in (0,2):
        d = [(-1)**j*v.real / h**(2*j+m) for j,v in enumerate(c)]
        result = absolute_bump(d,m)/Z
        assert result.rad() < arb("1e-18")
        if m == 0:
            assert result >= 1/((abs(zs[0].imag)).exp())
        results.append(result)
    R = max(R0, 6*(results[0]+results[1])+1)
    return R0,h,results,R, c

def mean(r,e):
    e = abs(e)
    if r <= e:
        return e
    return 2/pi*((r*r-e*e).sqrt()+e*(e/r).asin())

def L(T):
    return T/(2*pi)*((T/(2*pi)).log()-1)+arb(7)/8

def error(T):
    return arb(".111")*T.log()+arb(".275")*T.log().log()+arb("2.450")+arb(".2")/T

def nzeros(t):
    return int(t.zeta_nzeros().unique_fmpz())

def brent_tail(T,N):
    A0,A1,A2 = arb("2.067"), arb(".059"), arb(1)/150
    return 2*(( (T/(2*pi)).log()+arb(1)/3)/(6*pi*T**3)
              + (L(T)-N)/T**4 + (8*(A0+A1*T.log())+A1+A2)/T**5)

def fourth_head(heights):
    return 2*sum(1/(1+g*g)**2 for g in heights)

def definite_count(R):
    T = (R*R-arb(1)/4).sqrt()
    n = nzeros(R)
    assert nzeros(T) == n
    assert 2*n <= 2*(L(R)+error(R)).floor()
    return n,T

def density_jensen(z,n,T,heights,H):
    # Each paired product of distances is <= gamma^2 + a.
    a = abs(z)**2+arb(1)/4
    rho = ((pi*n)**2+z.imag**2).sqrt()
    assert rho > (T*T+arb(1)/4).sqrt()+abs(z)
    # Keep the verified prefix exact, then integrate the Stieltjes lower count.
    gh = len(heights)
    prefix = sum((abs(acb(s*g)-z)).log() for g in heights for s in (1,-1))
    two_pi = 2*pi
    log_two_pi = two_pi.log()
    def kernel(y, analytic):
        main = y.exp()/two_pi*(y-log_two_pi-1)+arb(7)/8
        err = (arb(".111")*y+arb(".275")*y.log(analytic=analytic)
               +arb("2.450")+arb(".2")*(-y).exp())
        return 2*(main-err-gh)/(1+a*(-2*y).exp())
    improved = (2*gh*rho.log()-prefix +
                (n-gh)*(rho*rho/(T*T+a)).log() +
                quad(kernel,H.log(),T.log(),142).real-mean(rho,z.imag))
    coarse = 2*n*(rho/((T*T+arb(1)/4).sqrt()+abs(z))).log()-mean(rho,z.imag)
    assert improved > coarse
    return improved,coarse,rho

def coarse_killer(zs,R,n,heights,H):
    u = [w*w for z in zs for w in (z,z.conjugate())]
    degree = n+len(u)-1
    h = 1/(4*(R+1))
    log_coefficients = []
    for j in range(0,len(u),2):
        v = u[j]
        # The conjugate Lagrange term has the same bound.
        exact_nodes = [w for k,w in enumerate(u) if k!=j]+[g*g for g in heights]
        base = arb(4).log()+sum(((1+abs(w))/abs(v-w)).log() for w in exact_nodes)
        rest = (n-len(heights))*(1+(1+abs(v))/(H*H-abs(v))).log()
        log_coefficients.append(base+rest)
    log_jet = []
    for m in (0,2):
        order=2*degree+m
        s=(2/Z).log()+arb(order+1).lgamma()+order*(4*order/(arb(1).exp()*h)).log()
        log_jet.append([v+s for v in log_coefficients])
    return log_jet

def smallest_depth_for_log(logC, error_exp, upper):
    r = logC/arb(2).log()
    if upper:
        # The exact rational inputs are (2^bits,1,1,2^error_exp).
        bits = int(r.upper().ceil().unique_fmpz())
        return bits, max(0,(bits+error_exp)//2)
    return max(0,int(((r+error_exp)/2).lower().floor().unique_fmpz()))

def actual_tail_interval(T,N):
    # BPT remainder for phi(t)=(1+t^2)^(-2).
    a0,a1,a2=arb("2.067"),arb(".059"),arb(1)/150
    f=(1+T*T)**-2
    fp=4*T/(1+T*T)**3
    err=2*(a0+a1*T.log())*fp+(a1+a2)*f/T
    def term(j):
        d=2*j+3
        return (-1)**j*(j+1)/T**(2*j)*(
            (T/(2*pi)).log()/d+arb(1)/(d*d))
    main=sum(term(j) for j in range(10))/(2*pi*T**3)
    series_error=abs(term(10))/(2*pi*T**3)
    return 2*(main+(L(T)-N)*f+arb(0,(err+series_error).upper()))

def initial_state(bits):
    global pi, ln10, cut, enddelta, Z, eps
    ctx.prec = bits
    pi, ln10 = arb.pi(), arb(10).log()
    eps = arb(1)/1024
    cut = 1 - arb(1)/2048
    enddelta = 1-cut**2
    Z = even_integral(lambda x, _: bump(x), end_bound(0), bits-24).real


def points(index):
    return [acb(arb(t), arb(eta)) for t, eta in TARGETS[index-1]]


def seed(h, z, bits=None):
    """Fourier-Laplace transform of the normalized scaled bump."""
    w = h*z
    tail = arb(0, (end_bound(0)*abs(w.imag).exp()).upper())
    result = 2*quad(lambda x, _: bump(x)*(w*x).cos(), 0, cut, bits or ctx.prec-26)
    if w.imag.is_zero():
        return acb((result.real+tail)/Z)
    return (result+acb(tail, tail))/Z


def cap(z):
    """An Arb interval containing every value between zero and z."""
    return arb(0).union(z.upper())


def arb_max(values):
    iterator = iter(values)
    value = next(iterator)
    for other in iterator:
        value = value.max(other)
    return value


def square_abs(value):
    if isinstance(value, acb):
        return value.real*value.real + value.imag*value.imag
    return value*value


def bpt_components(T, count):
    slope = arb(".059")
    return (T/(2*pi), (T/(2*pi)).log(), L(T)-count,
            2*(arb("2.067")+slope*T.log())/T, (slope+arb(1)/150)/T)


def bpt_bracket(components, p):
    scale, log_scale, boundary, slope, intercept = components
    d = p-1
    return scale*(log_scale/d+1/d**2)+boundary+slope*p+intercept


def bpt_log(T, count, p):
    p = arb(p)
    assert p >= 2 and T >= 2*pi
    bracket = bpt_bracket(bpt_components(T, count), p)
    assert bracket > 0, (T, count, p, bracket)
    return (2*bracket).log()-p*T.log()


def bpt(T, count, p=4):
    return bpt_log(T, count, p).exp()


def exact_cutoff(R):
    R = arb(R)
    count, T = definite_count(R)
    theta = bpt(T, count)
    archived_formula = brent_tail(T, count)
    assert theta.overlaps(archived_formula)
    assert abs(theta/archived_formula-1) < arb(2)**(-ctx.prec+25)
    return count, T, theta


def isolated(count):
    zeros = acb.zeta_zeros(1, count)
    assert all(z.real == arb(1)/2 and z.imag.is_finite() for z in zeros)
    heights = [z.imag for z in zeros]
    assert all(a < b for a, b in zip(heights, heights[1:]))
    return heights


def jensen_bound(z, heights, bandwidth):
    distances = sorted(abs(acb(sign*g)-z) for g in heights for sign in (1, -1))
    best, prefix = -bandwidth*abs(z.imag), arb(0)
    for j, distance in enumerate(distances, 1):
        prefix += distance.log()
        rho = (((arb.pi()*j/(2*bandwidth))**2)+z.imag**2).sqrt()
        # On each active interval include its endpoints. For an interval
        # overlapping a stationary endpoint, clamping encloses the optimizer.
        rho = rho.max(distance)
        if j < len(distances):
            rho = -(-rho).max(-distances[j])
        best = best.max(j*rho.log()-prefix-bandwidth*circle_mean(rho, z.imag))
    return best


def circle_mean(rho, eta):
    eta = abs(eta)
    return 2/arb.pi()*((rho*rho-eta*eta).sqrt()+eta*(eta/rho).asin())


def critical_bandwidth(z, heights):
    distances = sorted(abs(acb(sign*g)-z) for g in heights for sign in (1, -1))
    eta = abs(z.imag)
    prefix = arb(0)
    best = arb(0)
    tolerance = arb(2)**(-ctx.prec+40)
    for j, distance in enumerate(distances, 1):
        prefix += distance.log()

        def numerator(radius):
            return j*radius.log()-prefix

        def stationary(radius):
            root = (radius*radius-eta*eta).sqrt()
            return j*(1+eta*(eta/radius).asin()/root)-numerator(radius)

        lo = distance.lower()
        hi = distances[j].upper() if j < len(distances) else 4*distance.upper()
        if stationary(lo) < 0:
            continue  # A downward slope here cannot create a maximum at a kink.
        if j < len(distances) and stationary(hi) > 0:
            continue
        while j == len(distances) and stationary(hi) > 0:
            hi *= 2
        assert stationary(lo) > 0 and stationary(hi) < 0
        while hi-lo > tolerance*lo:
            mid = (lo+hi)/2
            sign = stationary(mid)
            if sign > 0:
                lo = mid
            elif sign < 0:
                hi = mid
            else:
                raise ArithmeticError("Unable to isolate the Jensen maximizer")
        radius = lo.union(hi)
        best = best.max(numerator(radius)/circle_mean(radius, eta))
    return best


def cosine_pair(a, u, v):
    return a*(((u-v)*a).sinc()+((u+v)*a).sinc())


def gram_system(a, z, heights, target):
    """Basis (Q,P,cos gamma x), cos(zx)=P-iQ. The kernel is i times
    a real linear combination. Its target is target, and reflected target
    is -conj(target). Distinct exponential frequencies imply strict SPD.
    """
    zbar = z.conjugate()
    same = cosine_pair(a, z, z)
    mixed = cosine_pair(a, z, zbar).real
    columns = [cosine_pair(a, z, g) for g in heights]
    first = [(mixed-same.real)/2, -same.imag/2]+[-u.imag for u in columns]
    second = [first[1], (mixed+same.real)/2]+[u.real for u in columns]
    n = len(heights)+2
    entries = [first, second]+[[first[i], second[i]]+[arb(0)]*(n-2) for i in range(2,n)]
    for i, g in enumerate(heights, 2):
        for j, h in enumerate(heights[:i-1], 2):
            value = cosine_pair(a, g, h)
            entries[i][j] = value
            entries[j][i] = value
    gram = arb_mat(entries)
    rhs = arb_mat(n, 1, [target.real, target.imag]+[0]*(n-2))
    solution = gram.solve(rhs, algorithm="precond")
    norm2 = (rhs.transpose()*solution)[0,0]
    errors = [abs(x) for x in (gram*solution-rhs).entries()]
    residual = arb_max([errors[0]+errors[1], *errors[2:]])
    assert gram[0,0] > 0 and gram[1,1] > 0 and norm2 > 0
    norm = norm2.sqrt()
    assert norm.rel_accuracy_bits() >= 102 and residual < arb("1e-30"), residual
    return norm, residual, solution.entries(), (gram[0,0]-gram[0,1]**2/gram[1,1]).rsqrt()


def gram_row(task):
    window, label, initial_bits = task
    count = COUNTS[WINDOWS.index(window)]
    bits = initial_bits
    while bits <= 10000:
        try:
            with ctx.workprec(bits):
                z = points(1)[0]
                heights = gram_zeros(bits)[:count]
                factors = {"crit": 1, "1.25crit": "1.25", "1.5crit": "1.5", "2crit": 2}
                a = gram_critical(window, bits)*arb(factors[label]) if label in factors else arb(label)
                norm, residual, _, zero_free = gram_system(a, z, heights, acb(1))
                row = dict(R=window, K=count, bandwidth=label, A=a, norm=norm,
                            log10_norm=norm.log()/arb(10).log(), zero_free=zero_free,
                            log10_jensen_L2=(jensen_bound(z, heights, a)-(2*a).log()/2)/arb(10).log(),
                            residual=arb(0, residual.upper()) if not residual.is_zero() else residual)
                print_row("C1", row, gram_bits=bits)
                return encode(row)
        except (ZeroDivisionError, AssertionError) as exc:
            print(f"C1 R={window} A={label} retry at {bits}: {exc}", flush=True)
            bits += 768
    raise ArithmeticError(task)


@cache
def gram_zeros(bits):
    assert ctx.prec == bits
    return isolated(269)


@cache
def gram_critical(window, bits):
    assert ctx.prec == bits
    return critical_bandwidth(points(1)[0], gram_zeros(bits)[:COUNTS[WINDOWS.index(window)]])


def encode(value):
    if isinstance(value, arb):
        assert value.is_finite()
        return {"arb": [str(n) for n in value.mid_rad_10exp(80)]}
    if isinstance(value, acb):
        return {"re": encode(value.real), "im": encode(value.imag)}
    if isinstance(value, dict):
        return {k: encode(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [encode(v) for v in value]
    return value


def print_row(label, data, **diagnostics):
    def concise(value):
        if isinstance(value, (arb, acb)):
            return value.str(12)
        if isinstance(value, (list, tuple)):
            return [concise(x) for x in value]
        if isinstance(value, dict):
            return {k: concise(v) for k, v in value.items()}
        return value
    print(label, json.dumps(concise(data | diagnostics), ensure_ascii=False), flush=True)


def run_gram(bits):
    from concurrent.futures import ProcessPoolExecutor

    tasks = [(window, label, bits) for window in WINDOWS[:5]
             for label in ("0.5", "1", "crit", "1.25crit", "1.5crit", "2crit", "3")]
    rows = []
    with ProcessPoolExecutor(max_workers=5) as executor:
        rows.extend(executor.map(gram_row, tasks))
    return rows


def jet_constants():
    return {1: 2/arb(1).exp()/Z,
            **{m: absolute_bump([arb(1)], m)/Z for m in (2,4)}}


def cosine_moment(degree, z):
    tail = arb(0, (end_bound(0)*abs(z.imag).exp()).upper())
    return (2*quad(lambda x, _: bump(x)*x**degree*(z*x).cos(),
                   0, cut, ctx.prec-26)+acb(tail, tail))/Z


def polynomial_bump_norm(coefficients, order):
    polynomials = [X**(2*j) for j in range(len(coefficients))]
    for m in range(order):
        polynomials = [p.derivative()*D**2+p*(4*m*X*D-2*X) for p in polynomials]
    mids = [a.mid() for a in coefficients]
    numerator = sum((fmpq_poly(p)*a.fmpq() for p,a in zip(polynomials,mids)), fmpq_poly())
    # Denominator and normalized bump are positive on the open interval.
    roots = sorted(r.real for r, _ in numerator.numer().complex_roots()
                   if r.imag.is_zero() and r.real > 0 and r.real < cut)
    derivative_caps = [sum(abs(c) for c in p)
                       for p in polynomials]
    size = sum(abs(c)*d for c,d in zip(mids,derivative_caps))*derivative_cap(order)
    coefficient_error = 2*sum(c.rad()*d for c,d in zip(coefficients,derivative_caps))*derivative_cap(order)
    tail = sum(abs(c)*d for c,d in zip(mids,derivative_caps))*polynomial_bump_tail(order)
    poly_coefficients = [acb(c) for c in numerator]
    integral, left = arb(0), arb(0)
    for root in roots + [cut]:
        right = root.lower()
        witness = numerator(((left+right)/2).mid().fmpq())
        assert witness != 0 and left < right
        integral += (1 if witness > 0 else -1)*quad(
            lambda x, _: bump(x)*polynomial_value(poly_coefficients, x)/(1-x*x)**(2*order),
            left, right, 155).real
        coefficient_error += 2*(root.upper()-right)*size
        left = root.upper()
    return (2*integral+arb(0, (coefficient_error+tail).upper()))/Z


def derivative_cap(order):
    if order == 0:
        return arb(1)
    return (2*order/arb(1).exp())**(2*order)


def polynomial_bump_tail(order):
    v = 1/enddelta
    assert v > 2*order
    return 2*(1-cut)*v**(2*order)*(-v).exp()


def optimized_peak(heights):
    z = points(1)[0]
    u, v = (cosine_moment(j,z) for j in (0, 2))
    matrix = arb_mat([[u.real, v.real],[u.imag, v.imag]])
    coeff = matrix.solve(arb_mat([[1],[0]])).entries()
    residual = u*coeff[0]+v*coeff[1]-1
    assert abs(residual) < arb("1e-50")
    j0,j2 = (polynomial_bump_norm(coeff, m) for m in (0,2))
    r = (6*(j0+j2)-arb(3)/4).sqrt()
    n, _, _ = exact_cutoff(dyadic_ceiling(r))
    return dict(basis="psi1 * (c0+c1*x^2)", coefficients=coeff, J0=j0, J2=j2,
                R_sqrt=r, count=2*n, radius_below_first_zero=r<heights[0],
                first_zero=heights[0], residual=arb(0, abs(residual).upper()))


def dyadic_ceiling(r):
    lo, hi = (r.lower()*1024).ceil(), (r.upper()*1024).ceil()
    assert lo == hi
    return lo/1024


def archived_rows():
    result = {}
    case = 0
    for line in ARCHIVE.read_text().splitlines():
        cols = line.split(" | ")
        if cols[0] == "peak":
            case += 1
            result[case] = dict(J0=arb(cols[4]), J2=arb(cols[5]), R=arb(cols[7]), LB=[])
        elif cols[0] == "benchmark":
            row = result[int(cols[1])]
            row.update(theta=arb(cols[5]), count=int(cols[3]), UB=int(cols[9]))
        elif cols[0] == "channel":
            result[int(cols[1])]["LB"].append(int(cols[-1]))
    assert len(result) == len(TARGETS)
    return result


def exp_a(heights, peaks, archive):
    rows = []
    for i, (_, _, (j0,j2), old, _) in enumerate(peaks, 1):
        zs = points(i)
        R = dyadic_ceiling(old)
        assert j0.overlaps(archive[i]["J0"]) and j2.overlaps(archive[i]["J2"])
        assert R == archive[i]["R"]
        budget = j0+j2
        sqrt_r = (6*budget-arb(3)/4).sqrt()
        cosh_r = (2*(arb(1)/2).cosh()*budget-arb(3)/4).sqrt()
        sqrt_dyadic, cosh_dyadic = map(dyadic_ceiling, (sqrt_r, cosh_r))
        sqrt_n, t, _ = exact_cutoff(sqrt_dyadic)
        cosh_n, _, _ = exact_cutoff(cosh_dyadic)
        assert nzeros(sqrt_r) == nzeros((sqrt_r**2-arb(1)/4).sqrt()) == sqrt_n
        assert nzeros(cosh_r) == nzeros((cosh_r**2-arb(1)/4).sqrt()) == cosh_n
        n, _, theta = exact_cutoff(R)
        assert 2*n == archive[i]["count"] and theta.overlaps(archive[i]["theta"])
        if sqrt_n <= len(heights):
            used = heights[:sqrt_n]
            jensen = [jensen_bound(z,used,arb(1))/ln10 for z in zs]
        else:
            jensen = [density_jensen(z,sqrt_n,t,heights,arb(1500))[0]/ln10 for z in zs]
        critical = critical_bandwidth(zs[0], used) if i <= 3 else None
        row = dict(case=i, J0=j0, J2=j2, R_old=R, old_count=2*n,
                   R_sqrt=sqrt_r, R_sqrt_dyadic=sqrt_dyadic, sqrt_count=2*sqrt_n,
                   collapse=arb(n)/sqrt_n, log10_jensen=jensen, A_crit=critical,
                   R_cosh=cosh_r, R_cosh_dyadic=cosh_dyadic, cosh_count=2*cosh_n)
        print_row("A", row)
        rows.append(row)
    opt = optimized_peak(heights)
    print_row("A smooth unit peak", opt)
    return dict(rows=rows, smooth_peak=opt)


class ShiftedBasis:
    def __init__(self, zs, width, layout, constants):
        self.zs = zs
        self.w = arb(width)
        self.layout = layout
        self.offsets = [0]*len(zs)
        if layout == "split":
            self.offsets[0] = 2*width
        self.least_A = 2*width+max(self.offsets)
        self.components = []
        self.prepared = {}
        self.constants = constants
        for z in zs:
            t, eta = z.real, z.imag
            if layout == "weighted":
                self.components.append(((z, z.conjugate()), eta, t+eta))
            else:
                self.components.append(((t,), arb(0), t))

    def prepare(self, u, real_spectrum=False):
        values = []
        for carrier, _, _ in self.components:
            pairs = []
            for frequency in carrier:
                lower, upper = u-frequency, u+frequency
                bits = (ctx.prec//2 if real_spectrum else None)
                pairs.append((lower, upper, seed(self.w,lower,bits), seed(self.w,upper,bits)))
            values.append(pairs)
        return values

    def evaluate(self, a, prepared):
        entries = []
        for offset, (_, eta, _), pairs in zip(self.offsets, self.components, prepared):
            c = a-self.w-offset
            if self.layout == "weighted":
                lower, upper, s1, s2 = pairs[0]
                p = ((c*lower).cos()*s1+(c*upper).cos()*s2)/2
                lower, upper, s1, s2 = pairs[1]
                q = ((c*lower).cos()*s1+(c*upper).cos()*s2)/2
                scale = (eta*c).cosh()
                entries.extend(((p+q)/(2*scale), (q-p)/(2*I*scale)))
            else:
                lower, upper, s1, s2 = pairs[0]
                entries.extend((((c*lower).cos()*s1+(c*upper).cos()*s2)/2,
                                ((c*upper).sin()*s2-(c*lower).sin()*s1)/2))
        return entries

    def solve(self, a, targets):
        positive = [self.evaluate(a, self.prepared[j]) for j in range(len(self.zs))]
        matrix = arb_mat([v for row in positive
                          for v in ([x.real for x in row], [x.imag for x in row])])
        rhs = arb_mat([v for j in range(len(self.zs))
                       for v in ([target[j].imag for target in targets],
                                 [-target[j].real for target in targets])])
        solution = matrix.solve(rhs)
        error = matrix*solution-rhs
        reflection = arb_max([abs(error[j,i])+abs(error[j+1,i])
                              for j in range(0, matrix.nrows(), 2)
                              for i in range(solution.ncols())])
        assert reflection < arb("1e-50"), reflection
        functions = [[solution[j,i] for j in range(solution.nrows())]
                     for i in range(solution.ncols())]
        masses, jets = [], []
        weighted_mass = [(eta*a).cosh()/(eta*(a-self.w-offset)).cosh()
                         if self.layout == "weighted" else arb(1)
                         for offset, (_, eta, _) in zip(self.offsets,self.components)]
        weighted_jets = [v*(1+freq**2+2*freq*self.constants[1]/self.w+self.constants[2]/self.w**2)
                         for v, (_, _, freq) in zip(weighted_mass,self.components)]
        for channel in functions:
            terms = [abs(channel[j])+abs(channel[j+1]) for j in range(0,len(channel),2)]
            masses.append(sum(a*b for a,b in zip(terms,weighted_mass)))
            jets.append(sum(a*b for a,b in zip(terms,weighted_jets)))
        return functions, masses, jets, reflection, matrix

    def prepare_targets(self):
        self.prepared = {j: self.prepare(z) for j,z in enumerate(self.zs)}


def sharp_decision(value):
    if value < eps:
        return True
    assert value > eps, value
    return False


def packet_search(zs, heights, s4, theta, constants, layout, width, need_strip, need_spectrum):
    model = ShiftedBasis(zs, width, layout, constants)
    model.prepare_targets()
    q = len(zs)
    targets = [[acb(int(i==j)) for j in range(q)] for i in range(q)]
    answers = {}
    criteria = {"jet"} | ({"strip"} if need_strip else set()) | ({"spectrum"} if need_spectrum else set())
    spectral_inputs = {}
    previous = {}
    min_eta = min(z.imag for z in zs)
    for a in range(model.least_A, 10001):
        try:
            coefficients, masses, jets, residual, matrix = model.solve(a, targets)
        except ZeroDivisionError:
            # A singular midpoint is not evidence of exact singularity.
            raise ArithmeticError(f"Uncertified basis conditioning for {layout} at A={a}")
        jets_sq = sum(v**2 for v in jets)
        values = {"jet": jets_sq*s4}
        if need_strip and "strip" not in answers:
            values["strip"] = (a*min_eta/2).cosh()**2*values["jet"]
        head = arb(0)
        tested = 0
        if need_spectrum and "spectrum" not in answers:
            spec_tail = jets_sq*theta
            spec = spec_tail
            if not spec > eps:
                for j,gamma in enumerate(heights):
                    if j not in spectral_inputs:
                        spectral_inputs[j] = model.prepare(acb(gamma), True)
                    data = model.evaluate(a,spectral_inputs[j])
                    head += 2*sum(square_abs(sum(c*v for c,v in zip(row,data))) for row in coefficients)
                    tested += 1
                    spec = head+spec_tail
                    if spec > eps:
                        break
            values["spectrum"] = spec
        for key,value in values.items():
            if key not in criteria or key in answers:
                continue
            assert value.is_finite(), f"{layout} w={width} A={a} {key} nonfinite: head={head} jets={jets}"
            if sharp_decision(value):
                inv = matrix.inv()
                cond = (arb_max(sum(abs(matrix[i,j]) for j in range(2*q)) for i in range(2*q))*
                        arb_max(sum(abs(inv[i,j]) for j in range(2*q)) for i in range(2*q)))
                hit = dict(A=a, L1_bound=masses, M_bound=jets, value=value,
                           previous_failure_bound=previous.get(key),
                           readout_residual=arb(0,residual.upper()), condition_inf=cond)
                if key == "spectrum":
                    assert tested == len(heights)
                    hit.update(head=head, tail_bound=spec_tail, terms=tested)
                answers[key] = hit
            else:
                previous[key] = value
        if answers.keys() == criteria:
            return answers
    raise ArithmeticError(f"Packet radius exceeded search limit: {zs} {layout} {width}")


def packet_case(task):
    i, bits = task
    initial_state(bits)
    zs = points(i)
    constants = jet_constants()
    heights = isolated(1070)[:1069]
    count, _, theta = exact_cutoff(1500)
    s4 = fourth_head(heights)+actual_tail_interval(arb(1500), count)
    nub = archived_rows()[i]["UB"]
    needed_strip = i in (1,5,9)
    main = packet_search(zs,heights,s4,theta,constants,"unweighted",1,needed_strip,True)
    weighted = packet_search(zs,heights,s4,theta,constants,"weighted",1,needed_strip,len(zs)==1)
    widths = dict(weighted_w1=weighted)
    if len(zs) == 2:
        widths["unweighted_w2"] = packet_search(zs,heights,s4,theta,constants,"unweighted",2,False,False)
        widths["split_w1"] = packet_search(zs,heights,s4,theta,constants,"split",1,False,False)
    lower = None
    if len(zs) == 1:
        t,e = zs[0].real, zs[0].imag
        lower = ((1+abs(t*t-e*e))*(s4/eps).sqrt()).asinh()/e
        assert lower < main["jet"]["A"]
    row = dict(case=i, unweighted_w1=main, alternatives=widths, A_min_two_jet=lower,
               support_ratio=arb(nub+2)/main["jet"]["A"])
    print_row("B", row)
    return encode(row)


def cosine_product(gammas, z):
    product = acb(1)
    for gamma in gammas:
        product *= (pi*z/(2*gamma)).cos()
    return product


def exp_c2(heights, constants, extended_heights=None):
    selected = (1,3,4,5)
    products = []
    count = len(heights)
    cutoff = arb(1500)
    tail_square = bpt(cutoff,count,2)/2
    infinite_bounds = {}
    for i in selected:
        z = points(i)[0]
        scale = (pi*z.real/2)**2
        assert scale/cutoff**2 < 1
        full = abs(cosine_product(heights,z))
        lower = full*(-scale*tail_square).exp()
        assert lower > 0
        infinite_bounds[i] = lower
    for window,k in zip(WINDOWS,COUNTS):
        product_row = dict(R=window,K=k,A_sum=sum(pi/(2*g) for g in heights[:k]),
                           C_abs={str(i):abs(cosine_product(heights[:k],points(i)[0])) for i in selected})
        print_row("C2 products", product_row)
        products.append(product_row)
    print_row("C2 infinite product lower bounds", {str(k):v for k,v in infinite_bounds.items()})

    seeds = []
    for i in (1,2,3):
        z = points(i)[0]
        model = ShiftedBasis([z],arb(1)/2,"unweighted",constants)
        model.prepare_targets()
        a = arb(1)
        # Evaluate both coordinate targets to bound every finite seed. For this
        # t=1 the infinite-product bound also bounds each finite product,
        # after checking each low prefix; the high factors have modulus <= 1.
        tail_lower = abs(cosine_product(heights,z))*(-(pi*z.real/2)**2*tail_square).exp()
        unit_vectors, _, unit_jets, unit_residual, _ = model.solve(a, [[acb(1)],[I]])
        jet_factor = 1+z.real**2+4*z.real*constants[1]+4*constants[2]

        def seed_certificate(product):
            target = 1/product
            coefficients = [target.real*x+target.imag*y
                            for x,y in zip(unit_vectors[0],unit_vectors[1])]
            mass = sum(abs(x) for x in coefficients)
            residual = (abs(target.real)+abs(target.imag))*unit_residual
            assert residual < arb("1e-50")
            return [coefficients], [mass], [mass*jet_factor], residual

        uniform_bound = sum(unit_jets)/tail_lower
        assert z.real > z.imag and z.real < heights[0]
        # For these parameters sin(real x) >= sinh(imag x) for all factors:
        # sin(u) >= (2/pi)*u for 0<=u<=pi/2, sinh(v)<=v*cosh(v_max).
        assert (2/pi)*z.real > z.imag*(pi*z.imag/(2*heights[0])).cosh()
        # Therefore |cos(u+iv)| <= 1 and finite |C_K| >= |C_infty|.

        product, support_sum = acb(1), arb(0)
        completed, old_k, next_limit = 0, 0, 1500
        all_heights = heights
        if extended_heights is not None:
            all_heights = extended_heights
            next_limit = int(all_heights[-1].lower().floor().unique_fmpz())
        prev = None
        minimum = None
        for window in range(7, 30001):
            if window > next_limit:
                next_limit = min(30000,2*next_limit)
                count_limit = nzeros(arb(next_limit))
                new = acb.zeta_zeros(completed+1, count_limit-completed)
                assert all(g.real == arb(1)/2 for g in new)
                fresh = [g.imag for g in new]
                assert all(g < h for g,h in zip([all_heights[-1],*fresh],fresh))
                all_heights = [*all_heights[:completed], *fresh]
            R = arb(window)
            k = bisect_right(all_heights, R)
            T = (R*R-arb(1)/4).sqrt()
            if k != old_k:
                for gamma in all_heights[old_k:k]:
                    product *= (pi*z/(2*gamma)).cos()
                    support_sum += pi/(2*gamma)
                coefficients, mass, jets, residual = seed_certificate(product)
                old_k = k
            elif prev is None:
                coefficients, mass, jets, residual = seed_certificate(product)
            completed = k
            assert k == 0 or all_heights[k-1] < R
            assert k == len(all_heights) or all_heights[k] > R
            # Non-RH geometric count: if a zero lies in the tiny shell use the
            # count at T rather than k, so the tail remains an upper bound.
            nT = bisect_right(all_heights,T)
            assert nT == 0 or all_heights[nT-1] < T
            assert nT == len(all_heights) or all_heights[nT] > T
            # BPT requires T>=2pi, which holds from the first scanned integer 7.
            theta = bpt(T,nT)
            score = jets[0]**2*theta
            if sharp_decision(score):
                assert nzeros(R) == k and nzeros(T) == nT
                assert jets[0] < uniform_bound
                minimum = dict(case=i,R=window,K=k,A_sum=support_sum,A_cos=1+support_sum,
                               C_abs=abs(product), coefficients=coefficients[0],L1_bound=mass[0],
                               M_bound=jets[0], certified_value=score,previous_value=prev,
                               residual=arb(0,residual.upper()), C_infty_lower=tail_lower,
                               all_window_jet_bound=uniform_bound)
                break
            prev = score
        assert minimum is not None, i
        print_row("C2 minimal integer windows", minimum)
        seeds.append(minimum)
    return dict(products=products, infinity={str(k):v for k,v in infinite_bounds.items()},
                inverse_square_tail=tail_square,seeds=seeds)


def pow_depth(T, count, D_value, log_jet, offset):
    """Smallest N>=0 for the given BPT bound, evaluated entirely in log space."""
    log_T = T.log()
    log_D_twice = 2*D_value.log()
    components = bpt_components(T,count)
    scale, log_scale, boundary, slope, intercept = components
    # AM-GM on scale*log_scale/(p-1) and slope*(p-1) bounds the
    # whole bracket below. Its derivative is at most slope.
    lower = 2*(scale*log_scale*slope).sqrt()+boundary+slope+intercept
    monotonic = (lower > 0 and log_D_twice-4*log_T+4*slope/lower < 0)

    def log_score(n):
        p = 4*(n+offset)
        bracket = bpt_bracket(components,arb(p))
        assert bracket > 0
        return (n+1)*log_D_twice+2*log_jet+(2*bracket).log()-p*log_T

    threshold = eps.log()
    if log_score(0) < threshold:
        return dict(N=0,log10_at=log_score(0)/ln10,log10_before=None)
    assert log_score(0) > threshold
    hi, lo = 1, 0
    while log_score(hi) > threshold:
        lo, hi = hi, 2*hi
    assert log_score(hi) < threshold
    if not monotonic:
        # On finite small-depth intervals certify every predecessor directly.
        assert hi <= 10000, (str(T), str(lower), hi)
        for n in range(1,hi+1):
            v = log_score(n)
            if v < threshold:
                return dict(N=n,log10_at=v/ln10,log10_before=log_score(n-1)/ln10)
            assert v > threshold
    while lo+1 < hi:
        mid = (lo+hi)//2
        value = log_score(mid)
        if value < threshold:
            hi = mid
        else:
            assert value > threshold
            lo = mid
    return dict(N=hi,log10_at=log_score(hi)/ln10,log10_before=log_score(lo)/ln10)


def exp_d1(heights, peaks, archive):
    rows = []
    for i,(_,_,(j0,j2),old,_) in enumerate(peaks,1):
        zs = points(i)
        R = dyadic_ceiling(old)
        n,T,theta = exact_cutoff(R)
        j0k,j2k = coarse_killer(zs,R,n,heights,arb(1500))
        log_jets = [b+(1+(a-b).exp()).log() for a,b in zip(j0k,j2k)]
        top = arb_max(log_jets)
        log_sum = top+sum((x-top).exp() for x in log_jets).log()
        log_frozen_sum = arb(3).log()+log_sum
        log_c = 2*log_frozen_sum+theta.log()
        log_c += (1+4*len(zs)*(-log_c).exp()).log()
        old_ub = smallest_depth_for_log(log_c,10,True)[1]
        assert old_ub == archive[i]["UB"]
        computed_lb = [smallest_depth_for_log(
            2*(arb(3).log()+density_jensen(z,n,T,heights,arb(1500))[0])+theta.log(),10,False)
            for z in zs]
        assert computed_lb == archive[i]["LB"]
        common = {}
        for name, factor in (("frozen",arb(3)),("cosh",(arb(1)/2).cosh()),("real",arb(1))):
            common[name] = pow_depth(T,n,factor*(j0+j2),log_frozen_sum,2)
        row = dict(case=i, N_UB_cycle8=old_ub,N_LB_jet=computed_lb,
                   log10_J_tot=log_frozen_sum/ln10,higher_power=common)
        print_row("D1",row)
        rows.append(row)
    return rows


def evaluate_gram_function(a, z, heights, solution, u):
    p = cosine_pair(a,z,u)
    return -p.imag*solution[0]+p.real*solution[1]+sum(
        cosine_pair(a,g,u)*c for g,c in zip(heights,solution[2:]))


def exp_d2(heights, peak_1, initial_bits):
    from concurrent.futures import ProcessPoolExecutor
    tasks = [(R,key,initial_bits,ctx.prec,encode(peak_1)) for R in (403,500)
             for key in ("L2","smooth","smooth_interior")]
    with ProcessPoolExecutor(max_workers=6) as executor:
        return list(executor.map(d2_case,tasks))


def decode_ball(w):
    mid,rad,exponent = (int(x) for x in w["arb"])
    result = arb(mid,rad)*arb(10)**exponent
    return result


def d2_case(task):
    R, kind, gram_bits, base_bits, raw_peak = task
    initial_state(base_bits)
    _, h, budgets, _, cs = raw_peak
    h = decode_ball(h)
    j0,j2 = map(decode_ball,budgets)
    coeff = [decode_ball(c["re"]) for c in cs]
    k = COUNTS[WINDOWS.index(R)]
    n,T,theta = exact_cutoff(R)
    hn,HT,_ = exact_cutoff(1500)
    assert n == k
    d_real = j0+j2
    hi_zeros = isolated(1069)
    powers = [(polynomial_value(coeff,arb(g)**2).real*seed(h,acb(g)).real)**2
              for g in hi_zeros[k:]]
    assert all(x < 1 for x in powers)
    assert d_real/(1+HT**2) < 1
    proxy = smallest_depth_for_log(
        2*(arb(3).log()+jensen_bound(points(1)[0],hi_zeros[:k],arb(1)))+theta.log(),10,False)
    smooth = kind != "L2"
    bits = gram_bits
    while bits <= 10000:
        try:
            with ctx.workprec(bits):
                z = points(1)[0]
                zs = gram_zeros(bits)[:k]
                delta = arb(1)/64 if smooth else arb(0)
                interior_margin = arb(1)/4096 if kind == "smooth_interior" else arb(0)
                a = 1-delta-interior_margin
                target = 1/seed(delta,z,base_bits-24) if smooth else acb(1)
                norm_q, residual_q, vector_q, _ = gram_system(a,z,zs,acb(1))
                if smooth:
                    norm_p, residual_p, vector_p, _ = gram_system(a,z,zs,I)
                    cross = vector_q[1].intersection(vector_p[0])
                    norm = (target.real**2*norm_q**2 + 2*target.real*target.imag*cross
                            +target.imag**2*norm_p**2).sqrt()
                    residual = abs(target.real)*residual_q+abs(target.imag)*residual_p
                else:
                    norm, residual = norm_q, residual_q
                evaluation_heights = [u.intersection(v) for u,v in zip(
                    isolated(1069)[k:],hi_zeros[k:])]
                q_values = [evaluate_gram_function(a,z,zs,vector_q,g) for g in evaluation_heights]
                if smooth:
                    p_values = [evaluate_gram_function(a,z,zs,vector_p,g) for g in evaluation_heights]
                    evaluated = [target.real*u+target.imag*v for u,v in zip(q_values,p_values)]
                else:
                    evaluated = q_values
                assert all(x.is_finite() and x.rad() < arb("1e-35")*(1+abs(x))
                           for x in evaluated), "spectral evaluation radius"
                assert norm > 0
                break
        except (ZeroDivisionError, AssertionError) as exc:
            print(f"D2 R={R} {kind} retry at {bits}: {exc}", flush=True)
            bits += 768
    else:
        raise ArithmeticError((R,kind))
    l1 = (2*a).sqrt()*norm
    if smooth:
        smooth_factors = [seed(delta,acb(g),base_bits//2).real for g in hi_zeros[k:]]
        evaluated = [x*y for x,y in zip(evaluated,smooth_factors)]
    weights = [2*x*x for x in evaluated]
    ub = pow_depth(T,n,d_real,l1.log(),1)
    sm_ub = None
    if smooth:
        b2 = jet_constants()[2]
        sm_ub = pow_depth(T,n,d_real,(l1*(1+b2/delta**2)).log(),2)
    sandwiches = []
    smallest = None
    for N in range(ub["N"]+2):
        b_exponent = N+1
        terms = [w*u**b_exponent for w,u in zip(weights,powers)]
        head = sum(terms)
        tail = (2*l1.log()+2*b_exponent*d_real.log()+bpt_log(HT,hn,4*b_exponent)).exp()
        upper = head+tail
        is_pass = upper < eps
        sandwiches.append(dict(N=N,first_zero_lower=terms[0],head=head,tail_upper=tail,
                               remainder_enclosure=head+cap(tail)))
        if is_pass and smallest is None:
            smallest = N
        if smallest is not None and N == smallest+1:
            break
    assert smallest is not None, f"no certified remainder at {R=} {kind=}, {ub=}"
    lower_fail = max((row["N"] for row in sandwiches if row["head"] >= eps), default=-1)
    exact = smallest if lower_fail == smallest-1 else None
    row = dict(R=R,K=k,killer=kind,core_A=a,L2_core=norm,L1_bound=l1,
               gram_residual=arb(0,residual.upper()),first_surviving_zero=hi_zeros[k],
               N_LB_jet=proxy,N_UB_pow=ub,N_UB_pow_smooth=sm_ub,N_actual=exact,
               N_bracket=[lower_fail+1,smallest], support_radius=a+delta,
               strict_chain=exact is not None and exact<ub["N"]<proxy,
               sandwiches=sandwiches)
    print_row("D2", {k:v for k,v in row.items() if k!="sandwiches"}, gram_bits=bits)
    for detail in sandwiches:
        print_row(f"D2 R={R} {kind}",detail)
    return encode(row)


def load_extended_ordinates(archive, heights):
    extended = [decode_ball(x) for x in json.loads(archive.read_text())]
    assert all(x.overlaps(y) for x,y in zip(heights,extended))
    assert all(x < y for x,y in zip(extended,extended[1:]))
    assert nzeros(extended[-1].upper()) == len(extended)
    return extended


def main():
    from concurrent.futures import ProcessPoolExecutor

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prec", type=int, required=True)
    parser.add_argument("--gram-prec", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sections", default="A,B,C1,C2,D1,D2")
    parser.add_argument("--c2-zeros", type=Path,
                        help="optional outward FLINT ordinate archive from continuous_c2.py")
    args = parser.parse_args()
    sections = set(args.sections.split(","))
    assert __version__ == "0.9.0"
    initial_state(args.prec)
    print(f"python-flint={__version__} prec={args.prec} gram_prec_initial={args.gram_prec}",flush=True)
    constants = jet_constants()
    h = arb(1500)
    all_heights = isolated(1070)
    assert all_heights[1068] < h < all_heights[1069]
    count, _, theta = exact_cutoff(h)
    assert count == 1069
    heights = all_heights[:count]
    s4 = fourth_head(heights)+actual_tail_interval(h,count)
    shared = dict(Z1=Z,B1=constants[1],B2=constants[2],B4=constants[4],N_positive_1500=count,
                  first_zero=heights[0],last_zero=heights[-1],next_zero=all_heights[-1],
                  S4_head=fourth_head(heights),S4_gen=s4,theta_R1500=theta)
    print_row("Shared", shared)
    results = dict(shared=encode(shared),heights=encode(heights))
    archive = archived_rows()
    peaks = [peak(points(i)) for i in range(1,len(TARGETS)+1)] if sections & {"A","D1","D2"} else []
    if "A" in sections:
        results["A"] = encode(exp_a(heights,peaks,archive))
    if "D1" in sections:
        results["D1"] = encode(exp_d1(heights,peaks,archive))
    if "C2" in sections:
        extended = load_extended_ordinates(args.c2_zeros,heights) if args.c2_zeros else None
        if extended is not None:
            print(f"C2 extended FLINT isolation input: {args.c2_zeros}, {len(extended)} ordinates",flush=True)
        results["C2"] = encode(exp_c2(heights,constants,extended))
    if "B" in sections:
        with ProcessPoolExecutor(max_workers=5) as executor:
            results["B"] = list(executor.map(packet_case,[(i,args.prec) for i in range(1,10)]))
    if "C1" in sections:
        results["C1"] = run_gram(args.gram_prec)
    if "D2" in sections:
        results["D2"] = exp_d2(heights,peaks[0],args.gram_prec)
    args.output.write_text(json.dumps(results,ensure_ascii=False,indent=2)+"\n")
    print(f"Wrote {args.output}",flush=True)


if __name__ == "__main__":
    main()
