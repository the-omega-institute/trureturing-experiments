"""Recompute the two wall brackets and the fixed-phase gaps at six zeta zeros."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
from math import factorial, isqrt, prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
CROSS = "ch39-two-fixed-mass-prime-clock-cross-action.py"
CROSS_HASH = "9759ee7e80fedcdaa5a9118a95d30259171935cf6b23bdb78e3da72b5fdc689a"
FLOW = "ch39-two-fixed-mass-restoring-band-all-scale.py"
FLOW_HASH = "01a8c59465a1f62edcebd2b2d60af88aed35a6b63481316e7417ae70db591110"
LOW_ANGLE = ("2.166", "2.169")  # nanocycles
# label, multiplicity of 1, multiplicity at the other real part, other real part
CLASSES = (("identity", 19, 0, 0), ("transposition", 11, 8, -1), ("three-cycle", 7, 12, -0.5))
WALLS = (
    ("fivefold", ("18.21047", "18.215"), ("18.2104", "18.2151"),
     (("17.247", "17.252"), ("16.891", "16.897"), ("14.768", "14.777"))),
    ("trivial", ("29.15460", "29.15913"), ("29.1545", "29.1593"),
     (("10.773", "10.777"), ("9.385", "9.395"), LOW_ANGLE)),
)
RADIUS = "4e-5"
INNER_RADIUS = "93.49e-9"
GLOBAL_QUADRATIC = "0.0081858"
CURVATURE_LOWER = "4.2566196"
CURVATURE_UPPER = "33.888472"


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def shell_spectra():
    points = set()
    for x in range(isqrt(867) + 1):
        for y in range(isqrt(867 - x*x) + 1):
            remainder = 867 - x*x - y*y
            z = isqrt(remainder)
            if z*z == remainder:
                points.add((x, y, z))
    orbits = Counter(tuple(sorted(point)) for point in points)
    require(orbits == {(1, 5, 29): 6, (7, 17, 23): 6, (11, 11, 25): 3,
                       (13, 13, 23): 3, (17, 17, 17): 1}, "actual Berend shell")
    spectra = Counter()
    for perm in permutations(range(3)):
        remaining = set(points)
        cycles = Counter()
        while remaining:
            start = min(remaining)
            point = start
            period = 0
            while point in remaining:
                remaining.remove(point)
                point = tuple(point[i] for i in perm)
                period += 1
            require(point == start, "permutation action closes each cycle")
            cycles[period] += 1
        spectra[tuple(sorted(cycles.items()))] += 1
    require(spectra == {((1, 19),): 1, ((1, 3), (2, 8)): 3, ((1, 1), (3, 6)): 2},
            "cycle types of all six coordinate permutations")
    print("Berend shell: 19 points, orbit sizes 6, 6, 3, 3, 1.")
    print("Cycle types: 19 fixed; 3 fixed and 8 pairs; 1 fixed and 6 triples.")


@lru_cache(maxsize=16)
def orbit_size(equalities):
    lengths = [1]
    for equal in equalities:
        if equal:
            lengths[-1] += 1
        else:
            lengths.append(1)
    return 120 // prod(map(factorial, lengths))


def winding_bins(limit):
    """Bin by 5q_* and reduce the fivefold phase to three real coefficients."""
    rows = [[0, 0, 0, 0] for _ in range(7*limit*limit + 1)]
    squares = [n*n for n in range(limit + 1)]
    signed = [n*n*(-1 if n % 2 else 1) for n in range(limit + 1)]
    count = 0
    for j in range(1, limit + 1):
        for z in range(j + 1):
            for y in range(z + 1):
                subtotal = y + z + j
                sumsq = squares[y] + squares[z] + squares[j]
                signed_pairs = signed[y] + signed[z] + signed[j]
                signed_pairs += signed[z-y] + signed[j-y] + signed[j-z]
                for x in range(y + 1):
                    total = x + subtotal
                    length = 5*(squares[x] + sumsq) - total*total
                    signed_length = signed_pairs + signed[x] + signed[y-x] + signed[z-x] + signed[j-x]
                    size = orbit_size((x == 0, x == y, y == z, z == j))
                    count += size
                    residue = total % 5
                    row = rows[length]
                    row[0] += size*length
                    row[1 + min(residue, 5-residue)] += size*signed_length
    require(count == (limit + 1)**5 - limit**5 - 1, "total number of winding representatives")
    return rows


def check_small_winding_bins():
    limit = 3
    rows = winding_bins(limit)
    direct = [[0, 0, 0, 0] for _ in rows]
    for w in product(range(limit + 1), repeat=5):
        if min(w) != 0 or max(w) == 0:
            continue
        total = sum(w)
        length = 5*sum(n*n for n in w) - total*total
        harmonic = w[2] - w[3]
        residue = total % 5
        direct[length][0] += 10*harmonic**2
        direct[length][1 + min(residue, 5-residue)] += 10*harmonic**2*(-1 if harmonic % 2 else 1)
    require(direct == rows, "orbit formula checked by direct ordered enumeration")


def wall_curvatures(pi, lam, moments):
    limit = 140
    rows = winding_bins(limit)
    plain, fivefold, trivial = arb(0), arb(0), arb(0)
    root_five = arb(5).sqrt()
    cos_1 = (root_five - 1)/4
    cos_2 = -(root_five + 1)/4
    require(sum(row[0] > 0 for row in rows) == 32556, "nonempty squared-length bins")
    for length, (unsigned, integral, first, second) in enumerate(rows):
        if unsigned:
            weight = arb(625)/(10*length**4)
            plain += weight*unsigned
            fivefold += weight*(integral + first*cos_1 + second*cos_2)
            trivial += weight*(integral + first + second)

    k = 3/(2*root_five*pi**6)
    tail = arb(40)/limit**2 + arb(10)/limit**4
    attenuation = lam**2*pi**2*(arb(5)*limit**2/4)/3
    fermion, light, heavy = moments
    for (label, endpoints, _, _), phased in zip(WALLS, (fivefold, trivial), strict=True):
        low = k*((light + heavy*(1-attenuation))*plain - fermion*(phased+tail))
        high = k*((light+heavy)*(plain+tail) - fermion*(phased-tail))
        require(arb(endpoints[0]) < low < high < arb(endpoints[1]), f"{label} wall curvature")
        print(f"{label}: S={plain.str(20)}, signed S={phased.str(20)}")
        print(f"  F''(0) enclosed by {low.str(20)} and {high.str(20)}")


def moments_and_remainder(source, pi, lam):
    fermions, scalars = source["FERMIONS"], source["SCALARS"]
    fermion = 8*sum(dim*q*q for q, dim in fermions)
    light = sum(dim*n*q*q for q, dim, n, m in scalars if m == 0)
    heavy = sum(dim*n*q*q for q, dim, n, m in scalars if m > 0)
    fourth = 8*sum(dim*q**4 for q, dim in fermions)
    fourth += sum(dim*n*q**4 for q, dim, n, _ in scalars)
    require((fermion, light, heavy, fourth) == (960, 60, 1194, 40518), "tower moments")
    require(source["M"] == 2*10**16 and {m for _, _, _, m in scalars} == {0, 10**9},
            "physical scale and scalar masses")

    root_five = arb(5).sqrt()
    cutoff = 10**6
    k = 3/(2*root_five*pi**6)
    outer = k*(fermion + light + heavy)*(arb(320)/cutoff**2 + arb(80)/cutoff**4)
    inner = (48*fourth/(root_five*pi**4))*(20*(1 + arb(cutoff).log()) + 10*arb(3).zeta())
    difference = inner*arb(INNER_RADIUS)**2 + outer
    wide_difference = inner*arb(RADIUS)**2 + outer
    require(difference < arb("2.46e-8") and wide_difference < arb("0.00441"),
            "narrow and wide curvature variation")
    finite, full_upper, q_max, _ = source["winding_bounds"](12)
    finite, full_upper, q_max = (arb(x.numerator)/x.denominator for x in (finite, full_upper, q_max))
    curvature_floor = k*((light + heavy*(1-lam**2*pi**2*q_max/3))*finite - fermion*full_upper)
    require(curvature_floor-wide_difference > arb("4.2522"), "wide curvature lower bound")
    require(curvature_floor-difference > arb(CURVATURE_LOWER)
            and k*(fermion+light+heavy)*full_upper < arb(CURVATURE_UPPER), "uniform curvature bounds")
    return (fermion, light, heavy), difference


def normalized_force(t, pi, lam, a, b, other):
    s = 2*(pi*t).sin()/lam
    ratio = arb(b)/a*((other-1)*s).exp()
    mean = (1+other*ratio)/(1+ratio)
    variance = (1-other)**2*ratio/(1+ratio)**2
    return 2*pi*lam*(pi*t).cos()*mean/t, variance


def brackets(pi, lam, difference):
    restoring_force = 2*pi*lam
    radius, inner_radius = map(arb, (RADIUS, INNER_RADIUS))
    require(arb(GLOBAL_QUADRATIC)*radius > restoring_force
            and arb("4.2522")*inner_radius > restoring_force, "outer circle excluded")
    require((arb(12)/7).log() < arb(2)/3, "three-cycle log derivative ratio decreases")
    restoring_left, restoring_right = arb("9.27e-9"), arb("73.82e-9")
    for label, a, b, other in CLASSES:
        require(normalized_force(restoring_right, pi, lam, a, b, other)[0] < arb(CURVATURE_LOWER),
                f"{label} upper radius bound for every stable connection")
    _, a, b, other = CLASSES[0]
    require(normalized_force(restoring_left, pi, lam, a, b, other)[0] > arb(CURVATURE_UPPER),
            "identity lower radius bound for every stable connection")
    for label, center, nearby, intervals in WALLS:
        curvature_lo, curvature_hi = map(arb, nearby)
        require(curvature_lo < arb(center[0])-difference and arb(center[1])+difference < curvature_hi,
                f"{label} interval has slack for a stable neighborhood")
        for (name, a, b, other), (left, right) in zip(CLASSES, intervals, strict=True):
            lo, hi = arb(left)*arb("1e-9"), arb(right)*arb("1e-9")
            force_lo, variance_lo = normalized_force(lo, pi, lam, a, b, other)
            force_hi, _ = normalized_force(hi, pi, lam, a, b, other)
            require(0 < lo < hi < inner_radius, "bracket inside the narrow interval")
            require(force_lo > curvature_hi and force_hi < curvature_lo, f"{label} {name} signs")
            if arb(b)*((other-1)*2*(pi*lo).sin()/lam).exp() < a:
                variance_bound = variance_lo
            else:
                variance_bound = (1-other)**2*arb(1)/4
            require(curvature_lo-(2*pi)**2*variance_bound > 6
                    and curvature_hi+2*pi**2*lam < 34, f"{label} {name} two-sided convexity")
            if label == "trivial" and name == "three-cycle":
                require(arb("1.874e-9") < lo < hi < restoring_left, "counterexample to restoring-band inclusion")
            else:
                require(restoring_left < lo < hi < restoring_right, "inside restoring exclusion band")
            print(f"{label} {name}: minimum radius in ({left}, {right}) nanocycles.")


def low_angle_flow(cross):
    # A single closed angle box in the full top band. Reuse the full-scale
    # time-tube proof and its validated full-tower forcing at a smaller angle.
    source = cross["checked_source"](FLOW, FLOW_HASH)
    flow = source["make_flow"]()
    lo, hi = (Fraction(angle)/10**9 for angle in LOW_ANGLE)
    require(0 < lo < hi < source["RIGHT"] and 23 < (arb(10**13)/flow.mu0).log(),
            "covered spectrum shift and complete physical time window")
    result, failure = source["certify"](flow, lo, hi)
    require(result is not None, f"low-angle tube: {failure}")
    cut, spread, gauge = result
    require(spread > arb("0.00114") and gauge > arb("11.09"), "low-angle all-scale lower bounds")
    print(f"Low-angle full top band: cut {cut.str(17)}, "
          f"spread > {spread.str(15)}, inverse coupling > {gauge.str(15)}.")


def finite_phase_gaps(cross, pi, lam):
    _, pairs, outer = (cross["checked_source"](*record) for record in cross["SOURCES"])
    omega = acb(-arb(1)/2, arb(3).sqrt()/2)
    spectra = ((19, 0, 0, 0), (11, 8, 0, 0), (7, 0, 6, 6))
    eigenvalues = (1, -1, omega, omega.conjugate())
    tau = lam**2
    for n, d, z in cross["isolated_clocks"](pairs, outer, pi):
        # Use the sine product to avoid subtracting nearly equal complex numbers.
        s = 2*(pi*abs(d)).sin()/lam
        argument = acb(0, 2*(pi*d).sin()/lam) * z * acb(0, pi*d).exp()
        gaps = []
        for (_, a, b, other), multiplicities in zip(CLASSES, spectra, strict=True):
            aligned = a*s.exp() + b*(other*s).exp()
            fixed = sum(m*(eigenvalue*argument).real.exp()
                        for m, eigenvalue in zip(multiplicities, eigenvalues, strict=True) if m)
            gap = tau*(aligned/fixed).log()
            require(gap > arb("3.19e-17"), f"strict fixed-to-free phase gap at {n}")
            gaps.append(gap.str(8))
        print(f"  {n} phase penalties in S3 order: " + ", ".join(gaps))


def main():
    ctx.prec, ctx.threads = 192, 1
    cross_path = HERE / CROSS
    require(sha256(cross_path.read_bytes()).hexdigest() == CROSS_HASH, "fixed public input SHA-256")
    cross = run_path(str(cross_path))
    source = cross["checked_source"](*cross["SOURCES"][0])
    pi, lam = arb.pi(), arb(1)/20_000_000
    shell_spectra()
    check_small_winding_bins()
    moments, difference = moments_and_remainder(source, pi, lam)
    wall_curvatures(pi, lam, moments)
    brackets(pi, lam, difference)
    low_angle_flow(cross)
    finite_phase_gaps(cross, pi, lam)


if __name__ == "__main__":
    main()
