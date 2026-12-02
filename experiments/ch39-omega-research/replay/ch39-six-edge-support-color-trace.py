"""Exact support and Arb replay of the unmarked six-edge flavor observable."""

from collections import Counter
from itertools import combinations, pairwise, permutations, product
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).resolve().parent
WORD = (724, 804, 296, 224, 504, 296)
CUTOFF = 804
RADIUS_SQUARED = 867
POLE = (17, 17, 17)
TARGET_ORDINALS = (991831665, 1939980794, 1665780304, 2852211511)
TOLERANCE = "0.001"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def cis(angle):
    sine, cosine = angle.sin_cos()
    return acb(cosine, sine)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def det(x, y):
    return sum(POLE[i] * (x[(i+1) % 3] * y[(i+2) % 3] -
                          x[(i+2) % 3] * y[(i+1) % 3]) for i in range(3))


def shell():
    leading = sorted(permutations((1, 5, 29))) + sorted(set(permutations((13, 13, 23))))
    sites = leading + [x for x in product(range(30), repeat=3)
                       if x not in leading and dot(x, x) == RADIUS_SQUARED]
    distances = [[sum((a-b)**2 for a, b in zip(x, y, strict=True))
                  for y in sites] for x in sites]
    require(len(sites) == 19 and sum(0 < q <= CUTOFF for row in distances for q in row) == 270,
            "original shell and adjacency support")
    return sites, distances


def numerator(x, y, q):
    """Integer numerator a+b sqrt(-3), up to a positive factor."""
    a = 51 * (RADIUS_SQUARED + dot(POLE, x) + dot(x, y) + dot(y, POLE))
    b = -det(x, y)
    divisor = gcd(a, b) * (-1 if q == 200 else 1)
    return a // divisor, b // divisor


def walk_numerator(path, sites, distances):
    a, b = 1, 0
    clocks = Counter()
    for i, j in pairwise(path):
        q = distances[i][j]
        c, d = numerator(sites[i], sites[j], q)
        a, b = a*c - 3*b*d, a*d + b*c
        divisor = gcd(a, b)
        a, b = a // divisor, b // divisor
        if q in (724, 804):
            clocks[q] += 1 if i < j else -1
    require(clocks == {724: 1, 804: -1}, f"clock address of {path}")
    return a, b


def verify_orbits(sites, distances):
    paths = [(i,) for i in range(len(sites))]
    for color in WORD:
        paths = [(*path, j) for path in paths for j, q in enumerate(distances[path[-1]])
                 if q == color]
    closed = {path for path in paths if path[0] == path[-1]}
    require(len(closed) == 12 and all(len(set(path[:-1])) == 6 for path in closed),
            "twelve closed walks with six distinct stations")

    point_index = {x: i for i, x in enumerate(sites)}
    expected = {
        32: ((0, 7, 2, 9, 12, 13, 0), (9782883, 851122)),
        1376: ((0, 7, 4, 17, 12, 13, 0), (12459, 374)),
    }
    for distance, (template, (real, imaginary)) in expected.items():
        orbit = set()
        for perm in permutations(range(3)):
            sign = (-1)**sum(perm[i] > perm[j] for i, j in combinations(range(3), 2))
            path = tuple(point_index[tuple(sites[i][j] for j in perm)] for i in template)
            require(walk_numerator(path, sites, distances) == (real, sign*imaginary),
                    f"reflection or clock mismatch for {path}")
            orbit.add(path)
        orbit_at_distance = {p for p in closed if distances[p[0]][p[2]] == distance}
        require(orbit_at_distance == orbit and len(orbit) == 6, f"orbit at {distance}")
    print("closed walks by two-step endpoint chord squared: 32 -> 6, 1376 -> 6")
    triangles = {(i, j, k, i) for i, j, k in product(range(len(sites)), repeat=3)
                 if (distances[i][j], distances[j][k], distances[k][i]) == (724, 804, 32)}
    triangle_products = Counter(walk_numerator(p, sites, distances) for p in triangles)
    require(triangle_products == {(816, 23): 3, (816, -23): 3},
            "exact conjugate products for the original six-face coefficient")
    print("raw pole numerators: 9782883 +/- 851122 sqrt(-3); 12459 +/- 374 sqrt(-3)")


def matrix_readout(sites, distances, clocks, gauge):
    """Multiply the dense matrices built directly from the spherical formula."""
    size = len(sites)
    radius = arb(RADIUS_SQUARED).sqrt()
    matrices = {q: acb_mat(size, size) for q in set(WORD)}
    for i, x in enumerate(sites):
        for j, y in enumerate(sites[i+1:], start=i+1):
            q = distances[i][j]
            if q not in matrices:
                continue
            real = RADIUS_SQUARED * (RADIUS_SQUARED + dot(POLE, x) + dot(x, y) + dot(y, POLE))
            phase = acb(real, -radius * det(x, y))
            clock = clocks.get(q, acb(1))
            if tuple(sorted(x)) != (1, 5, 29):
                clock = clock.conjugate()
            transport = phase / abs(phase) * clock * gauge[i] * gauge[j].conjugate()
            matrices[q][i, j] = transport
            matrices[q][j, i] = transport.conjugate()
    left = matrices[724] * matrices[804]
    projected = acb_mat([[left[i, j] if 0 < q <= CUTOFF else 0 for j, q in enumerate(row)]
                         for i, row in enumerate(distances)])
    right = matrices[296] * matrices[224] * matrices[504] * matrices[296]
    return tuple(sum(full[i, i] for i in range(size))/6
                 for full in (projected * right, left * right))


def angle_frequency(q):
    return (1-arb(q)/(2*RADIUS_SQUARED)).acos()


def normalized_real(a, b):
    return a / arb(a*a + 3*b*b).sqrt()


def check_matrix(sites, distances, amplitude, extra_amplitude, controls):
    order = tuple(reversed(range(len(sites))))
    relabeled = [sites[i] for i in order]
    relabeled_distances = [[distances[i][j] for j in order] for i in order]
    gauge = [cis(arb(i*i)/17) for i in order]
    for d, phase in controls:
        clocks = {724: phase * cis(2*arb.pi()*d), 804: phase}
        expected = cis(2*arb.pi()*d)
        for vertices, chords, phases in (
            (sites, distances, [acb(1)]*len(sites)),
            (relabeled, relabeled_distances, gauge),
        ):
            selected, all_walks = matrix_readout(vertices, chords, clocks, phases)
            require(abs(selected-amplitude*expected) < arb("1e-45"), "masked matrix identity")
            require(abs(all_walks-(amplitude+extra_amplitude)*expected) < arb("1e-45"),
                    "unmasked matrix identity")
    print("independent 19x19 Arb matrix products checked at", len(controls),
          "clock pairs in two labelings and gauges")


def flavor_window(amplitude, extra_amplitude, observed):
    model = run_path(str(HERE / "ch39-cp-ensemble-test.py"))
    flavor = model["flavor"]
    data = model["two"]["spectral_data"]()
    cp_polys = model["cp_data"](data, flavor["reference_matrix"]())
    reference = flavor["singlet"](11661)[1]
    a, b = [flavor["singlet_at"]({724: phase, 804: acb(1)})[1]
            for phase in (acb(1), acb(0, 1))]
    require(abs(a-normalized_real(816, 23)) < arb("1e-45") and abs(b) < arb("1e-45"),
            "original six-face coefficients")
    u0, j0 = model["two"]["probabilities"](reference, data)[0][0], model["cp_value"](reference, cp_polys)
    require(u0 > 0 and j0 > 0, "positive calibrated signed references")

    def coordinate(d):
        # Odd pole parity pairs each geometric phase with its conjugate; B=0 exactly.
        return a * amplitude * (2*arb.pi()*d).cos()

    def readings(c):
        u = model["two"]["probabilities"](c, data)[0]
        j = model["cp_value"](c, cp_polys, jet=True)
        return u, j

    lo = arb(".00121455315669750101")
    hi = arb(".00121455315669750104")
    center = coordinate(arb(0))
    lower = coordinate(hi)
    center_u, center_j = readings(center)
    lower_u, lower_j = readings(lower)

    # Check the whole relevant c interval by enclosing every derivative.
    for k in range(64):
        domain = (lower+(center-lower)*k/64).union(lower+(center-lower)*(k+1)/64)
        u, j = readings(domain)
        require(u[1] < 0 and j[1] < 0, f"strict monotonicity on subinterval {k}")
    eps = arb(TOLERANCE)
    require(abs(center_u[0]/u0-1) < eps and abs(center_j[0]/j0-1) < eps,
            "central flavor values")
    require(abs(lower_j[0]/j0-1) < eps, "signed J remains inside tolerance past the U boundary")
    for endpoint, sign in ((lo, -1), (hi, 1)):
        probability = readings(coordinate(endpoint))[0][0]
        require(sign*(probability/u0-1-eps) > 0, f"U tolerance crossing near {endpoint}")
    for ordinal, d in observed:
        require(abs(d) < arb(".00121"), f"actual ordinal {ordinal} outside strict window")
        u, j = readings(coordinate(d))
        require(abs(u[0]/u0-1) < eps and abs(j[0]/j0-1) < eps,
                f"actual ordinal {ordinal} failed the flavor readout")
        print(f"ordinal {ordinal}: d={d.str(17)}, U/U0-1={(u[0]/u0-1).str(12)}, "
              f"J/J0-1={(j[0]/j0-1).str(12)}")
    # The strict window includes both signs because the coordinate is even.
    for d in (arb("-.00121"), arb(".00121")):
        u, j = readings(coordinate(d))
        require(abs(u[0]/u0-1) < eps and abs(j[0]/j0-1) < eps,
                "closed strict interior window")
    for d in (arb(0), *(d for _, d in observed)):
        without_mask = a*(amplitude+extra_amplitude)*(2*arb.pi()*d).cos()
        require(without_mask > 1, "unmasked trace must miss the real six-face coordinate domain")
        normalized = without_mask / 2
        u, j = readings(normalized)
        require(abs(u[0]/u0-1) > eps, "averaging all twelve walks fails the U tolerance")
    print("original A", a.str(20), "B=0; masked amplitude", amplitude.str(20),
          "second orbit amplitude", extra_amplitude.str(20))
    print("reference c0, U0, J0", reference.str(20), u0.str(20), j0.str(20))
    print("strict half-width 0.00121; maximal centered half-width in", lo.str(23), hi.str(23))
    print("centered arc measure in", (2*lo).str(23), (2*hi).str(23))


def actual_clocks():
    cycle = 2*arb.pi()
    rate = (angle_frequency(804)-angle_frequency(724))/cycle
    for n in TARGET_ORDINALS:
        height = acb.zeta_zero(n).imag
        lower = height.lower() - arb(2)**-60
        upper = height.upper() + arb(2)**-60
        require(lower.zeta_nzeros() == n-1 and upper.zeta_nzeros() == n,
                f"total zeta counts at ordinal {n}")

        def hardy(t):
            phase = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
            return (cis(phase)*acb(arb(1)/2, t).zeta()).real

        require(hardy(lower)*hardy(upper) < 0, f"Hardy sign change at ordinal {n}")
        winding = (rate*height+arb(1)/2).floor().unique_fmpz()
        require(winding is not None, f"nearest-integer difference clock at ordinal {n}")
        yield n, int(winding)-rate*height


def main():
    sites, distances = shell()
    verify_orbits(sites, distances)
    ctx.prec, ctx.cap, ctx.threads = 256, 3, 1
    delta = acb(9782883, 851122*arb(3).sqrt()).arg()/(2*arb.pi())
    require(arb(".0238040228230981656") < delta < arb(".0238040228230981658"),
            "geometric phase in turns")
    print("geometric phase in turns", delta.str(22))
    amp = normalized_real(9782883, 851122)
    extra = normalized_real(12459, 374)
    observed = list(actual_clocks())
    controls = [(arb(0), acb(1)), (arb(1)/4, acb(0, 1)), (-arb(1)/3, cis(arb(2)))]
    controls.extend((d, cis(arb(k))) for k, (_, d) in enumerate(observed, start=1))
    check_matrix(sites, distances, amp, extra, controls)
    flavor_window(amp, extra, observed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the source replay checks.")
    main()
