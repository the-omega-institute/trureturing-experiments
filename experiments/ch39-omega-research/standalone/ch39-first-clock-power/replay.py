"""Replay the first visible clock modes and the two actual-zero flavor compressions."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
import json
from math import gcd
import sys

SITES = (14, 8, 7, 6)
POLE = SITES[0]
SOFT = {0, 3, 4}
ZERO = (0, 0)
ONE = (1, 0)
X = (1, 0)
Y = (0, 1)
MIX = (1, -1)
CHARGES = (-4, 2)
RADIUS_SQUARED = 867
DEFICIT_NUMERATOR = Q(23, 25*2**20)
DEFICIT_OFFSET = Q(1823, 60)
GRAM_BINS = (
    (),
    (79164649776018547114746344827,),
    (78976713806822045219190780366, 79165616124469926724257714927),
    (78671837523006435877920812156, 78982331081163686403340645257,
     79167467220854044217387473963),
)

# ff96ff0f: reference_self_match and assembly.hits, in units of 2**-52.
ZERO_WINDOWS = {
    2852211511: (4512085085374660267600152, 4512085085374660267600153),
    766838725799: (934484258580389246494100978, 934484258580389246494100979),
}


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def multiply(left, right):
    a, b = left
    c, d = right
    return a*c - 3*b*d, a*d + b*c


def scale(pair, number):
    return pair[0]*number, pair[1]*number


def conjugate(pair):
    return pair[0], -pair[1]


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def det(p, x, y):
    return sum(p[i] * (x[(i+1) % 3]*y[(i+2) % 3] - x[(i+2) % 3]*y[(i+1) % 3])
               for i in range(3))


def shell_edges():
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    sites = outer + inner + sorted(
        p for p in product(range(30), repeat=3)
        if dot(p, p) == RADIUS_SQUARED and p not in outer + inner
    )
    p = sites[POLE]
    edges = {}
    for i, j in combinations(range(len(sites)), 2):
        x, y = sites[i], sites[j]
        length = 2*(RADIUS_SQUARED - dot(x, y))
        if length > 804:
            continue
        u = RADIUS_SQUARED * (RADIUS_SQUARED + dot(p, x) + dot(x, y) + dot(y, p))
        v = -17*det(p, x, y)
        if length == 200:
            u, v = -u, -v
        divisor = gcd(u, v)
        pair = (u//divisor, v//divisor)
        a, b = int(length == 724), int(length == 804)
        edges[i, j], edges[j, i] = (a, b, pair), (-a, -b, conjugate(pair))
    return sites, edges


def gram_entry(i, j):
    if i == j:
        return Q(1), Q(1)
    k = GRAM_BINS[max(i, j)][min(i, j)]
    return Q(k, 2**96), Q(k + 1, 2**96)


def gram_determinant(indices):
    lower = upper = Q(0)
    for p in permutations(indices):
        lo = hi = Q(1)
        for i, j in enumerate(p):
            left, right = gram_entry(i, j)
            lo *= left
            hi *= right
        if sum(p[i] > p[j] for i, j in combinations(indices, 2)) % 2:
            lower, upper = lower - hi, upper - lo
        else:
            lower, upper = lower + lo, upper + hi
    return lower, upper


def charge_phase(pair, charge):
    a, b = pair
    norm = a*a + 3*b*b
    squared = (Q(a*a - 3*b*b, norm), Q(2*a*b, norm))
    return squared if charge == 2 else conjugate(multiply(squared, squared))


def softened(left, right):
    return min(left, right) in SOFT and max(left, right) == POLE


def laplacian(edges, charge):
    h = {}
    degree = defaultdict(int)
    soft_degree = defaultdict(int)
    for (i, j), (a, b, phase) in edges.items():
        degree[i] += 1
        hopping = charge_phase(phase, charge)
        h[i, j] = {(a, b, 0): scale(hopping, -1)}
        if softened(i, j):
            soft_degree[i] += 1
            h[i, j][a, b, 1] = hopping
    for i in degree:
        h[i, i] = {(0, 0, 0): (degree[i], 0)}
        if soft_degree[i]:
            h[i, i][0, 0, 1] = (-soft_degree[i], 0)
    return h


def squared_block(h):
    block = {}
    for i in SITES:
        for j in SITES:
            terms = defaultdict(lambda: ZERO)
            for middle in range(19):
                for left, z in h.get((i, middle), {}).items():
                    for right, w in h.get((middle, j), {}).items():
                        key = tuple(a+b for a, b in zip(left, right, strict=True))
                        terms[key] = add(terms[key], multiply(z, w))
            block[i, j] = {key: pair for key, pair in terms.items() if pair != ZERO}
    return block


def closed_form(charge):
    # Independent four-entry formula. The other entries follow by rotation
    # and the Laurent adjoint, which conjugates the coefficient and inverts X,Y.
    def phase(a, b):
        return charge_phase((a, b), charge)

    pole_pole = {(0, 0, 0): (342, 0), (0, 0, 1): (-114, 0), (0, 0, 2): (12, 0)}
    ray_ray = {(0, 0, 0): (342, 0)}
    pole_ray = {
        (0, 0, 0): (-35 + 2*sum(phase(a, b)[0] for a, b in
                                  [(228, 1), (99, 1), (159, 1), (69, 1), (123, 2), (501, 5)]), 0),
        (0, 0, 1): add((3, 0), scale(phase(228, -1), -1)),
        (*X, 0): add(phase(30, -1), phase(30, 1)),
        (*X, 1): scale(phase(30, 1), -1),
        (*Y, 0): add(phase(69, -2), phase(69, 2)),
        (*Y, 1): scale(phase(69, -2), -1),
    }
    constant = add(ONE, scale(phase(-99, 1), -36))
    constant = add(constant, phase(1633, 33))
    for a, b in [(133, 3), (271, 1), (793, 23), (69, -1), (419, -11)]:
        constant = add(constant, scale(phase(a, b), 1 if (a, b) == (793, 23) else 2))
    forward = {(0, 0, 0): constant}
    for (a, b), (u, v) in [(X, (53, -2)), (Y, (122, -3)), (MIX, (16, 1))]:
        forward[a, b, 0] = forward[-a, -b, 0] = phase(u, v)

    def adjoint(terms):
        return {(-a, -b, degree): conjugate(pair) for (a, b, degree), pair in terms.items()}

    block = {(POLE, POLE): pole_pole}
    for i, j in [(8, 7), (7, 6), (6, 8)]:
        block[i, i] = ray_ray
        block[POLE, i], block[i, POLE] = pole_ray, adjoint(pole_ray)
        block[i, j], block[j, i] = forward, adjoint(forward)
    return block


def path_table(edges, i, j):
    result = []
    for middle in range(19):
        if (i, middle) in edges and (middle, j) in edges:
            a, b, p = edges[i, middle]
            c, d, q = edges[middle, j]
            result.append({"middle": middle, "mode": (a+c, b+d), "pair": multiply(p, q),
                           "softened": softened(i, middle) + softened(middle, j)})
    return result


def check():
    sites, edges = shell_edges()
    assert len(sites) == 19 and len(edges) == 270
    assert [sites[i] for i in SITES] == [(17,17,17), (23,13,13), (13,23,13), (13,13,23)]
    assert {sites[i] for i in SOFT} == {(1,5,29), (5,29,1), (29,1,5)}
    assert all(edges[POLE, j] == (0, 0, ONE) for j in range(19) if j != POLE)
    clock_edges = {(i, j) for (i, j), (a, b, _) in edges.items() if (a, b) != ZERO}
    assert len(clock_edges) == 24
    assert all((i in range(6) and j in SITES[1:]) or
               (j in range(6) and i in SITES[1:]) for i, j in clock_edges)

    # Sylvester's criterion for the input Gram box guarantees the positive
    # Cholesky pivots. The row g1 has only pole and first-ray entries.
    assert all(gram_determinant(range(n))[0] > 0 for n in range(1, 5))
    lo, hi = gram_entry(1, 0)
    assert 0 < lo < hi < 1
    delta_max = DEFICIT_NUMERATOR / DEFICIT_OFFSET
    assert delta_max == Q(69, 2389442560) < Q("0.00000003")
    # Bound H by 36 and A1 from below by 15 - 3*delta using its row sums.
    mass_ratio_bound = Q(5, 2)
    assert 36 / (15 - 3*delta_max) < mass_ratio_bound
    measured_ratio_floors = {"u": 136_000, "d": 1_000}
    assert Q(".8573") / Q(".00000629") > measured_ratio_floors["u"]
    assert Q(".01392") / Q(".0000137") > measured_ratio_floors["d"]

    charges = {}
    for q in CHARGES:
        h = laplacian(edges, q)
        first = {(i, j): h[i, j] for i in SITES for j in SITES}
        assert all((a, b) == ZERO for terms in first.values() for a, b, _ in terms)
        assert [(i, j, pair) for (i, j), terms in first.items()
                for (a, b, degree), pair in terms.items() if degree] == [(POLE, POLE, (-3, 0))]
        forward = scale(charge_phase((-99, 1), q), -1)
        for i, j in [(8, 7), (7, 6), (6, 8)]:
            assert first[i, j] == {(0, 0, 0): forward}
            assert first[j, i] == {(0, 0, 0): conjugate(forward)}
            assert first[POLE, j] == first[j, POLE] == {(0, 0, 0): (-1, 0)}
        assert all(first[i, i][0, 0, 0] == (18, 0) for i in SITES)
        second = squared_block(h)
        assert second == closed_form(q)
        assert {(a, b) for terms in second.values() for a, b, _ in terms} == {
            ZERO, X, Y, MIX, (-1, 0), (0, -1), (-1, 1),
        }
        # Real parts for the positive pure modes in (p,8) have the form
        # (2-delta)*Re(phase). Multiplication by L10*L11 preserves positivity.
        pure_signs = {str(key): charge_phase(pair, q)[0]
                      for key, pair in [(X, (30, 1)), (Y, (69, 2))]}
        assert all(value > 0 for value in pure_signs.values())
        # The mixed coefficient has zero pole row and column and nonzero
        # ray block. Restriction of (g1,g2,g3) to the rays is invertible.
        mixed = [(i, j, terms.get((*MIX, 0), ZERO)) for (i, j), terms in second.items()]
        assert all(pair == ZERO for i, j, pair in mixed if POLE in (i, j))
        assert next(pair for i, j, pair in mixed if (i, j) == (8, 7)) == charge_phase((16, 1), q)
        assert any(pair != ZERO for _, _, pair in mixed)
        charges[str(q)] = {
            "pure_pole_ray_reals_before_factor_2_minus_delta": pure_signs,
            "moments": {
                "1": {f"{i},{j}": {str(key): pair for key, pair in sorted(terms.items())}
                      for (i, j), terms in first.items()},
                "2": {f"{i},{j}": {str(key): pair for key, pair in sorted(terms.items())}
                      for (i, j), terms in second.items()},
            },
        }
    return {
        "site_order": SITES,
        "softened_pole_neighbors": sorted(SOFT),
        "term_index": "(power of charged 724 phase, power of charged 804 phase, power of delta)",
        "pair_format": "(rational real part, rational coefficient of sqrt(-3))",
        "least_clock_power": {"-4": {"X": 2, "Y": 2, "XY^-1": 2},
                              "2": {"X": 2, "Y": 2, "XY^-1": 2}},
        "least_native_height_power": 1,
        "all_native_height_quadratic_mass_ratio_strict_upper_bound": mass_ratio_bound,
        "reference_mass_ratio_strict_lower_bounds_at_1_TeV": measured_ratio_floors,
        "representative_two_hop_paths": {f"{i},{j}": path_table(edges, i, j)
                                          for i, j in [(POLE, 8), (8, 7)]},
        "charges": charges,
    }


def check_actual():
    import flint
    from flint import acb, acb_mat, arb, ctx

    assert flint.__version__ == "0.9.0"
    ctx.prec = 256
    sites, _ = shell_edges()

    def ball(value):
        value = Q(value)
        return arb(value.numerator)/value.denominator

    def to_acb(pair):
        u, v = pair
        return acb(ball(u), ball(v)*arb(3).sqrt())

    def identity(n):
        return acb_mat([[int(i == j) for j in range(n)] for i in range(n)])

    def adjoint(matrix):
        return matrix.conjugate().transpose()

    def family_frame():
        # Published Cholesky span and Householder basis, with full Gram bins.
        lower = [[arb(0) for _ in SITES] for _ in SITES]
        for i in range(4):
            for j in range(i+1):
                a, b = gram_entry(i, j)
                residual = ball(a).union(ball(b)) - sum(lower[i][k]*lower[j][k] for k in range(j))
                if i == j:
                    assert residual > 0
                    lower[i][j] = residual.sqrt()
                else:
                    lower[i][j] = residual/lower[j][j]
        normal = [arb(1)]
        for i in range(1, 4):
            normal.append(-sum(lower[i][j]*normal[j] for j in range(i))/lower[i][i])
        length = sum(x*x for x in normal).sqrt()
        normal = [x/length for x in normal]
        v = acb_mat([[x+int(i == 0)] for i, x in enumerate(normal)])
        reflector = identity(4) - v*adjoint(v)*(1/(1+normal[0]))
        frame = acb_mat([[reflector[i, j] for j in range(1, 4)] for i in range(4)])
        assert (adjoint(frame)*frame - identity(3)).contains(acb_mat(3, 3))
        return frame

    frame = family_frame()
    frame_adj = adjoint(frame)

    def restrict(matrix):
        return acb_mat([[matrix[i, j] for j in SITES] for i in SITES])

    def compress(block):
        return frame_adj*block*frame

    def mode_matrix(terms, a, b, delta):
        return acb_mat([
            [sum(to_acb(terms[i, j].get((a, b, power), ZERO))*delta**power
                 for power in range(3)) for j in SITES]
            for i in SITES
        ])

    def direct_laplacian(charge, phases, delta):
        # Direct 19-site multiplication uses the unnormalized Berry formula
        # and complex balls. The Laurent check instead uses rational pairs.
        operator = acb_mat(19, 19)
        pole = sites[POLE]
        for i, j in combinations(range(19), 2):
            x, y = sites[i], sites[j]
            chord = 2*(RADIUS_SQUARED - dot(x, y))
            if chord > 804:
                continue
            weight = 1 - delta if softened(i, j) else arb(1)
            transport = acb(1)
            if POLE not in (i, j):
                numerator = acb(
                    RADIUS_SQUARED*(RADIUS_SQUARED + dot(pole, x) + dot(x, y) + dot(y, pole)),
                    -arb(RADIUS_SQUARED).sqrt()*det(pole, x, y),
                )
                geometric = numerator/abs(numerator)
                if chord == 200:
                    geometric = -geometric
                transport = (geometric*phases.get(chord, 1))**charge
            operator[i, i] += weight
            operator[j, j] += weight
            operator[i, j] = -weight*transport
            operator[j, i] = operator[i, j].conjugate()
        return operator

    def show(value):
        return value.str(20)

    def projections(matrix):
        # Rump supplies tight enclosures. Verify the root count independently
        # using exact dyadic endpoints and strict characteristic signs.
        roots = sorted((z.real for z in matrix.eig(algorithm="rump")), key=lambda z: float(z.mid()))
        assert len(roots) == 3
        one = identity(3)
        brackets = []
        scale = 2**44
        for root in roots:
            tick = int((root.mid()*scale).floor().unique_fmpz())
            lo, hi = ball(Q(tick - 1, scale)), ball(Q(tick + 2, scale))
            assert lo < root < hi
            signs = [(matrix - one*z).det() for z in (lo, hi)]
            assert all(v.imag.contains(0) for v in signs)
            assert signs[0].real*signs[1].real < 0
            brackets.append([tick - 1, tick + 2, -44])
        assert 0 < roots[0] < roots[1] < roots[2]
        assert all(a[1] < b[0] for a, b in zip(brackets, brackets[1:]))
        projectors = []
        for i, root in enumerate(roots):
            projector = one
            for j, other in enumerate(roots):
                if i != j:
                    projector = projector*(matrix - one*other)*(1/(root - other))
            projectors.append(projector)
        return roots, projectors, brackets

    def mixing(up, down):
        u, p, u_brackets = projections(up)
        d, q, d_brackets = projections(down)
        probabilities = [[(left*right).trace().real for right in q] for left in p]
        assert all(0 < entry < 1 for row in probabilities for entry in row)
        assert all(sum(row).contains(1) for row in probabilities)
        assert all(sum(col).contains(1) for col in zip(*probabilities))
        moduli = [[entry.sqrt() for entry in row] for row in probabilities]
        assert all(value > ball(".038") for row in moduli for value in row)
        j = (p[0]*q[0]*p[1]*q[1]).trace().imag
        gaps = arb(2)
        for levels in (u, d):
            for first, last in combinations(levels, 2):
                gaps *= last - first
        commutator_j = abs((up*down-down*up).det().imag)/gaps
        assert abs(j) > 0 and abs(j).overlaps(commutator_j)
        s13 = moduli[0][2]
        c13 = (1-s13*s13).sqrt()
        s12, s23 = moduli[0][1]/c13, moduli[1][2]/c13
        c12, c23 = ((1-s*s).sqrt() for s in (s12, s23))
        pdg_factor = s12*c12*s23*c23*s13
        sine = j/(pdg_factor*c13**2)
        cosine = (probabilities[1][0] - (s12*c23)**2 - (c12*s23*s13)**2)/(2*pdg_factor)
        assert (sine*sine + cosine*cosine).contains(1)
        phase = arb.atan2(sine, cosine)
        ratios = [(levels[-1]/levels[0]).sqrt() for levels in (u, d)]
        assert all(r < 2 for r in ratios)
        # CKM comparison uses the same fixed sine box as the published Gram study.
        comparator = [ball(center) + arb(0, ball(".000055").upper())
                      for center in (".22501", ".04183", ".003732")]
        assert all(not value.overlaps(target) for value, target in
                   zip((s12, s23, s13), comparator, strict=True))
        return {
            "squared_mass_eigenvalues": {"u": list(map(show, u)), "d": list(map(show, d))},
            "strict_eigenvalue_brackets_dyadic": {"u": u_brackets, "d": d_brackets},
            "largest_to_smallest_mass_ratios": {"u": show(ratios[0]), "d": show(ratios[1])},
            "mixing_moduli": [[show(value) for value in row] for row in moduli],
            "s12_s23_s13": list(map(show, (s12, s23, s13))),
            "signed_J": show(j),
            "absolute_J_from_commutator": show(commutator_j),
            "standard_phase_radians": show(phase),
        }

    def theta(chord):
        return (1 - arb(chord)/(2*RADIUS_SQUARED)).acos()

    frequencies = (theta(724) - theta(244), theta(804) - theta(244))
    assert 0 < frequencies[1] - frequencies[0] < frequencies[0] < frequencies[1]
    terms = {charge: closed_form(charge) for charge in CHARGES}
    projected_norms = {}
    for charge in CHARGES:
        projected_norms[str(charge)] = {}
        for a, b in (X, Y, MIX):
            projected = compress(mode_matrix(terms[charge], a, b, arb(0).union(ball("0.00000003"))))
            size = sum(abs(entry)**2 for entry in projected.entries())
            assert size > 0
            projected_norms[str(charge)][str((a, b))] = show(size)

    moments = {}
    for n in (1, 2, *ZERO_WINDOWS):
        zero = acb.zeta_zero(n)
        assert zero.real == arb(1)/2
        height = zero.imag
        delta = ball(DEFICIT_NUMERATOR)/(height**2+ball(DEFICIT_OFFSET))
        phases = {length: acb(0, height*frequency).exp()
                  for length, frequency in zip((724, 804), frequencies, strict=True)}
        row = {}
        squares = []
        for charge in CHARGES:
            operator = direct_laplacian(charge, phases, delta)
            block = restrict(operator*operator)
            x, y = phases[724]**charge, phases[804]**charge
            expanded = acb_mat(4, 4)
            for a, b in (ZERO, X, Y, MIX, (-1, 0), (0, -1), (-1, 1)):
                expanded += mode_matrix(terms[charge], a, b, delta)*(x**a*y**b)
            assert (block - expanded).contains(acb_mat(4, 4))
            quadratic = compress(block)
            squares.append(quadratic)
            direct = compress(restrict(operator))
            flat_operator = direct_laplacian(charge, phases, arb(0))
            flat = compress(restrict(flat_operator))
            pole_projector = acb_mat([[int(i == j == 0) for j in range(4)] for i in range(4)])
            assert (direct - flat + compress(pole_projector)*(3*delta)).contains(acb_mat(3, 3))
            unit_square = restrict(flat_operator*flat_operator)
            row[str(charge)] = [direct.trace().real, quadratic.trace().real,
                                compress(unit_square).trace().real]
        if n in ZERO_WINDOWS:
            lo, hi = ZERO_WINDOWS[n]
            assert ball(Q(lo, 2**52)) < height < ball(Q(hi, 2**52))
            reading = mixing(*squares)
            reading["height"] = show(height)
            reading["height_window_dyadic"] = [lo, hi, -52]
            reading["spoke_deficit"] = show(delta)
            row["flavor"] = reading
        moments[n] = row
    for charge in CHARGES:
        first, second = (moments[n][str(charge)] for n in (1, 2))
        assert first[0] < second[0]
        assert not first[1].overlaps(second[1]) and not first[2].overlaps(second[2])
    return {
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "precision_bits": ctx.prec,
        "norms_squared_of_projected_modes_for_delta_in_0_to_3e-8": projected_norms,
        "trace_fields": ["compressed native H", "compressed native H^2", "compressed unit-weight H^2"],
        "first_two_zeros": {n: {str(q): list(map(show, moments[n][str(q)])) for q in CHARGES}
                            for n in (1, 2)},
        "doublet": {n: moments[n]["flavor"] for n in ZERO_WINDOWS},
    }


if __name__ == "__main__":
    if sys.flags.optimize or sys.argv[1:] not in ([], ["--exact"]):
        raise SystemExit("Usage: python3 -B replay.py [--exact]  (assertions must be enabled)")
    result = check()
    if not sys.argv[1:]:
        result["Arb"] = check_actual()
    print(json.dumps(result, default=str, sort_keys=True, indent=2))
