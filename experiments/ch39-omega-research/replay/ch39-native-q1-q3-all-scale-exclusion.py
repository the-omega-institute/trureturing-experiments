"""Arb replay of the shared Q1+Q3 difference-clock exclusion."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product

from flint import acb, acb_mat, arb, arb_mat, arb_poly, arb_series, ctx


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def cis(angle):
    sine, cosine = angle.sin_cos()
    return acb(cosine, sine)


def native_clock_coefficient():
    """Six oriented [32,724,804] faces from the pinned 19-site shell."""
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    radius_sq = 867
    sites = outer + inner + [
        site for site in product(range(30), repeat=3)
        if dot(site, site) == radius_sq and site not in outer + inner
    ]
    require(len(sites) == 19, "the pinned shell must contain 19 sites")
    pole = (17, 17, 17)
    edges = {}
    for i, j in combinations(range(19), 2):
        x, y = sites[i], sites[j]
        distance = 2 * (radius_sq - dot(x, y))
        if distance in (32, 724, 804):
            det = sum(pole[k] * (x[(k+1) % 3] * y[(k+2) % 3]
                                - x[(k+2) % 3] * y[(k+1) % 3]) for k in range(3))
            value = acb(radius_sq * (radius_sq + dot(pole, x) + dot(x, y) + dot(y, pole)),
                        -arb(radius_sq).sqrt() * det)
            require(abs(value) > 0, f"pole phase undefined on edge {(i, j)}")
            edges[i, j] = distance, value / abs(value)
    faces = []
    for i, j, k in combinations(range(19), 3):
        links = [edges.get(edge) for edge in ((i, j), (j, k), (i, k))]
        if None in links:
            continue
        if sorted(link[0] for link in links) != [32, 724, 804]:
            continue
        orientation = dict(zip((link[0] for link in links), (1, 1, -1), strict=True))
        require(orientation[724] == -orientation[804], f"clock orientations on {(i, j, k)}")
        value = links[0][1] * links[1][1] * links[2][1].conjugate()
        faces.append(value if orientation[724] == 1 else value.conjugate())
    require(len(faces) == 6, "six shortest mixed faces are required")
    return sum(faces) / len(faces)


def phase_pair(s, i, j):
    return (s, s.conjugate()**2) if (i-j) % 3 == 1 else (s.conjugate(), s**2)


def flavor_polynomials(reference):
    """Reconstruct e1,e2,e3,H00,(H^2)00 from their exact degree bounds."""
    s, t, u, angle = map(ball, (".22501", ".04183", ".003732", "1.147"))
    a, b, c = ((1 - value**2).sqrt() for value in (s, t, u))
    phase = cis(angle)
    mixing = ((a*c, s*c, u*phase.conjugate()),
              (-s*b-a*t*u*phase, a*b-s*t*u*phase, t*c),
              (s*t-a*b*u*phase, -a*t-s*b*u*phase, b*c))
    masses = [ball(mass) / ball(".01401") for mass in (".0000135", ".000268", ".01401")]
    target = acb_mat([
        [mixing[i][j] * masses[j] * acb(mixing[j][j]).conjugate() / abs(mixing[j][j])
         for j in range(3)] for i in range(3)
    ])
    reference_phase = cis(reference.acos() / 3)
    coefficients = {}
    for i in range(3):
        for j in range(3):
            if i != j:
                p, q = phase_pair(reference_phase, i, j)
                z = target[i, j]
                det = (p.conjugate() * q).imag
                require(not det.contains(0), f"real Yukawa interpolation singular at {(i, j)}")
                coefficients[i, j] = ((z.conjugate() * q).imag / det,
                                      (p.conjugate() * z).imag / det)
    nodes = [ball(Fraction(i, 2)) for i in range(-2, 3)]
    values = []
    for node in nodes:
        wave = cis(node.acos() / 3)
        yukawa = acb_mat(3, 3)
        for i in range(3):
            yukawa[i, i] = target[i, i].real
            for j in range(3):
                if i != j:
                    yukawa[i, j] = dot(coefficients[i, j], phase_pair(wave, i, j))
        h = yukawa * yukawa.conjugate().transpose()
        ch = h.charpoly()
        values.append([-ch[2].real, ch[1].real, -ch[0].real, h[0, 0].real, (h*h)[0, 0].real])
    matrix = arb_mat([[node**i for i in range(5)] for node in nodes]).solve(arb_mat(values))
    return [arb_poly([matrix[i, j] for i in range(degree+1)])
            for j, degree in enumerate((1, 2, 4, 1, 2))]


def evaluate_polynomial(poly, x):
    value = 0
    for coefficient in reversed(poly.coeffs()):
        value = value * x + coefficient
    return value


def probability_and_derivative(coordinate, polynomials):
    x = arb_series([coordinate, 1], prec=2)
    e1, e2, e3, h, square = [evaluate_polynomial(poly, x) for poly in polynomials]

    def characteristic(s):
        return ((s - e1[0]) * s + e2[0]) * s - e3[0]

    def slope(s):
        return (3*s - 2*e1[0]) * s + e2[0]

    low, high = ball(".85"), ball("1.15")
    root = low.union(high)
    require(characteristic(low) < 0 < characteristic(high)
            and slope(root) > 0 and 6*low - 2*e1[0] > 0,
            f"largest-eigenvalue bracket failed for c={coordinate}")
    # p' is increasing above low, so this bracket contains the largest root.
    for _ in range(5):
        midpoint = root.mid()
        image = midpoint - characteristic(midpoint) / slope(root)
        require(root.overlaps(image), f"empty eigenvalue enclosure for c={coordinate}")
        root = root.intersection(image)
    derivative = (e1[1]*root**2 - e2[1]*root + e3[1]) / slope(root)
    s = arb_series([root, derivative], prec=2)
    u = (h*(s-e1) + square + e3/s) / ((3*s-2*e1)*s + e2)
    return u[0], u[1]


ANGLE_LOW = ".02379"
ANGLE_HIGH = ".02385"


def flavor_angle_enclosure():
    coefficient = native_clock_coefficient()
    angles = [(1 - ball(Fraction(d, 1734))).acos() for d in (724, 804)]
    height = acb.zeta_zero(11661).imag
    reference = (coefficient * cis((angles[0] - angles[1]) * height)).real
    require(-1 < reference < 1 and abs(coefficient) < 1,
            "the reference and six-face harmonic must lie within [-1, 1]")
    polynomials = flavor_polynomials(reference)
    derivative_low, derivative_high = ball("-.000912769"), ball("-.000912273")
    reference_u = ball(".003732")**2
    require(probability_and_derivative(reference, polynomials)[0].overlaps(reference_u),
            "failed to recover the reference CKM probability")
    count = 512
    for i in range(count):
        coordinate = ball(Fraction(2*i, count)-1).union(ball(Fraction(2*(i+1), count)-1))
        _, derivative = probability_and_derivative(coordinate, polynomials)
        require(derivative_low < derivative < derivative_high,
                f"probability derivative enclosure failed on cell {i}: {derivative}")
    # MVT converts the relative U tolerance to a symmetric radius in c.
    radius = reference_u / (1000 * (-derivative_high))
    compatible = reference + arb(0, radius.upper())
    phase = (compatible / abs(coefficient)).acos()
    require(phase.is_finite(), "allowed coordinate hits a turning point of the cosine")
    for sign in (-1, 1):
        turns = (sign*phase - coefficient.arg()) / (2*arb.pi())
        winding = (turns + ball("0.5")).floor().unique_fmpz()
        require(winding is not None, f"ambiguous nearest winding on branch {sign}")
        abs_angle = abs(turns - int(winding))
        require(ball(".0238021") < abs_angle < ball(".0238348"),
                f"tight angle enclosure failed on branch {sign}: {abs_angle}")
        require(ball(ANGLE_LOW) < abs_angle < ball(ANGLE_HIGH),
                f"absolute angle bound failed on branch {sign}: {abs_angle}")
        print(f"U tolerance branch {sign:+}: |d| endpoints approximately "
              f"{abs_angle.lower().str(13)}, {abs_angle.upper().str(13)}")
    print("512 cells: -.000912769 < dU/dc < -.000912273")
    print("Relative U tolerance .001 implies .0238021 < |d| < .0238348 turns")


F = Fraction
REPRESENTATIONS = ((1, 2, 3), (-4, 1, 3), (2, 1, 3), (-3, 2, 1), (6, 1, 1))
HEAVY_MASS = 10**9
SPECTRA = {
    "two-tier": tuple(zip(REPRESENTATIONS, (10, 9, 9, 15, 9), (HEAVY_MASS,)*5, strict=True))
                + ((REPRESENTATIONS[0], 2, 0), (REPRESENTATIONS[1], 1, 0)),
    "eight-doublet": tuple((rep, 9, HEAVY_MASS) for rep in REPRESENTATIONS)
                     + (((3, 2, 1), 8, ("13673.79465", "13673.79467")),),
}
ADJOINT = (0, 2, 3)
SM_BETA = (F(41, 10), F(-19, 6), -7)
SM_MATRIX = ((F(199, 50), F(27, 10), F(44, 5)),
             (F(9, 10), F(35, 6), 12),
             (F(11, 10), F(9, 2), -26))
ROWS = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (0, 1, -1), (1, 0, -1))
M_KK = 2*10**16
MU_0 = 1000
GRID_STEP = F(1, 64)
FLOW_LOWER = "3.2427"
SHELLS = Counter(dot(n, n) + sum(n)**2 for n in product(range(-3, 4), repeat=4))


def coefficients(rep, copies, scalar):
    q, weak, color = rep
    casimir = (F(q*q, 60), F(3, 4) if weak == 2 else 0, F(4, 3) if color == 3 else 0)
    index = (casimir[0]*weak*color, F(color, 2) if weak == 2 else 0,
             F(weak, 2) if color == 3 else 0)
    b_factor, diagonal = (F(1, 3), F(2, 3)) if scalar else (F(4, 3), F(20, 3))
    return (tuple(copies*b_factor*t for t in index),
            tuple(tuple(copies*t*(4*c + (diagonal*ADJOINT[i] if i == j else 0))
                        for j, c in enumerate(casimir)) for i, t in enumerate(index)))


def check_standard_model():
    fermions = [coefficients(rep, F(3, 2), False) for rep in REPRESENTATIONS]
    higgs = coefficients((3, 2, 1), 1, True)
    matter = [*fermions, higgs]
    beta = tuple(sum(b[i] for b, _ in matter) - F(11, 3)*adj
                 for i, adj in enumerate(ADJOINT))
    matrix = tuple(tuple(sum(m[i][j] for _, m in matter)
                         - (F(34, 3)*adj**2 if i == j else 0)
                         for j in range(3)) for i, adj in enumerate(ADJOINT))
    require((beta, matrix) == (SM_BETA, SM_MATRIX), "SM group coefficient cross-check")


def free_tail(x):
    return 8*x*(1+x*x)/(1-x)**4


def theta_upper(a):
    require(a > 0, f"nonpositive heat parameter: {a}")
    x = (-a).exp()
    if a > 20:
        return 1 + 16*x
    return (sum(count*x**energy for energy, count in SHELLS.items())
            + 8*x**16/(1-x**9)*((1+x)/(1-x))**3)


def check_heat_constants():
    x = arb(-20).exp()
    require(8*(1+x*x)/(1-x)**4 < 16, "large-a free heat tail constant")
    require(ball(".36").exp()*theta_upper(arb(3)) + ball(".48") < ball("1.985"),
            "Gram gap test at s=.12")
    require(4*theta_upper(arb(5)) < ball("4.1"), "rank-four heat trace at a=5")


def heat_weights(fields, a_min, a_max):
    theta = theta_upper(a_min)
    angle_lower, angle_upper = map(ball, (ANGLE_LOW, ANGLE_HIGH))
    weights = [arb(1)]
    for (q, _, _), _, mass in fields:
        mass = ball(mass[0]).union(ball(mass[1])) if isinstance(mass, tuple) else arb(mass)
        r_min, r_max = abs(q)*angle_lower, abs(q)*angle_upper
        require(r_max < ball(".5"), f"scalar tail assumption failed for charge {q}")
        mass_min = (mass.lower()/M_KK)**2 + 2*r_min**2
        mass_max = (mass.upper()/M_KK)**2 + 2*r_max**2
        zero_lower = (-a_max*mass_max).exp().lower()
        zero_upper = (-a_min*mass_min).exp()
        tail = free_tail((-a_min*(1-r_max)**2).exp())
        weights.append(zero_lower.union(min(theta.upper(), (zero_upper+tail).upper())))
    for q, _, _ in REPRESENTATIONS:
        gap = ball(".12").sqrt() - arb(2).sqrt()*abs(q)*angle_upper
        require(gap > 0, f"shifted Dirac gap assumption failed for charge {q}")
        upper = (4*theta).upper()
        if a_min > 5:
            upper = min(upper, (ball("4.1")*(-(a_min-5)*gap**2).exp()).upper())
        weights.append(arb(0).union(upper))
    return weights


def flow_enclosure(label, fields):
    two_pi = 2*arb.pi()
    norm = 2*two_pi**2
    groups = [(SM_BETA, SM_MATRIX)]
    groups += [coefficients(rep, copies, True) for rep, copies, _ in fields]
    groups += [coefficients(rep, 1, False) for rep in REPRESENTATIONS]
    beta = [[ball(dot(row, b))/two_pi for b, _ in groups] for row in ROWS]
    matrices = [[[ball(dot(row, column))/norm for column in zip(*mat, strict=True)]
                 for _, mat in groups] for row in ROWS]
    top = [ball(dot(row, (F(17, 10), F(3, 2), 2)))/(2*two_pi*norm) for row in ROWS]
    yukawa = [2*two_pi*ball(value)/norm for value in (F(17, 20), F(9, 4), 8)]
    top_self = ball(F(9, 2))/norm
    initial = [2*two_pi/ball(g)**2 for g in (".467453", ".63811", "1.0583")]
    top_start = ball(".8573").union(ball(".8659"))
    state = [dot(row, initial) for row in ROWS] + [2*top_start.log()]
    horizon = arb(M_KK//MU_0).log()
    steps = 1961
    require(ball((steps-1)*GRID_STEP) < horizon < ball(steps*GRID_STEP),
            "the final time cell must contain the full physical endpoint")
    floor = arb(1000)
    floor_at = -1
    for i in range(steps):
        start = ball(i*GRID_STEP)
        end = horizon if i == steps-1 else ball((i+1)*GRID_STEP)
        step = end - start
        a_min = arb(1) if i == steps-1 else (2*(horizon-end)).exp().lower()
        a_max = (2*(horizon-start)).exp().upper()
        weights = heat_weights(fields, a_min, a_max)
        tube = [value + arb(0, 1) for value in state[:3]]
        top_radius = ball(".15")
        top_tube = state[6] + arb(0, top_radius.upper())
        require(all(value > 7 for value in tube), f"{label} cell {i}: inverse coupling tube <= 7")
        inverse = [1/value for value in tube]
        z = top_tube.exp()
        velocity = []
        for b, m, c in zip(beta, matrices, top, strict=True):
            gauge = -sum(w*(offset + dot(row, inverse))
                         for w, offset, row in zip(weights, b, m, strict=True))
            velocity.append(gauge + arb(0).union(c*z))
        velocity.append(top_self*z - dot(yukawa, inverse))
        require(all(step*abs(value) < 1 for value in velocity[:3])
                and step*abs(velocity[6]) < top_radius,
                f"{label} cell {i}: first-exit tube did not close")
        duration = arb(0).union(step)
        spread = max((state[j] + duration*velocity[j]).abs_lower() for j in (3, 4, 5))
        require(spread > ball(FLOW_LOWER), f"{label} cell {i}: spread lower bound {spread}")
        if spread < floor:
            floor, floor_at = spread, i
        state = [value + step*rate for value, rate in zip(state, velocity, strict=True)]
    print(f"{label}: {steps} closed time cells, A_i > 7, Delta > {FLOW_LOWER}")
    print(f"  minimum of cell lower bounds: {floor.str(13)} at cell {floor_at}")


def main():
    ctx.prec = 192
    flavor_angle_enclosure()
    ctx.prec = 96
    check_standard_model()
    check_heat_constants()
    for label, fields in SPECTRA.items():
        flow_enclosure(label, fields)


if __name__ == "__main__":
    main()
