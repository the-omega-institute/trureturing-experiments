"""Replay the same-source, two-coupling tidal comparison using exact arithmetic."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb


ETA = Q(1, 2)
DELAY = 8
PHASE = Q(1, 8)
RADIUS = 10**6


def density(x, y):
    # Gaussian-integer pairs for the native two columns, combined as x*v+ + y*v-.
    plus = (3, 0, 0, 0, 1, 1, 1, 1)
    minus_real = (0, 1, 2, 2, 1, -1, 0, 0)
    minus_imag = (0, 0, 0, 0, 0, 0, 1, -1)
    assert sum(a*a for a in plus) == sum(a*a+b*b for a, b in zip(minus_real, minus_imag)) == 13
    assert sum(a*b for a, b in zip(plus, minus_real)) == sum(
        a*b for a, b in zip(plus, minus_imag)
    ) == 0
    seed = tuple(
        (x[0]*a + y[0]*b - y[1]*c, x[1]*a + y[0]*c + y[1]*b)
        for a, b, c in zip(plus, minus_real, minus_imag)
    )
    norm = sum(a*a+b*b for a, b in seed)
    matrix = tuple(
        tuple(
            ((1 if i == j else 1-ETA)*Q(a*c+b*d, norm),
             (1 if i == j else 1-ETA)*Q(b*c-a*d, norm))
            for j, (c, d) in enumerate(seed)
        )
        for i, (a, b) in enumerate(seed)
    )
    return seed, matrix


def source_coordinates(matrix):
    diagonal = tuple(matrix[i][i][0] for i in range(8))
    assert sum(diagonal) == 1
    weights = (Q(233, 468),) + (Q(425, 468),)*3 + (Q(3, 4),)*4
    probability = ETA*(2-ETA)*sum(w*p for w, p in zip(weights, diagonal))
    return probability, probability-Q(1455, 2704), diagonal[4]-diagonal[5]


def half_sum(left, right):
    return tuple(
        tuple(tuple((a+b)/2 for a, b in zip(z, w)) for z, w in zip(lrow, rrow))
        for lrow, rrow in zip(left, right)
    )


def quantum_inputs():
    zero, one, negative, imaginary, negative_i = (0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)
    chosen_seed, chosen = density(zero, one)
    companion_seed, companion = density(one, zero)
    control_seed, control = density(one, one)
    assert control_seed == ((3, 0), (1, 0), (2, 0), (2, 0), (2, 0), (0, 0), (1, 1), (1, -1))
    blind = half_sum(chosen, companion)
    assert blind == half_sum(control, density(one, negative)[1])
    assert blind == half_sum(density(one, imaginary)[1], density(one, negative_i)[1])
    assert source_coordinates(blind) == (Q(1455, 2704), 0, 0)
    pops = tuple(chosen[i][i][0] for i in range(8))
    purity = sum(a*a + b*b for row in chosen for a, b in row)
    assert pops == tuple(Q(a, 13) for a in (0, 1, 4, 4, 1, 1, 1, 1))
    assert purity == Q(70, 169)
    readings = tuple(source_coordinates(matrix) for matrix in (chosen, companion, control))
    assert readings == ((Q(1743, 2704), Q(18, 169), 0),
                        (Q(1167, 2704), Q(-18, 169), 0),
                        (Q(1455, 2704), 0, Q(2, 13)))
    print("pinching", ETA, "chosen populations", *(str(p) for p in pops))
    print("chosen purity", purity, "deficit", 1-purity)
    for label, seed, reading in zip(("-Z", "+Z", "+X"),
                                    (chosen_seed, companion_seed, control_seed), readings):
        print(label, "seed (real, imaginary)", seed, "Born,s,d", *(str(a) for a in reading))
    print("three antipodal mixtures share the full density and give s=d=0")
    return [reading[1:] for reading in readings]


def apply_symbol(word, polynomial, multiplier):
    """Apply a product of spatial derivatives to a commuting operator polynomial."""
    return Counter({
        tuple(a+b for a, b in zip(word, powers)): multiplier*value
        for powers, value in polynomial.items()
    })


def stress_symbol():
    # Spatial components of a and b as polynomials in (D1,D2,D3).
    a = ({(0, 1, 0): 1}, {(1, 0, 0): -1}, {})
    b = ({(1, 0, 1): 1}, {(0, 1, 1): 1}, {(2, 0, 0): -1, (0, 2, 0): -1})
    axes = tuple(tuple(int(i == j) for j in range(3)) for i in range(3))
    stress = [[Counter() for _ in axes] for _ in axes]
    for i, j in product(range(3), repeat=2):
        for word, multiplier in a[i].items():
            stress[i][j].update(apply_symbol(word, b[j], multiplier))
        for word, multiplier in a[j].items():
            stress[i][j].update(apply_symbol(word, b[i], multiplier))
    trace = Counter()
    for j, axis in enumerate(axes):
        trace.update(stress[j][j])
        divergence = Counter()
        for i, derivative in enumerate(axes):
            assert stress[i][j] == stress[j][i]
            divergence.update(apply_symbol(derivative, stress[i][j], 1))
        assert not any(divergence.values())
    assert not any(trace.values())
    cross = stress[1][2]
    assert cross == Counter({(3, 0, 0): 1, (1, 2, 0): 1})
    assert DELAY > 4
    print("exact continuum symbol: symmetric, zero trace and spatial divergence")
    print("S23 = D1^3 + D1 D2^2 on each potential; pulse time supports [-2,2] and [6,10]")
    return cross


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def triangle_holonomy():
    vertices = ((1, 0, 0, 0), (Q(3, 5), Q(4, 5), 0, 0), (Q(3, 5), 0, Q(4, 5), 0))
    basis = tuple(tuple(int(i == j) for j in range(4)) for i in range(1, 4))

    def carry(vector, order):
        for start, end in zip(order, order[1:]+order[:1]):
            assert dot(start, vector) == 0
            factor = Q(dot(end, vector), 1+dot(start, end))
            vector = tuple(v-factor*(a+b) for v, a, b in zip(vector, start, end))
        return vector

    image = tuple(carry(vector, vertices) for vector in basis)
    matrix = tuple(zip(*image))[1:]
    assert matrix == ((Q(15, 17), Q(-8, 17), 0), (Q(8, 17), Q(15, 17), 0), (0, 0, 1))
    assert tuple(carry(vector, vertices[:1]+vertices[:0:-1]) for vector in image) == basis
    print("round triangle holonomy rows", tuple(tuple(str(a) for a in row) for row in matrix))


def tidal_estimates(cross):
    # Expand the interior polynomial and differentiate in the retarded source time.
    bump = tuple((-1)**(k//2)*comb(8, k//2) if k % 2 == 0 else 0 for k in range(17))
    derivatives = [bump]
    for _ in range(6):
        derivatives.append(tuple(k*a for k, a in enumerate(derivatives[-1]) if k))
    moments = [sum(Q(2*a, k+1) for k, a in enumerate(row) if k % 2 == 0)
               for row in derivatives]
    assert moments[1:4] == [0, 0, 0]  # Boundary derivatives vanish.
    mass = moments[0]
    at_phase = [sum(a*PHASE**k for k, a in enumerate(row)) for row in derivatives]

    # Expand D1^n(phi(t-y1) phi(y1)) at fixed t first, then set t=u+y1.
    # Each term gives (spatial y1 order, y2 order, y3 order, extra time order, multiplier).
    terms = [(dx-k, dy, dz, k, weight*(-1)**k*comb(dx, k))
             for (dx, dy, dz), weight in cross.items() for k in range(dx+1)]
    lead = -sum(weight*at_phase[2+dt]*moments[dx]*moments[dy]*moments[dz]
                for dx, dy, dz, dt, weight in terms)/2
    assert mass == Q(65536, 109395)
    assert at_phase[5] == Q(-279956371905, 67108864)
    assert lead == mass**3*at_phase[5]/2 == Q(-161072994582528, 359165724775)

    # Inside the spatial cube, r >= R-1, |R/r-1| <= 2/(R-1),
    # and the retardation in the profile argument is at most 1/(R-1).
    # The displayed spatial supremum bounds follow by differentiating (1-x*x)^8.
    space = (1, 16, 240, 3360)
    assert 0 <= PHASE-Q(1, RADIUS-1)
    time = [sum(abs(a)*PHASE**k for k, a in enumerate(row)) for row in derivatives]
    spatial_time_bounds = [
        sum(abs(weight)*space[dx]*space[dy]*space[dz]*time[order+dt]
            for dx, dy, dz, dt, weight in terms)
        for order in (2, 3)
    ]
    second, third = spatial_time_bounds
    error = Q(4, RADIUS-1)*(2*second+third)  # Spatial volume 8 and tidal factor 1/2.
    assert error < 11
    assert -460 < lead-error < lead+error < -437
    print("bump mass", mass, "fifth derivative", at_phase[5], "leading normalized tide", lead)
    print("finite radius", RADIUS, "unit-tide error at most", error, "and -460 < tide < -437")
    return lead


def main():
    coordinates = quantum_inputs()
    triangle_holonomy()
    lead = tidal_estimates(stress_symbol())
    # Each source history is (s,d) in the ordered basis S[W], S[W(t-8,y)].
    # Gains operate on the same supplied history before applying the retarded solve.
    for label, (s, d) in zip(("-Z", "+Z", "+X"), coordinates):
        effective_sources = ((s, d), (s, 2*d))
        assert (effective_sources[0] == effective_sources[1]) == (d == 0)
        print(label, "same input", *(str(x) for x in (s, d)), "effective second-mode coefficients",
              *(str(pair[1]) for pair in effective_sources))

    chosen, _, control = coordinates
    # Translation invariance of the stationary kernel gives the same unit tide at
    # u=1/8 and at u=8+1/8 for the delayed template, at every common radius.
    reference = chosen[0]*lead
    control_tides = (control[1]*lead, 2*control[1]*lead)
    ratios = tuple(tide/reference for tide in control_tides)
    assert ratios == (Q(13, 9), Q(26, 9))
    print("leading chosen, control law 1, control law 2", reference, *control_tides)
    print("+X leading tide change, law 2 minus law 1", control_tides[1]-control_tides[0])
    print("exact control/chosen ratios at the same detector", *ratios)


if __name__ == "__main__":
    main()
