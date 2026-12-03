"""Replay the induced kinetic pencil on the native 19-site magnetic shell."""

from fractions import Fraction
from itertools import combinations, permutations, product
import json
import sys

import flint
from flint import acb, acb_mat, arb, ctx

# Shell, oriented Gram bins and census windows from ab1b74d61c9b.
SITES = (14, 8, 7, 6)
POLE = 14
SOFT = {0, 3, 4}
CHARGES = (-4, 2)
RADIUS_SQUARED = 867
GRAM_BINS = (
    (),
    (79164649776018547114746344827,),
    (78976713806822045219190780366, 79165616124469926724257714927),
    (78671837523006435877920812156, 78982331081163686403340645257,
     79167467220854044217387473963),
)
ZERO_WINDOWS = {
    2852211511: (4512085085374660267600152, 4512085085374660267600153),
    766838725799: (934484258580389246494100978, 934484258580389246494100979),
}
DEFICIT_NUMERATOR = Fraction(23, 25*2**20)
DEFICIT_OFFSET = Fraction(1823, 60)
DEFICIT_BOUND = "0.00000003"
SHELL_FLOORS = {-4: "0.135", 2: "0.034"}
YUKAWA_1TEV = {
    -4: ((".00000601", ".00000629"), (".00306", ".00316"), (".8573", ".8659")),
    2: ((".0000133", ".0000137"), (".000265", ".000271"), (".01392", ".0141")),
}
PAIRS = ((0, 1), (0, 2), (1, 2))


def ball(number):
    number = Fraction(number)
    return arb(number.numerator)/number.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def identity(n):
    return acb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def adj(matrix):
    return matrix.conjugate().transpose()


def agree(left, right):
    # Both evaluations must be tight, as well as compatible.
    difference = left - right
    assert all(entry.contains(0) and abs(entry) < ball("1e-15")
               for entry in difference.entries())


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def det(p, x, y):
    return sum(p[i] * (x[(i+1) % 3]*y[(i+2) % 3] - x[(i+2) % 3]*y[(i+1) % 3])
               for i in range(3))


def shell():
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    sites = outer + inner + sorted(
        p for p in product(range(30), repeat=3)
        if dot(p, p) == RADIUS_SQUARED and p not in outer + inner
    )
    assert len(sites) == 19
    assert [sites[i] for i in SITES] == [
        (17, 17, 17), (23, 13, 13), (13, 23, 13), (13, 13, 23)
    ]
    pole = sites[POLE]
    edges = []
    for i, j in combinations(range(19), 2):
        x, y = sites[i], sites[j]
        chord = 2*(RADIUS_SQUARED - dot(x, y))
        if chord > 804:
            continue
        numerator = acb(
            RADIUS_SQUARED*(RADIUS_SQUARED + dot(pole, x) + dot(x, y) + dot(y, pole)),
            -arb(RADIUS_SQUARED).sqrt()*det(pole, x, y),
        )
        geometry = numerator/abs(numerator)
        if chord == 200:
            geometry = -geometry
        edges.append((i, j, chord, geometry, i in SOFT and j == POLE))
    assert len(edges) == 135
    spokes = [e for e in edges if POLE in e[:2]]
    assert len(spokes) == 18
    assert all(e[2] not in (724, 804) and e[3].contains(1) for e in spokes)
    assert {i for i, _, _, _, softened in spokes if softened} == SOFT
    assert sum(chord in (724, 804) for _, _, chord, _, _ in edges) == 12
    return edges


def add_edge(matrix, i, j, weight, transport):
    matrix[i, i] += weight
    matrix[j, j] += weight
    matrix[i, j] = -weight*transport
    matrix[j, i] = matrix[i, j].conjugate()


def laplacian(edges, charge, phases, deficit):
    operator = acb_mat(19, 19)
    for i, j, chord, geometry, softened in edges:
        transport = acb(1) if POLE in (i, j) else (geometry*phases.get(chord, 1))**charge
        add_edge(operator, i, j, 1 - deficit if softened else 1, transport)
    return operator


def cholesky(matrix):
    """Enclose the lower factor of a Hermitian positive matrix."""
    n = matrix.nrows()
    lower = acb_mat(n, n)
    for i in range(n):
        for j in range(i + 1):
            residual = matrix[i, j] - sum(lower[i, k]*lower[j, k].conjugate() for k in range(j))
            if i == j:
                assert residual.imag.contains(0) and residual.real > 0
                lower[i, j] = residual.real.sqrt()
            else:
                lower[i, j] = residual/lower[j, j]
    return lower


def family_and_complement():
    def gram(i, j):
        if i == j:
            return arb(1)
        k = GRAM_BINS[max(i, j)][min(i, j)]
        return box(Fraction(k, 2**96), Fraction(k + 1, 2**96))

    lower = cholesky(acb_mat([[gram(i, j) for j in range(4)] for i in range(4)]))
    normal = [arb(1)]
    for i in range(1, 4):
        normal.append(-sum(lower[i, j].real*normal[j] for j in range(i))/lower[i, i].real)
    length = sum(x*x for x in normal).sqrt()
    normal = [x/length for x in normal]
    v = acb_mat([[x + int(i == 0)] for i, x in enumerate(normal)])
    reflection = identity(4) - v*adj(v)*(1/(1 + normal[0]))
    e = acb_mat(19, 3)
    f = acb_mat(19, 16)
    for row, site in enumerate(SITES):
        f[site, 0] = reflection[row, 0]
        for column in range(3):
            e[site, column] = reflection[row, column + 1]
    for column, site in enumerate(sorted(set(range(19)) - set(SITES)), 1):
        f[site, column] = 1
    agree(adj(e)*e, identity(3))
    agree(adj(f)*f, identity(16))
    agree(adj(e)*f, acb_mat(3, 16))
    return e, f


def certify_shell_band(edges, charge):
    # Drop only clock edges for the lower bound. Their unit-weight energies
    # are individually bounded above by 2 times the endpoint norm sum.
    lower = acb_mat(19, 19)
    upper = acb_mat(19, 19)
    for i, j, chord, geometry, softened in edges:
        if chord in (724, 804):
            upper[i, i] += 2
            upper[j, j] += 2
        else:
            transport = acb(1) if POLE in (i, j) else geometry**charge
            add_edge(lower, i, j, 1 - ball(DEFICIT_BOUND) if softened else 1, transport)
            add_edge(upper, i, j, 1, transport)
    return {
        "positive_cholesky_diagonals_of_K_lower_minus_floor_I": diagonal(
            cholesky(lower - identity(19)*ball(SHELL_FLOORS[charge]))),
        "positive_cholesky_diagonals_of_24I_minus_K_upper_minus_2D_clock": diagonal(
            cholesky(identity(19)*24 - upper)),
    }


def show(value):
    return value.str(21)


def diagonal(matrix):
    return [show(matrix[i, i].real) for i in range(matrix.nrows())]


def roots_and_projectors(mass, static, kinetic):
    roots = sorted((z.real for z in mass.eig(algorithm="rump")), key=lambda z: float(z.mid()))
    assert len(roots) == 3 and 0 < roots[0] < roots[1] < roots[2] < 24
    brackets = []
    one = identity(3)
    for root in roots:
        tick = int((root.mid()*2**44).floor().unique_fmpz())
        lo, hi = (ball(Fraction(k, 2**44)) for k in (tick - 1, tick + 2))
        assert lo < root < hi
        # Independent count from the original pencil, using dyadic endpoints.
        signs = [(static - kinetic*x).det() for x in (lo, hi)]
        assert all(value.imag.contains(0) for value in signs)
        assert signs[0].real*signs[1].real < 0
        brackets.append([tick - 1, tick + 2, -44])
    assert all(a[1] < b[0] for a, b in zip(brackets, brackets[1:]))
    projections = []
    for i, root in enumerate(roots):
        projection = one
        for j, other in enumerate(roots):
            if i != j:
                projection = projection*(mass - one*other)*(1/(root - other))
        projections.append(projection)
    return roots, brackets, projections


def sector(operator, e, f, charge):
    # Solve on the full shell; no grounding or early site truncation.
    h_factor = cholesky(operator)
    resolved = operator.solve(e)
    agree(operator*resolved, e)
    a = adj(e)*resolved
    b = adj(resolved)*resolved
    static = a.inv()
    kinetic = static*b*static

    # Independent elimination in the full 16-dimensional complement.
    d = adj(f)*operator*f
    off = adj(f)*operator*e
    response = d.solve(off)
    agree(static, adj(e)*operator*e - adj(off)*response)
    agree(kinetic, identity(3) + adj(response)*response)
    static_factor = cholesky(static)
    kinetic_factor = cholesky(kinetic)
    kinetic_excess_factor = cholesky(kinetic - identity(3))

    # Orthonormal basis on Ran(H^-1 E), with the original family coordinates.
    c = adj(cholesky(b)).inv()
    lift = resolved*c
    family_coordinates = a*c
    agree(adj(lift)*lift, identity(3))
    agree(adj(e)*lift, family_coordinates)
    agree(adj(family_coordinates)*kinetic*family_coordinates, identity(3))
    mass = adj(c)*a*c
    agree(mass, adj(lift)*operator*lift)
    agree(mass, adj(family_coordinates)*static*family_coordinates)
    levels, brackets, projectors = roots_and_projectors(mass, static, kinetic)
    assert levels[0] > ball(SHELL_FLOORS[charge])
    targets = [box(*endpoints) for endpoints in YUKAWA_1TEV[charge]]
    ratios = [(levels[j]/levels[i]).sqrt() for i, j in PAIRS]
    reference = [targets[j]/targets[i] for i, j in PAIRS]
    assert all(actual < target for actual, target in zip(ratios, reference, strict=True))
    return {
        "H_positive_cholesky_diagonal": diagonal(h_factor),
        "S0_positive_cholesky_diagonal": diagonal(static_factor),
        "Z_positive_cholesky_diagonal": diagonal(kinetic_factor),
        "Z_minus_I_positive_cholesky_diagonal": diagonal(kinetic_excess_factor),
        "m_squared": list(map(show, levels)),
        "strict_pencil_brackets_dyadic": brackets,
        "m_over_heaviest": [show((root/levels[-1]).sqrt()) for root in levels[:-1]] + ["1"],
        "within_sector_mass_ratios_2_over_1_3_over_1_3_over_2": list(map(show, ratios)),
        "reference_ratios_1_TeV_same_order": list(map(show, reference)),
    }, (family_coordinates, projectors)


def family_identity_current(up, down):
    coordinates_up, projectors_up = up
    coordinates_down, projectors_down = down
    current = adj(coordinates_up)*coordinates_down
    squared = [[(left*current*right*adj(current)).trace().real for right in projectors_down]
               for left in projectors_up]
    assert all(0 < value < 1 for row in squared for value in row)
    row_norms = [sum(row) for row in squared]
    column_norms = [sum(col) for col in zip(*squared)]
    assert all(0 < value < 1 for value in row_norms + column_norms)
    moduli = [[value.sqrt() for value in row] for row in squared]
    reference_ub = box(".003677", ".003787")
    assert moduli[0][2] > reference_ub
    return {
        "reference_abs_V_ub_endpoints": [".003677", ".003787"],
        "input_pairing": "identity between the original unnormalized family coordinates",
        "moduli": [[show(value) for value in row] for row in moduli],
        "row_norms_squared": list(map(show, row_norms)),
        "column_norms_squared": list(map(show, column_norms)),
    }


def main():
    assert flint.__version__ == "0.9.0"
    ctx.prec = 256
    edges = shell()
    e, f = family_and_complement()
    assert DEFICIT_NUMERATOR/DEFICIT_OFFSET < Fraction(DEFICIT_BOUND)
    shell_certificates = {}
    for charge, ratio_limit in zip(CHARGES, (14, 27), strict=True):
        assert Fraction(24)/Fraction(SHELL_FLOORS[charge]) < ratio_limit**2
        shell_certificates[str(charge)] = {
            "strict_floor": SHELL_FLOORS[charge],
            "strict_ceiling": 24,
            "strict_mass_ratio_ceiling": ratio_limit,
            **certify_shell_band(edges, charge),
        }
    theta = {d: (1 - arb(d)/(2*RADIUS_SQUARED)).acos() for d in (244, 724, 804)}
    results = {}
    for n, (lo, hi) in ZERO_WINDOWS.items():
        zero = acb.zeta_zero(n)
        height = zero.imag
        assert zero.real == arb(1)/2
        assert ball(Fraction(lo, 2**52)) < height < ball(Fraction(hi, 2**52))
        deficit = ball(DEFICIT_NUMERATOR)/(height**2 + ball(DEFICIT_OFFSET))
        assert 0 < deficit < ball(DEFICIT_BOUND)
        phases = {d: acb(0, height*(theta[d] - theta[244])).exp() for d in (724, 804)}
        sectors = {}
        coordinates = []
        for charge in CHARGES:
            operator = laplacian(edges, charge, phases, deficit)
            values, current_inputs = sector(operator, e, f, charge)
            sectors[str(charge)] = values
            coordinates.append(current_inputs)
        results[str(n)] = {
            "height": show(height),
            "census_window_dyadic": [lo, hi, -52],
            "native_spoke_deficit": show(deficit),
            "sectors": sectors,
            "conditional_current": family_identity_current(*coordinates),
        }
    return {
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "precision_bits": ctx.prec,
        "reference_yukawa_1_TeV": YUKAWA_1TEV,
        "all_native_heights": shell_certificates,
        "zeros": results,
    }


if __name__ == "__main__":
    if sys.flags.optimize or sys.argv[1:]:
        raise SystemExit("Usage: python3 -B replay.py (assertions must be enabled)")
    print(json.dumps(main(), indent=2, sort_keys=True))
