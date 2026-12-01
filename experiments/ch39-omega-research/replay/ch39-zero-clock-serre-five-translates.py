#!/usr/bin/env python3
"""Replay the marked Serre torus, early zero guards, and five theta minors."""

from hashlib import sha256
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpq_poly


HERE = Path(__file__).resolve().parent
FIRST = "ch39-first-zero-traceless-flat-completion.py"
HARDY = "ch39-four-high-magnetic-targets.py"
SERRE = "ch39-metric-serre-three-charge-self-dual-bundle"
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
SOURCE_HASHES = {
    FIRST: "b81f76e35c397060d32f85b84d83303aa745e4184205cf90d5864b99510e18e8",
    HARDY: "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    SERRE + ".md": "552f06b98e9ddfa5636babc5315d8105abaa27aa98a7355c3c8eb5ade46139a1",
    SERRE + ".py": "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    EXTENSION + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    EXTENSION + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-zero-clock-native-twist-crossing.md":
        "b7af831f5112d8f5e940f1862dd4666639404656ba6eb57c842e33d46df16c0d",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
}
# The first height guard comes from FIRST. The remaining numerators use 2^100.
HEIGHT_TICKS = (
    26648601166110392474335290578216,
    31705028623694443504537153248418,
    38568112482815338705576053896806,
    41750150590251285849308741281942,
)

AXES = range(4)
IDENTITY = tuple(tuple(int(i == j) for j in AXES) for i in AXES)
STEPS = IDENTITY + ((-1, -1, -1, -1),)
F = ((0, 1, 0, 0), (-1, 0, 0, 0), (0, 0, 0, -1), (0, 0, 1, 0))
H = ((0, 0, 1, 0), (0, 0, 0, -1), (-1, 0, 0, 0), (0, 1, 0, 0))
SHORT_PROJECTION = ((1, 0, 0, -1), (0, 1, -1, 0))
PARITIES = tuple(product((0, 1), repeat=2))


def source_checks():
    for name, expected in SOURCE_HASHES.items():
        digest = sha256((HERE / name).read_bytes()).hexdigest()
        assert digest == expected, (name, digest)


def check_period_and_symmetry(serre):
    multiply, bilinear = serre["multiply"], serre["bilinear"]
    serre["check"]()

    c = fmpq_poly([0, 1])
    relation = c*c - 3*c + 1
    root5 = 3 - 2*c
    assert (root5*root5 - 5) % relation == 0
    inverse_gram = tuple(tuple(1 + int(i == j) for j in AXES) for i in AXES)
    omega = tuple(
        tuple(((1 + root5/5)*F[i][j] + (root5/5 - 1)*H[i][j])/2 for j in AXES)
        for i in AXES
    )
    complex_structure = multiply(inverse_gram, tuple(tuple(-v for v in row) for row in omega))
    basis = (STEPS[0], STEPS[2], STEPS[1], tuple(-v for v in STEPS[3]))
    basis_matrix = tuple(zip(*basis))
    marked_structure = multiply(multiply(basis, complex_structure), basis_matrix)
    standard_form = ((0, 0, 1, 0), (0, 0, 0, 1), (-1, 0, 0, 0), (0, -1, 0, 0))
    assert multiply(multiply(basis, F), basis_matrix) == standard_form

    # [I, tau] J = i [I, tau], checked in Q[c]/(c*c - 3*c + 1).
    real_period = ((1, 0, -c, 0), (0, 1, 0, c))
    imag_period = ((0, 0, 1, c), (0, 0, c, 1))
    for part, target, sign in ((real_period, imag_period, -1), (imag_period, real_period, 1)):
        image = multiply(part, marked_structure)
        assert all((value - sign*expected) % relation == 0
                   for row, expected_row in zip(image, target)
                   for value, expected in zip(row, expected_row))

    reversal = tuple(reversed(IDENTITY))
    for form in (F, H):
        assert multiply(multiply(reversal, form), reversal) == form
    assert all(tuple(reversed(step)) == image
               for step, image in zip(STEPS, tuple(reversed(IDENTITY)) + (STEPS[4],)))
    marked_reversal = multiply(multiply(basis, reversal), basis_matrix)
    assert marked_reversal == ((0, 0, 0, -1), (0, 0, 1, 0), (0, 1, 0, 0), (-1, 0, 0, 0))
    # Twice the Fourier matrix in the Poisson transformation (4).
    twice_fourier = tuple(
        tuple((-1)**(a*d + b*c) for c, d in PARITIES) for a, b in PARITIES
    )
    assert multiply(twice_fourier, twice_fourier) == tuple(
        tuple(4*entry for entry in row) for row in IDENTITY
    )
    assert sum(twice_fourier[i][i] for i in AXES) == 4
    short_a, short_b = (1, 0, 0, 1), (0, 1, 1, 0)
    assert bilinear(short_a, F, short_b) == 2
    short_form = tuple(tuple(F[i][j] - H[i][j] for j in AXES) for i in AXES)
    left, right = SHORT_PROJECTION
    assert short_form == tuple(tuple(left[i]*right[j] - left[j]*right[i] for j in AXES) for i in AXES)
    projected = multiply(STEPS, tuple(zip(*SHORT_PROJECTION)))
    assert projected == ((1, 0), (0, 1), (0, -1), (-1, 0), (0, 0))
    assert all(any(abs(a-b) == 1 for a, b in zip(v, w)) for v, w in combinations(STEPS, 2))
    print("period, reversal, short-fiber quotient and pair differences: exact")
    return projected


def clock_frequencies():
    chords = (244, 724, 804)
    radius_squared = 867
    shell = set()
    for first in range(isqrt(radius_squared) + 1):
        rest = radius_squared - first*first
        for second in range(isqrt(rest) + 1):
            third_squared = rest - second*second
            third = isqrt(third_squared)
            if third*third == third_squared:
                shell.add((first, second, third))
    source, endpoints = (1, 5, 29), ((13, 13, 23), (13, 23, 13), (23, 13, 13))
    assert len(shell) == 19 and {source, *endpoints} <= shell
    assert tuple(sum((a - b)**2 for a, b in zip(source, point))
                 for point in endpoints) == chords
    numerators = tuple(867 - d//2 for d in chords)
    radicands = tuple(867**2 - a*a for a in numerators)
    assert numerators == (745, 505, 465)
    assert radicands == (196664, 496664, 535464)
    assert all(isqrt(v)**2 < v for v in radicands)
    assert all(isqrt(a*b)**2 < a*b for a, b in combinations(radicands, 2))
    assert all(2*a % 867 != 0 for a in numerators)
    angles = tuple((1 - arb(d)/1734).acos() for d in chords)
    return tuple((angle - angles[0])/(2*arb.pi()) for angle in angles[1:])


def guarded_clock(index, numerator, denominator, hardy_z, frequencies):
    lower, upper = (arb(k)/denominator for k in (numerator, numerator + 1))
    assert lower.is_exact() and upper.is_exact()
    counts = tuple(int(h.zeta_nzeros().unique_fmpz()) for h in (lower, upper))
    assert counts == (index - 1, index)
    left_sign, right_sign = hardy_z(lower), hardy_z(upper)
    assert left_sign < 0 < right_sign or right_sign < 0 < left_sign
    phases = tuple(lower.union(upper)*frequency for frequency in frequencies)
    reduced = tuple(phase - int(phase.floor().unique_fmpz()) for phase in phases)
    assert all(0 < phase < 1 for phase in reduced)
    print(f"zero {index}  N={counts}  x,y=", tuple(phase.str(18) for phase in reduced))
    return reduced


def theta_row(point, c, pi):
    # The symplectic coordinates are a + tau*b. Each coordinate is reduced
    # modulo 1, which changes the section values only by a common factor.
    x1, x2, x3, x4 = (
        value - int((value + arb(1)/2).floor().unique_fmpz()) for value in point
    )
    a1, a2 = x1, x3
    b1, b2 = x2, -x4
    assert abs(b1) < arb(1)/2 and abs(b2) < arb(1)/2
    real_z1, real_z2 = a1 - c*b1, a2 + c*b2
    row = [acb(0) for _ in range(4)]
    for m, n in product(range(-8, 9), repeat=2):
        u, v = m + 2*b1, n + 2*b2
        real_exponent = -pi/2 * (u*u + v*v + 2*c*u*v)
        imag_exponent = pi * (c*(n*n - m*m)/2 + 2*(m*real_z1 + n*real_z2))
        row[2*(m % 2) + n % 2] += acb(real_exponent, imag_exponent).exp()

    # The bound in the report encloses the full omitted tail of each column.
    error = arb(0, arb(2)**-58)
    return [value + acb(error, error) for value in row]


def theta_minors(scale, shift, determinant, c, pi):
    points = (
        tuple(scale*coordinate + (shift if axis == 0 else 0)
              for axis, coordinate in enumerate(step))
        for step in STEPS
    )
    rows = tuple(theta_row(point, c, pi) for point in points)
    return tuple(abs(determinant(matrix)) for matrix in combinations(rows, 4))


def nonintegral(value):
    integer = int(value.floor().unique_fmpz())
    return integer < value < integer + 1


def check_minors(index, phases, projected, determinant, c, pi):
    x, y = phases
    pair_projection_differences = tuple(
        tuple(projected[i][axis] - projected[j][axis] for axis in range(2))
        for i, j in combinations(range(5), 2)
    )
    assert all(
        any(coordinate and nonintegral(x * coordinate)
            for coordinate in difference)
        for difference in pair_projection_differences
    )
    # Uniform rational lower bounds for each of the five minors in lexicographic
    # subset order. The two rows use shifts x E1 and y E1, respectively.
    lower_bounds = (
        ("0.00018", "0.00026"),
        ("0.15", "0.09"),
        ("0.18", "0.21"),
        ("7e-12", "2e-8"),
        ("0.023", "0.007"),
    )
    unshifted_bounds = ("0.00021", "0.78", "0.68", "1.1e-11", "0.018")
    unshifted = theta_minors(x, arb(0), determinant, c, pi)
    assert unshifted[0].contains(0)
    unshifted_bound = unshifted_bounds[index - 1]
    assert all(value > arb(unshifted_bound) for value in unshifted[1:])
    print(f"  unshifted: first minor vanishes by symmetry, other four > {unshifted_bound}")
    for name, shift, bound in zip(("xE1", "yE1"), (x, y), lower_bounds[index - 1]):
        minors = theta_minors(x, shift, determinant, c, pi)
        assert all(value > arb(bound) for value in minors), (index, name, minors)
        print(f"  {name}  all minors > {bound}  |det|=", tuple(value.str(7) for value in minors))


def main():
    ctx.prec = 192
    ctx.threads = 1
    source_checks()
    serre = run_path(str(HERE / (SERRE + ".py")))
    projected = check_period_and_symmetry(serre)
    determinant = serre["determinant"]
    hardy_z = run_path(str(HERE / HARDY))["hardy_z"]
    first = run_path(str(HERE / FIRST))
    guards = ((first["HEIGHT_TICK"], first["HEIGHT_DENOMINATOR"]),)
    guards += tuple((tick, 2**100) for tick in HEIGHT_TICKS)
    frequencies = clock_frequencies()
    c, pi = (3 - arb(5).sqrt())/2, arb.pi()
    assert 0 < c < arb(1)/2 and pi/4 > arb(2).log()
    assert 10*2**58 < 2**62
    for index, (tick, denominator) in enumerate(guards, start=1):
        phases = guarded_clock(index, tick, denominator, hardy_z, frequencies)
        check_minors(index, phases, projected, determinant, c, pi)


if __name__ == "__main__":
    main()
