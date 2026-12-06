"""Certify the sixteen-probe Ricci interval design with rational arithmetic."""

from fractions import Fraction
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

LAB = Path(__file__).resolve().parent.parent
fan = run_path(str(LAB / "timelike-ricci-fan" / "ch39-timelike-ricci-fan.py"))
markings = run_path(str(LAB / "world-operator-holonomy-markings"
                           / "ch39-world-operator-holonomy-markings.py"))
clock = run_path(str(LAB / "null-holonomy-clock" / "ch39-null-holonomy-clock.py"))
Gaussian = clock["Gaussian"]

BIVECTORS = fan["BIVECTORS"]
SYMMETRIC = fan["SYMMETRIC"]
MIXED = fan["MIXED"]
INVERSE_PHASE = (Gaussian(2, -8), Gaussian(9, -6), Gaussian(14, 5))
SUPPORTS = (
    ((24, -4, 0), (3, 18, 0), 1),
    ((24, 0, 6), (-3, 0, 12), 2),
    ((0, 9, 6), (0, -2, 3), 2),
)


def sign_change(x, y, signs):
    return tuple(a*b for a, b in zip(x, signs)), tuple(a*b for a, b in zip(y, signs))


def design():
    for amplitudes, full_orbit in (
        ((1, 1, 1), True), ((16, 9, 11), False),
        ((6, 1, 3), True), ((39, 11, 21), False),
    ):
        z = tuple(phase.conjugate().scale(amplitude)
                  for phase, amplitude in zip(INVERSE_PHASE, amplitudes))
        length = sum((value * value for value in z), Gaussian())
        assert length.imag == 0 and length.real
        if length.real < 0:
            z = tuple(value * Gaussian(0, 1) for value in z)
        x, y = tuple(value.real for value in z), tuple(value.imag for value in z)
        signs = ((1, a, b) for a, b in product((1, -1), repeat=2)) if full_orbit else ((1, 1, 1),)
        for sign in signs:
            yield sign_change(x, y, sign)
    for x, y, flipped in SUPPORTS:
        yield x, y
        yield sign_change(x, y, tuple(-1 if i == flipped else 1 for i in range(3)))


def endpoints(x, y):
    dot = fan["dot"]
    assert dot(x, y) == 0 and dot(x, x) > dot(y, y)
    spatial = tuple(Fraction(a, dot(x, x)) for a in fan["cross"](x, y))
    time = 1 + dot(x, x) / (1 - dot(spatial, spatial))
    v = (1, *spatial)
    d = (time, *(time*a + b for a, b in zip(spatial, x)))
    w = tuple(a + b for a, b in zip(v, d))
    for point in (v, d, w):
        assert point[0] > 0 and fan["minkowski"](point, point) < 0
    assert tuple(v[i]*w[j] - v[j]*w[i] for i, j in BIVECTORS) == x + y
    return v, w


def measurement_row(x, y):
    return fan["row"](x, y) + tuple(2*(x[i]*y[j] + x[j]*y[i]) for i, j in MIXED)


def weyl_row(x, y):
    electric = tuple(x[i]*x[j] - y[i]*y[j] for i, j in SYMMETRIC)
    magnetic = tuple(x[i]*y[j] + x[j]*y[i] for i, j in SYMMETRIC)

    def tracefree(block):
        return (block[0] - block[5], block[3] - block[5],
                *(2 * block[j] for j in (1, 2, 4)))

    return tracefree(electric) + tracefree(magnetic)


def ricci_reconstruction(measurements):
    dot, invert = fan["dot"], fan["invert"]
    rank = markings["rank"]
    columns = tuple(zip(*measurements))
    selected = []
    for index in range(len(columns)):
        trial = selected + [index]
        if rank([columns[i] for i in trial]) == len(trial):
            selected.append(index)
    assert len(selected) == 16
    determinant, inverse = invert([[row[i] for i in selected] for row in measurements])
    assert determinant
    identity_columns = tuple(tuple(int(i == j) for i in range(20)) for j in range(20))
    ricci_columns = tuple(fan["ricci"](column[:17]) for column in identity_columns)
    ricci_at_selected = tuple(zip(*(ricci_columns[i] for i in selected)))
    weights = tuple(tuple(dot(row, column) for column in zip(*inverse))
                    for row in ricci_at_selected)
    assert tuple(tuple(dot(row, column) for row in weights)
                 for column in columns) == ricci_columns
    free = next(i for i in range(20) if i not in selected)
    kernel = [Fraction(0)] * 20
    kernel[free] = Fraction(1)
    for index, row in zip(selected, inverse):
        kernel[index] = -dot(row, columns[free])
    return weights, determinant, kernel


def check_fixture(probes, measurements, weights, kernel):
    dot = fan["dot"]
    entries = tuple(Fraction((-1)**i * (i + 2), i + 1) for i in range(20))
    coeffs = tuple(dot(row, entries) for row in measurements)
    expected = tuple(dot(row, coeffs) for row in weights)
    assert any(kernel) and all(dot(row, kernel) == 0 for row in measurements)
    signature = (-1, 1, 1, 1)
    slots = tuple(product(range(4), repeat=4))
    for values in (entries, tuple(a + b for a, b in zip(entries, kernel))):
        tensor = fan["tensor"](values[:17], values[17:])
        assert all(tensor(i, j, k, l) + tensor(i, k, l, j) + tensor(i, l, j, k) == 0
                   for i, j, k, l in slots)
        direct = tuple(sum(signature[a] * tensor(a, i, a, j) for a in range(4))
                       for i, j in combinations_with_replacement(range(4), 2))
        assert direct == expected
        for (v, w), reading in zip(probes, coeffs):
            assert sum(tensor(i, j, k, l)*v[i]*w[j]*v[k]*w[l]
                       for i, j, k, l in slots) == reading


def main():
    bivectors = tuple(design())
    assert len(bivectors) == len(set(bivectors)) == 16
    probes = tuple(endpoints(x, y) for x, y in bivectors)
    assert len(set(probes)) == 16
    for x, y in bivectors:
        transformed = tuple(phase * Gaussian(a, b) for phase, a, b in zip(INVERSE_PHASE, x, y))
        assert all((transformed[i] * transformed[j]).imag == 0 for i, j in MIXED)
        assert sum((value*value for value in transformed), Gaussian()).imag == 0
    assert sum((phase*phase for phase in INVERSE_PHASE), Gaussian()).imag == 0

    measurements = tuple(measurement_row(x, y) for x, y in bivectors)
    weyl = tuple(weyl_row(x, y) for x, y in bivectors)
    assert markings["rank"](weyl) == 6
    weights, determinant, kernel = ricci_reconstruction(measurements)
    check_fixture(probes, measurements, weights, kernel)
    print("16 rational timelike interval pairs, full rank 16, Weyl rank 6.")
    print(f"Selected measurement submatrix determinant {determinant}.")
    print("All ten curvature contractions agree before and after an invisible Weyl perturbation.")


if __name__ == "__main__":
    main()
