"""Exact symbols for the spatial and Weyl curvature forms of the Ward coupling."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

SPACE = (1, 2, 3)
SPACETIME = (0, *SPACE)
SIGNATURE = (-1, 1, 1, 1)
EPSILON = {
    (1, 2, 3): 1, (2, 3, 1): 1, (3, 1, 2): 1,
    (3, 2, 1): -1, (1, 3, 2): -1, (2, 1, 3): -1,
}


def metric(i, j):
    return SIGNATURE[i] if i == j else 0


def contract(left, right):
    return sum(left[i, j] * right[i, j] for i, j in left)


def linear_curvature(k, h):
    return {(a, b, c, d): Q(k[c]*k[b]*h[a, d] - k[d]*k[b]*h[a, c]
                            - k[c]*k[a]*h[b, d] + k[d]*k[a]*h[b, c], 2)
            for a, b, c, d in product(SPACETIME, repeat=4)}


def ricci(curvature):
    return {(b, d): sum(SIGNATURE[a]*curvature[a, b, a, d] for a in SPACETIME)
            for b, d in product(SPACETIME, repeat=2)}


def trace(tensor):
    return sum(SIGNATURE[i]*tensor[i, i] for i in SPACETIME)


def trace_reverse(tensor):
    scalar = trace(tensor)
    return {(i, j): value - Q(1, 2)*metric(i, j)*scalar for (i, j), value in tensor.items()}


def weyl(curvature, ricci_tensor):
    scalar = trace(ricci_tensor)
    schouten = {(i, j): Q(1, 2)*(entry - Q(1, 6)*metric(i, j)*scalar)
                for (i, j), entry in ricci_tensor.items()}
    return {(a, b, c, d): entry - metric(a, c)*schouten[b, d]
            + metric(a, d)*schouten[b, c] + metric(b, c)*schouten[a, d]
            - metric(b, d)*schouten[a, c]
            for (a, b, c, d), entry in curvature.items()}


def raised(tensor):
    return {(i, j): SIGNATURE[i]*SIGNATURE[j]*entry for (i, j), entry in tensor.items()}


def stress_symbol(ward, derivative, k):
    profile = {(0, 0, 0, 0): Q(1)}
    stress = derivative["tracefree_stress"](ward, profile, ward["delta"])
    ward["check_ward"]({}, {i: {} for i in SPACE}, stress)
    assert not ward["add"](*(stress[i, i] for i in SPACE))
    # Forward-difference polynomial D_i = z_i - 1. The continuum derivative
    # symbol is obtained by setting z_i = 1 + k_i.
    shifts = tuple(1 + value for value in k)
    return {pair: ward["evaluate"](poly, shifts) for pair, poly in stress.items()}


def check_curvature_symbols(ward, source):
    all_pairs = tuple(product(SPACETIME, repeat=2))
    spatial_pairs = tuple(product(SPACE, repeat=2))
    coefficient = {(i, j): Q((i+1)*(j+1)-3, 7) for i, j in all_pairs}
    scenarios = product((-3, -1, 0, 2), repeat=4)
    count = 0
    for k in scenarios:
        # Each derivative on the coefficient moves to the metric with a minus sign.
        stress = stress_symbol(ward, source, tuple(-value for value in k))
        a = {1: -k[2], 2: k[1], 3: 0}
        potential = {(i, j): (i == 3)*a[j] + a[i]*(j == 3)
                     for i, j in spatial_pairs}
        compact_metric = trace_reverse(coefficient)
        contact_stress = trace_reverse(ricci(linear_curvature(k, compact_metric)))
        for i, j in combinations_with_replacement(SPACETIME, 2):
            h = {(a, b): int((a, b) in ((i, j), (j, i))) for a, b in all_pairs}
            curvature = linear_curvature(k, h)
            ricci_tensor = ricci(curvature)
            conformal = weyl(curvature, ricci_tensor)
            spatial_coupling = -Q(1, 4)*sum(
                first*second*potential[p, q]*curvature[a, b, c, d]
                for (p, a, b), first in EPSILON.items()
                for (q, c, d), second in EPSILON.items())
            electric = {(p, q): conformal[0, p, 0, q] for p, q in spatial_pairs}
            magnetic_33 = conformal[1, 2, 0, 3]
            assert spatial_coupling == Q(1, 2)*contract(stress, h)
            assert spatial_coupling == 2*(contract(potential, electric) - k[0]*magnetic_33)
            assert contract(raised(coefficient), ricci_tensor) == contract(raised(contact_stress), h)
            count += 1
    print(f"{count} exact symbol cases check the metric variation, electric and magnetic Weyl form, and Ricci contact term.")

    k = (3, -3, 0, 0)
    cross_metric = {(i, j): int((i, j) in ((2, 3), (3, 2))) for i, j in all_pairs}
    assert all(value == 0 for value in ricci(linear_curvature(k, cross_metric)).values())
    assert stress_symbol(ward, source, k)[2, 3] == -27
    print("Axial null symbol: Ricci contraction is zero and the Ward cross response is -27.")


def check_scalar_obstruction():
    def bump(s):
        return (1-s*s)**8

    def first(s):
        return -16*s*(1-s*s)**7

    def second(s):
        return -16*(1-s*s)**7 + 224*s*s*(1-s*s)**6

    def value_and_wave(u, positions):
        spatial = [bump(s) for s in positions]
        x, y, z = positions
        laplacian = (second(x)*spatial[1]*spatial[2]
                     + spatial[0]*second(y)*spatial[2]
                     + spatial[0]*spatial[1]*second(z))
        mixed = -2*first(u)*first(x)*spatial[1]*spatial[2]
        return bump(u)*spatial[0]*spatial[1]*spatial[2], bump(u)*laplacian + mixed

    first_point = value_and_wave(Q(1, 2), (0, 0, 0))
    second_point = value_and_wave(0, (Q(1, 2), 0, 0))
    assert first_point[0] == second_point[0] == Q(6561, 65536)
    assert second_point[1] - first_point[1] == Q(38637, 4096)
    print("The proposed canonical scalar has identical W and unequal wave operator at two interior points.")


def main():
    directory = Path(__file__).parent
    ward = run_path(str(directory / "ch39-compact-ward-density.py"))
    source = run_path(str(directory / "ch39-tracefree-retarded.py"))
    check_curvature_symbols(ward, source)
    check_scalar_obstruction()


if __name__ == "__main__":
    main()
