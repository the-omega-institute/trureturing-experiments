"""复算原五步标记上标准迹零应力与单个正手征模的整系数证书。"""

import json
import runpy
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from math import gcd
from pathlib import Path

from sympy import Matrix, Rational, ZZ, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp


SOURCES = {
    "ch39-three-family-cartan-native-metric-discriminant.py":
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "ch39-native-five-link-coupled-seven-weight-obstruction.py":
        "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55",
    "ch39-simplex-overlap.py":
        "3eee21bb706020b70fd88d6e5079308efa8a270f4be9b9501462361b378d786c",
    "ch39-smooth-flux-index.py":
        "370ba9b27d26e017a5c1df4c9b812b1a5afc6d582aad19562195d7b15db501bd",
    "Ω复算说明.md":
        "ccc04845b912b6f2d4c6c37c2d83e4761d195b3c267175731a9cb0c105ce6e91",
}

OFF_DIAGONAL = tuple(combinations(range(6), 2))
UPPER_TRIANGLE = tuple(combinations_with_replacement(range(6), 2))
COORDINATE_FORMS = tuple(eye(6).columnspace())
FLUXES = (
    (1, 0, 0, 0, 0, 1),
    (-1, -1, 0, 0, 0, 0),
    (-1, 0, 1, 0, 0, 0),
    (1, 0, 0, 1, 0, 0),
    (1, 0, 0, 0, -1, 0),
    (0, 1, -1, 1, -1, 3),
    (1, 0, -1, -1, 3, -1),
    (1, -3, 1, 1, 0, -1),
    (-3, 1, 1, -1, -1, 0),
    (0, 1, 0, 0, 0, 0),
    (0, 1, 0, 0, 0, 0),
    (0, 0, -1, 0, 0, 0),
    (0, 0, 0, -1, 0, 0),
    (0, 0, 0, 0, -1, 0),
    (0, 0, 0, 0, 1, 0),
    (0, 0, 0, 0, 0, -2),
)
SIGNED_MOMENT = Matrix((
    (0, 1, -1, 1, -1, 1),
    (1, -2, 0, 0, 0, 0),
    (-1, 0, 2, 0, 0, 0),
    (1, 0, 0, 2, 0, 0),
    (-1, 0, 0, 0, -2, 0),
    (1, 0, 0, 0, 0, 0),
))


def pfaffian(form):
    a, b, c, d, e, f = form
    return a * f - b * e + c * d


def outer(vector):
    return vector * vector.T


def load_sources():
    namespaces = []
    for name, digest in SOURCES.items():
        path = Path(__file__).with_name(name)
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"源证书与登记字节不符：{name}")
        if path.suffix == ".py":
            namespaces.append(runpy.run_path(str(path)))
    return namespaces


def check_moment_lattice(algebra, metric, inverse, star, wedge):
    """以偶对角坐标取 Smith 整核，再在整核列上取 Hermite 正规形。"""
    assert star * star == 5 * eye(6) and star.T * wedge * star == 5 * wedge
    basis = []
    stress_columns = []
    unit_stresses = [
        Matrix(algebra["stress"](metric, inverse, tuple(unit)))
        for unit in COORDINATE_FORMS
    ]
    for i, j in UPPER_TRIANGLE:
        left, right = COORDINATE_FORMS[i], COORDINATE_FORMS[j]
        basis.append(left * right.T + right * left.T)
        polarized = Matrix(algebra["stress"](metric, inverse, tuple(left + right)))
        polarized -= unit_stresses[i] + unit_stresses[j]
        stress_columns.append(polarized.reshape(16, 1))

    equations = []
    for moment in basis:
        residual = star * moment - moment * star.T
        equations.append(Matrix([residual[i, j] for i, j in OFF_DIAGONAL]))
    operator = Matrix.hstack(*equations)
    smith, left, right = smith_normal_decomp(operator, domain=ZZ)
    assert left * operator * right == smith
    assert smith.is_diagonal()
    assert abs(left.det()) == abs(right.det()) == 1
    invariants = tuple(abs(value) for value in smith.diagonal() if value)
    assert invariants == (1, 1, 1, 1, 2, 2, 2, 2, 2)
    rank = len(invariants)
    hermite = hermite_normal_form(right[:, rank:])
    assert hermite.shape == (21, 12)
    assert operator * hermite == zeros(15, 12)

    direct = Matrix.hstack(*stress_columns)
    assert direct.rank() == rank
    assert direct.rref()[0][:rank, :] == operator.rref()[0][:rank, :]
    for moment, stress in zip(basis, stress_columns):
        transformed = star * moment * star.T
        coordinates = Matrix([
            transformed[i, j] / (2 if i == j else 1) for i, j in UPPER_TRIANGLE
        ])
        assert direct * coordinates == -5 * stress

    pf_functional = Matrix([[(wedge * moment).trace() / 2 for moment in basis]])
    image = tuple(map(int, pf_functional * hermite))
    assert gcd(*image) == 1
    assert any(abs(value) == 1 for value in image)
    assert star * SIGNED_MOMENT == SIGNED_MOMENT * star.T
    assert (wedge * SIGNED_MOMENT).trace() == 2
    assert all(value % 2 == 0 for value in SIGNED_MOMENT.diagonal())
    assert SIGNED_MOMENT[1, 1] == -2
    return {
        "smith_nonzero": tuple(map(int, invariants)),
        "kernel_rank": hermite.cols,
        "hermite_columns_by_row": [tuple(map(int, row)) for row in hermite.tolist()],
        "pf_on_hermite_columns": image,
        "pf_gcd": gcd(*image),
    }


def check_fluxes(algebra, metric, inverse, star, wedge):
    """核对实际平方和、无迹、应力与十五条无指标线的和乐。"""
    flux_columns = tuple(map(Matrix, FLUXES))
    assert sum(flux_columns, zeros(6, 1)) == zeros(6, 1)
    moments = sum(map(outer, flux_columns), zeros(6))
    padding = sum(
        (5 * outer(unit) + outer(star * unit)
         for unit in (COORDINATE_FORMS[i] for i in (0, 1, 4, 5))),
        zeros(6),
    )
    assert moments == SIGNED_MOMENT + padding
    assert star * moments == moments * star.T
    assert all(moments[:i, :i].det() > 0 for i in range(1, 7))
    indices = tuple(map(pfaffian, FLUXES))
    assert indices == (1,) + (0,) * 15
    assert (wedge * moments).trace() == 2 * sum(indices)

    stress = sum(
        (Matrix(algebra["stress"](metric, inverse, form)) for form in FLUXES), zeros(4)
    )
    assert stress == zeros(4)

    metric_matrix = Matrix(metric)
    phase = tuple(Rational(number, 17) for number in (1, 2, 4, 8))
    phases = (tuple(-15 * value for value in phase),) + (phase,) * 15
    assert tuple(map(sum, zip(*phases))) == (0,) * 4
    assert Matrix(algebra["skew"](FLUXES[0])).det() == 1
    directions = []
    bounds = []
    for form in FLUXES[1:]:
        skew = algebra["skew"](form)
        assert Matrix(skew).rank() == 2
        best = None
        for direction in product((-1, 0, 1), repeat=4):
            if not any(direction) or any(algebra["apply"](skew, direction)):
                continue
            _, _, distance = algebra["null_cycle_phase"](form, phase, direction)
            length_squared = (Matrix(direction).T * metric_matrix * Matrix(direction))[0]
            bound = 4 * distance**2 / length_squared
            if best is None or bound > best[0]:
                best = (bound, direction)
        assert best is not None and best[0] > 0
        bound, direction = best
        bounds.append(bound)
        directions.append(direction)
    assert min(bounds) == Rational(2, 289)

    return indices, {
        "fluxes": FLUXES,
        "moment_matrix": [tuple(map(int, row)) for row in moments.tolist()],
        "moment_determinant": int(moments.det()),
        "trace_stress": [tuple(map(int, row)) for row in stress.tolist()],
        "line_pfaffians": indices,
        "null_line_holonomy_numerator": (1, 2, 4, 8),
        "null_line_holonomy_denominator": 17,
        "null_cycles": directions,
        "null_D_squared_lower_over_pi_squared": str(min(bounds)),
        "continuum_kernel_positive_negative": (1, 0),
    }


def check_original_overlap(simplex, smooth, continuum_indices):
    """复用原核及光滑磁通证书，核对见证落入指标公式的适用域。"""
    table = simplex["cone_table"]()
    mass = Rational(139, 40)
    assert simplex["lower_mass"] < mass < simplex["upper_mass"]
    free_degree = sum(sign * count for (value, sign), count in table.items() if value < mass)
    assert free_degree == 3
    simplex["sharp_gap_bounds"]()
    smooth["clifford_sign"]()
    smooth["smooth_flux"]()
    side = 60000
    max_flux = max(abs(value) for form in FLUXES for value in form)
    turns = Rational(max_flux, side**2)
    assert turns <= Rational(1, 2**29)
    smooth["interpolation_mesh"](side**2, max_flux)
    lattice_indices = tuple(-free_degree * value for value in continuum_indices)
    assert lattice_indices == (-3,) + (0,) * 15
    return {
        "wilson_mass": str(mass),
        "positive_free_jacobian_degree": int(free_degree),
        "side": side,
        "maximum_plaquette_turns": str(turns),
        "line_overlap_indices_original_sign": lattice_indices,
        "total_overlap_index_original_sign": sum(lattice_indices),
    }


def main():
    if not __debug__:
        raise SystemExit("复算须启用断言。")
    algebra, coupled, simplex, smooth = load_sources()
    metric, inverse, star_entries = coupled["check_native_metric"](algebra)
    star = Matrix(star_entries)
    wedge = Matrix(algebra["WEDGE"])
    lattice = check_moment_lattice(algebra, metric, inverse, star, wedge)
    indices, fluxes = check_fluxes(algebra, metric, inverse, star, wedge)
    overlap = check_original_overlap(simplex, smooth, indices)
    print(json.dumps({"moment_lattice": lattice, "witness": fluxes, "overlap": overlap},
                     ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
