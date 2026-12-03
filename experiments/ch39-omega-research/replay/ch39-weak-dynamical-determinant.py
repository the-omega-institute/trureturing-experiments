"""Check the finite arithmetic in the weak–color determinant calculation."""

from fractions import Fraction as Q
from itertools import product
from hashlib import sha256
import json
from pathlib import Path


MODEL_PIN = "afd6de1a712f8f59cc676dddf3c400b5cf141c5c"
MODEL_INPUTS = {
    "ch39-central-weak-vortex.json": "64762900f5e3a3fd8234a32539664a44b2ce9dce1f4a854ce5e1eb6b1575bc17",
    "ch39-central-weak-vortex.md": "3821c4356c1647a8c0970d44a4162ddc24c66eab9e2df265cd249c10b9efa2aa",
    "ch39-central-weak-vortex.py": "10784c80f3070927e536dce9b1c64702d96946cca5c41d483c84890c592e77fe",
    "ch39-five-current-free-condensates.md": "8cdb3bbe74432eaab0a314e119be7252d5071ab24b60aa35ca955b889a4e0c19",
    "ch39-theta-triple-all-couplings.json": "c62ffc56a0125ad5235e4f69aa071f100b43ec07cfaedc70651da9d21d855dee",
    "ch39-theta-triple-all-couplings.md": "16d0826971062f93070cddb644d7572dbc55de3423b6e9fbdaab683f41901d25",
    "ch39-theta-triple-all-couplings.py": "0ddcd229014495b7bea345dda223727e849edca7d2a16c66f351f785265699c9",
    "ch39-three-condensate-vortex-shape.json": "b11f3117784a2372f22890086b485dd92c1d9b7088757b0c7bae7f452f2b3964",
    "ch39-three-condensate-vortex-shape.md": "5e126cd7feb6e7d68014cb7a891841bc1e3dfc5f684a2c15340b782d7797031d",
    "ch39-three-condensate-vortex-shape.py": "a4a984072930b9e7502eed6ce67fa449da4250ff7ddef41059f83a40cb2f371b",
    "ch39-three-family-flux-proton-remnant-mass-obstruction.md": "9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571",
    "ch39-vortex-seven-chiral-kernels.md": "3f8928cf462c0c4dfb06d44c4adf49c02e5cb91a65bea574def341473bd60d9a",
    "ch39-vortex-zeta-holonomy.md": "bd8d5234c055fcec371095e09c6a6eb7aa4e51c2b553780b8eb8676f198162f6",
}


def check_energy():
    cases = 0
    for weak, color, b, quartic, vacuum, trace, diagonal, off_diagonal, section in product(
        [Q(1), Q(7, 3)], [Q(1), Q(2, 5)], [Q(3), Q(9, 4)], [Q(1, 5), Q(3, 2)],
        [Q(1), Q(12)], [Q(-2), Q(3, 5)], [Q(-1), Q(4, 3)], [Q(2), Q(-1, 4)],
        [(Q(0), Q(2)), (Q(3, 5), Q(4, 7))],
    ):
        a_from_weak = Q(2, 2) / weak
        a_from_color = Q(3, 2) * Q(2, 3) ** 2 / color
        a = a_from_weak + a_from_color
        h = 1 / a
        critical = (weak + h) / 4
        x, y = section
        n = x**2 + y**2
        traceless_moment = (x**2 - y**2) / 2
        mixing_moment = x * y
        actual_trace = b + trace

        weak_curvature_norm = (actual_trace + diagonal)**2 + (actual_trace - diagonal)**2 + 2 * off_diagonal**2
        color_curvature_norm = 3 * (-2 * actual_trace / 3)**2
        gauge_density = weak_curvature_norm / (2 * weak) + color_curvature_norm / (2 * color)
        magnetic_density = (actual_trace + diagonal) * x**2 + (actual_trace - diagonal) * y**2 + 2 * off_diagonal * x * y

        symmetric_density = a * b**2 + quartic * vacuum**2
        direct = gauge_density + magnetic_density + quartic * (n - vacuum)**2
        mu = 2 * quartic * vacuum - b
        central_square = a * (trace + h * n / 2)**2
        traceless_square = ((diagonal + weak * traceless_moment)**2 + (off_diagonal + weak * mixing_moment)**2) / weak
        completed = symmetric_density + central_square + traceless_square - mu * n + (quartic - critical) * n**2
        assert direct == completed + 2 * a * b * trace

        tau = 2 * critical * vacuum
        s = 2 * (tau - b) / h
        direct_critical = gauge_density + magnetic_density + critical * (n - vacuum)**2
        shifted = a * b**2 + critical * vacuum**2 - (tau - b)**2 / h
        shifted += a * (trace + h * (n - s) / 2)**2 + traceless_square
        assert direct_critical == shifted + (2 * a * b + s) * trace

        r = 2 * b / (weak * vacuum)
        direct_reweighted = gauge_density + r * magnetic_density + quartic * (n - vacuum)**2
        split = a * b**2 + b**2 / weak + (quartic - r**2 * critical) * (n - vacuum)**2
        split += a * (trace + r * h * (n - vacuum) / 2)**2
        split += ((diagonal + r * weak * traceless_moment)**2 + (off_diagonal + r * weak * mixing_moment)**2) / weak
        assert direct_reweighted == split + (2 * a * b + r * vacuum) * trace
        cases += 1
    return cases


def check_chambers():
    middle = Q(3, 2)
    wall_samples = (Q(1, 4), Q(1, 2), Q(1), Q(3, 2), Q(2))
    expected = [
        (1, [0, 1], []),
        (1, [0], [(1, 2)]),
        (2, [0], []),
        (2, [], [(0, 3)]),
        (3, [], []),
    ]
    result = []
    for alpha, (maximum, saturation_degrees, split_degrees) in zip(wall_samples, expected):
        d_upper = middle + alpha
        h_upper = middle - alpha
        candidate_line_degrees = range(-10, 10)
        assert max(d for d in candidate_line_degrees if d < d_upper) == maximum
        assert [d for d in range(10) if d < h_upper] == saturation_degrees
        assert [(d, 3 - d) for d in range(10) if d == h_upper and 3 - d == d_upper] == split_degrees
        for d in candidate_line_degrees:
            # Divide the total maximal weights by 2*pi/g^2.
            total_weight = lambda x, y: (middle - d) * (y - x) - alpha * (x + y)
            assert total_weight(-1, -1) > 0
            assert (total_weight(0, 1) > 0) == (d < h_upper)
            assert (total_weight(-1, 0) > 0) == (d < d_upper)
        result.append([str(alpha), maximum, saturation_degrees, split_degrees])
    return result


def check_critical_energy():
    cases = 0
    for weak, color, b in product((Q(1), Q(7, 3)), (Q(1), Q(2, 5)), (Q(3), Q(9, 4))):
        a = 1 / weak + Q(2, 3) / color
        h = 1 / a
        critical = (weak + h) / 4
        onset = b / (2 * critical)
        endpoint = 2 * b / weak
        harmonic_trace = a * b**2
        assert 0 < onset < endpoint

        for x, mean, energy, slope in (
            (onset, Q(0), harmonic_trace + critical * onset**2, b),
            (endpoint, endpoint, harmonic_trace + b**2 / weak, Q(0)),
        ):
            mu = 2 * critical * x - b
            assert 2 * mu / h == mean
            assert harmonic_trace + critical * x**2 - mu**2 / h == energy
            assert 2 * critical * (x - mean) == slope
        assert (endpoint - Q(0)) / (endpoint - onset) == 4 * critical / h

        # Give two equal-area samples opposite deviations from the mean.
        mean = endpoint / 2
        deviation = endpoint / 4
        curvatures = [b - h * (n - mean) / 2 for n in (mean - deviation, mean + deviation)]
        assert sum(curvatures) / 2 == b
        assert a * sum(f**2 for f in curvatures) / 2 == harmonic_trace + h * deviation**2 / 4
        for f in curvatures:
            assert 2 * f + 3 * (-2 * f / 3) == 0
        cases += 1
    return cases


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    for name, digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source digest changed for {name}")
    h = 1 / (1 + Q(2, 3))
    critical = (1 + h) / 4
    assert (h, critical) == (Q(3, 5), Q(2, 5))
    critical_walls_in_pi_units = [6 / (1 + h), (6 + 2 * h) / (1 + h), Q(6)]
    assert critical_walls_in_pi_units == [Q(15, 4), Q(9, 2), Q(6)]
    assert Q(11, 3)**2 > 13 and Q(9, 2)**2 < 21
    maximum_curvature_error = (8 - Q(14, 6)**2) / 3
    assert maximum_curvature_error == Q(23, 27)
    assert maximum_curvature_error < (9 - Q(12, 6)**2) / 3
    assert ((1 + Q(1, 16)) / (1 - Q(1, 16)))**2 < 2
    print(json.dumps({
        "source_commit": MODEL_PIN,
        "source_digests_checked": len(MODEL_INPUTS),
        "energy_and_shift_fraction_cases": check_energy(),
        "critical_energy_endpoints_slope_and_trace_variance_cases": check_critical_energy(),
        "alpha_sample_max_strict_line_degree_strict_higgs_degrees_equality_splits": check_chambers(),
        "critical_coefficient_equal_unit_color_and_weak": str(critical),
        "critical_walls_equal_unit_color_and_weak_in_pi_units": list(map(str, critical_walls_in_pi_units)),
        "sufficient_curvature_error_bound_for_both_chiral_gaps": str(maximum_curvature_error),
    }, indent=2))


if __name__ == "__main__":
    main()
