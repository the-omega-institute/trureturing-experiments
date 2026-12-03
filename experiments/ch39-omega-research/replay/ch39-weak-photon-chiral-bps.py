"""Replay finite arithmetic for the fixed-flux photon and chiral calculation."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-central-weak-vortex.md": "3821c4356c1647a8c0970d44a4162ddc24c66eab9e2df265cd249c10b9efa2aa",
    "ch39-weak-phase-diagram.md": "b7b99acbf9f8f6bc5542380b7f0b7fd5999bfe84a3edc6ea0a848429bbdf5457",
    "ch39-photon-flux-window.md": "d4e360b377bfdc9263cb019247d8197112b7b3e2eb62a15b17a4568c4cb82084",
    "ch39-weak-adjoint-holonomy.json": "83fe20b4e60a33b7534a21bbd5d2ef3606ce2d05c8ba083c50d2ab85cca48d14",
    "ch39-broken-weak-higgs-five-kernels.json": "7da492482246ff2beb8335cb5b8a45c298cdfc93a06534fad3149da384ae4466",
    "ch39-broken-weak-higgs-five-kernels.md": "b28cfcf11c3351e3ee43d3b2d749b5b3dfa7c61bd94db273b1f0259f7709c581",
    "ch39-vortex-charged-weak-vector.md": "9899713e02b8936a23900403a0949a83d20696679cb7b419e546084de671ca16",
}


def verified_inputs():
    files = {}
    for name, expected in MODEL_INPUTS.items():
        data = Path(__file__).with_name(name).read_bytes()
        if sha256(data).hexdigest() != expected:
            raise ValueError(f"Digest mismatch for {name}")
        files[name] = data
    return files


def flux_checks(max_delta):
    # Flux integers are measured here in units of pi. The offset is odd.
    central_flux = 3
    flux_quantum = 2
    assert central_flux % flux_quantum == 1
    # Integrating the BPS equation forces 0 <= degree < 3/2.
    wall = []
    for degree in range((central_flux - 1) // flux_quantum + 1):
        neutral = flux_quantum * degree
        complement = 2 * central_flux - neutral
        condensate = 2 * (central_flux - neutral)
        root = complement - neutral
        assert condensate > 0 and root == condensate
        wall.append({
            "neutral_degree": degree,
            "root_degree": root // flux_quantum,
            "g_squared_N_over_pi": condensate,
        })
    # When g²N <= pi, the curvature error is below pi/4 since delta < pi/16.
    assert max_delta < Fraction(3, 16)  # pi > 3
    assert Fraction(1, 2) + Fraction(1, 4) < 1
    # The split plane has root field 6 pi and g²v² exceeds 6 pi on the ray.
    assert wall[0]["g_squared_N_over_pi"] * 2 == 12
    return wall


def check_variation_coefficients():
    # Coefficients of the two diagonal curvatures as polynomials in t².
    # The circular root fluctuation contributes -2|f|² and +2|f|².
    for first, second, g_squared, density, f_squared in (
        (Fraction(4), Fraction(2), Fraction(3), Fraction(2), Fraction(5)),
        (Fraction(2), Fraction(4), Fraction(5), Fraction(0), Fraction(3)),
        (Fraction(2), Fraction(1), Fraction(3), Fraction(1, 3), Fraction(2)),
    ):
        curvature_shifts = (-2 * f_squared, 2 * f_squared)
        quadratic = (first * curvature_shifts[0] + second * curvature_shifts[1]) / g_squared
        quadratic += 2 * density * f_squared
        quartic = sum(shift**2 for shift in curvature_shifts) / (2 * g_squared)
        assert quadratic == 2 * (density - (first - second) / g_squared) * f_squared
        assert quartic == 4 * f_squared**2 / g_squared
        if first - second == g_squared * density:
            assert quadratic == 0


def main():
    files = verified_inputs()
    gap = json.loads(files["ch39-broken-weak-higgs-five-kernels.json"])
    adjoint = json.loads(files["ch39-weak-adjoint-holonomy.json"])

    # Conjugation by i times a Pauli axis fixes that axis and reverses the others.
    signs = [[1 if axis == loop else -1 for loop in (1, 3)] for axis in (1, 2, 3)]
    assert signs == adjoint["adjoint_boundary_signs_cycle_1_and_3"]
    assert adjoint["squared_mass_minima_in_pi_squared_units"] == ["A", "A+1/A", "1/A"]

    max_delta = Fraction(gap["gap"]["delta_interval_closed"][1])
    assert max_delta == Fraction(1, 102400000)
    assert gap["gap"]["actual_gap_strict_lower"] == 1
    assert gap["gap"]["critical_quartic_ray_actual_gap_strict_lower"] == 1
    wall = flux_checks(max_delta)
    check_variation_coefficients()

    ranks = {"Q": 6, "L": 2, "u^c": 3, "d^c": 3, "e^c": 1}
    degree_12, degree_34 = adjoint["flavor_line_degrees"]
    indices = {name: rank * degree_12 * degree_34 for name, rank in ranks.items()}
    kernels = {
        name: data["kernel_dimensions_from_proved_gap_and_index"]
        for name, data in gap["representations"].items()
    }
    assert kernels == {name: [index, 0] for name, index in indices.items()}

    return {
        "evidence": "finite exact arithmetic for the adjacent written continuum derivation",
        "source": MODEL_PIN,
        "adjoint_boundary_signs_cycle_1_and_3": signs,
        "adjoint_bottoms_over_pi_squared": adjoint["squared_mass_minima_in_pi_squared_units"],
        "trace_first_excited_over_pi_squared": "4*A",
        "chiral_probe_kernels": kernels,
        "delta_upper_for_q2": str(max_delta),
        "delta_upper_for_joint_no_photon_and_q2": "min(1/102400000, pi*beta/g^2), beta>0",
        "photon_condensate_bound": "g^2*N >= (sqrt(delta+2*pi)-sqrt(delta))^2",
        "photon_condensate_test_rhs_over_pi_strict_upper": "3/4",
        "critical_wall_photon_branches": wall,
        "critical_ray_charged_mass_squared_over_pi_strict_lower": 12,
        "off_diagonal_second_variation_weight": "2*(n - F_+/g^2)",
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(), indent=2))
