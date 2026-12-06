"""Certify whitening from retained failures of the maximal clock instrument."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path


def sqrt_bounds(radicand):
    """Enclose a positive square root in a rational interval."""
    scale = 10**12
    scaled_square = radicand * scale**2
    units = isqrt(scaled_square.numerator // scaled_square.denominator)
    lower, upper = Q(units, scale), Q(units + 1, scale)
    assert lower**2 <= radicand < upper**2
    return lower, upper


def verify_instrument(x, clock):
    gaussian, hermitian = clock["Gaussian"], clock["hermitian"]
    adjoint, multiply = clock["adjoint"], clock["multiply"]
    congruence, determinant = clock["congruence"], clock["determinant"]
    identity = hermitian(Q(1), gaussian(), Q(1))
    base_trace = Q(7, 4)
    base = hermitian(Q(1), gaussian(), Q(3, 4))

    u = x**2 + Q(1, 4)
    gram_trace = 2 + u
    gap_squared = u * (u + 4)
    carried_trace = 2 + x**2
    weight = carried_trace / base_trace
    gram_directions = []
    for sign in (-1, 1):
        z = gaussian(Q(sign, 2), x)
        transport = adjoint(clock["shear"](z.scale(-1)))
        gram = multiply(adjoint(transport), transport)
        assert z.norm_squared() == u
        assert gram == hermitian(1 + u, z.scale(-1), Q(1))
        assert determinant(gram) == gaussian(Q(1))

        carried = congruence(transport, base)
        assert carried[0][0] + carried[1][1] == gaussian(carried_trace)
        assert determinant(carried) == gaussian(Q(3, 4))
        assert (gram[0][0] + gram[1][1].scale(Q(3, 4))).scale(1 / base_trace) == gaussian(weight)

        # M = 2G - tr(G)I. Its two spectral projectors are (I ± M/gap)/2.
        direction = tuple(
            tuple(entry.scale(2) - diagonal.scale(gram_trace)
                  for entry, diagonal in zip(gram_row, identity_row))
            for gram_row, identity_row in zip(gram, identity)
        )
        assert direction == adjoint(direction)
        assert direction[0][0] + direction[1][1] == gaussian()
        assert multiply(direction, direction) == hermitian(gap_squared, gaussian(), gap_squared)
        gram_directions.append(direction)

    # In I-G/lambda_plus, the top projector has coefficient zero.
    # The bottom projector has coefficient gap/lambda_plus.
    gap_low, gap_high = sqrt_bounds(gap_squared)
    eigenvalue_low, eigenvalue_high = (gram_trace + gap_low) / 2, (gram_trace + gap_high) / 2
    assert 0 < gap_low < gap_high < eigenvalue_low
    p_low, p_high = weight / eigenvalue_high, weight / eigenvalue_low
    assert Q(32, 63) < p_low < p_high < 1

    # Tr(F_0 F_1) for F_s = (I - M_s/gap)/2.
    cross = multiply(*gram_directions)
    trace_cross = cross[0][0] + cross[1][1]
    assert trace_cross.imag == 0
    overlap_squared = (2 + trace_cross.real / gap_squared) / 4
    assert overlap_squared == 1 - 1 / gap_squared
    assert 0 < overlap_squared < 1
    if x == 0:
        assert gap_squared == Q(17, 16) and overlap_squared == Q(1, 17)
        root_low, root_high = sqrt_bounds(Q(17))
        midpoint_bounds = Q(64, 7) / (9 + root_high), Q(64, 7) / (9 + root_low)
        assert p_low <= midpoint_bounds[0] < midpoint_bounds[1] <= p_high
        assert Q(2, 3) < p_low < p_high < Q(7, 10)
    return (p_low, p_high), overlap_squared


def verify_whitening(walsh, identified, flip_rate, eta):
    labels = walsh["LABELS"]
    assert 0 < flip_rate <= 1
    for label in labels:
        spin, _ = label
        row = walsh["pinched_walsh_row"](label, eta)
        output = [Q(0)] * len(labels)
        for outcome, probability in ((spin, identified), (1 - spin, Q(0)), (None, 1 - identified)):
            for read_index, (read_spin, _) in enumerate(labels):
                mass = probability * row[read_index]
                flip = flip_rate if outcome == read_spin else Q(0)
                output[read_index] += (1 - flip) * mass
                for target_index, (target_spin, _) in enumerate(labels):
                    if target_spin != read_spin:
                        output[target_index] += flip * mass / 4
        assert all(mass >= 0 for mass in output) and sum(output) == 1
        assert tuple(output) == walsh["whiten"](row)
        assert walsh["spin_marginal"](output) == (Q(1, 2), Q(1, 2))


def main():
    parent = Path(__file__).resolve().parent.parent
    clock = run_path(str(parent / "null-holonomy-clock/ch39-null-holonomy-clock.py"))
    fixed_distortion = run_path(str(parent / "walsh-fixed-clock-distortion/walsh_fixed_clock_distortion.py"))
    walsh = run_path(str(parent / "walsh-state-selected-clock/walsh_state_selected_clock.py"))
    outward_decimal = fixed_distortion["outward_decimal"]
    eta = Q(1, 2)
    matching_spin = 1 - eta / 2
    needed_click = (matching_spin - Q(1, 2)) / matching_spin
    assert needed_click == Q(1, 3)

    fixtures = (
        (Q(0), 2, Q(9, 40)),
        (Q(1), 13, Q(13, 400)),
        (Q(2), 65, Q(627, 100000)),
    )
    for x, attempts, click in fixtures:
        (p_low, p_high), overlap_squared = verify_instrument(x, clock)
        overlap_low, overlap_high = sqrt_bounds(overlap_squared)
        # E_s = t(I-F_{1-s}), so wrong clicks vanish by orthogonality.
        # At t=1/(1+c), the largest eigenvalue of their sum is one.
        # The certificate below validates the smaller scale
        # t = click/[(1-p)(1-c²)], with unconditional click probability exact.
        best_click_low = (1 - p_high) * (1 - overlap_high)
        best_click_high = (1 - p_low) * (1 - overlap_low)
        assert 0 < click < best_click_low <= best_click_high < 1
        scale_upper = click / ((1 - p_high) * (1 - overlap_squared))
        assert 2 - 2 * scale_upper > 0
        assert 1 - 2 * scale_upper + scale_upper**2 * (1 - overlap_squared) > 0
        assert 1 - (1 - best_click_high)**(attempts - 1) < needed_click
        identified = 1 - (1 - click)**attempts
        assert needed_click <= identified < 1
        verify_whitening(walsh, identified, needed_click / identified, eta)

        # The flag sector has zero log-likelihood. The success sector has
        # the old first and second moments, each multiplied by p.
        _, _, entropy, variance = fixed_distortion["verify"](x, clock)
        d_low, d_high = entropy
        v_low, v_high = variance
        erased_entropy = p_low * d_low, p_high * d_high
        erased_variance = (
            p_low * (v_low + (1 - p_high) * d_low**2),
            p_high * (v_high + (1 - p_low) * d_high**2),
        )
        print(f"x={x} p in {outward_decimal((p_low, p_high))}, c²={overlap_squared}")
        print(f"  {attempts} attempts, click={click}, all eight targets exact")
        print(f"  erased D in {outward_decimal(erased_entropy)}, V in {outward_decimal(erased_variance)}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    main()
