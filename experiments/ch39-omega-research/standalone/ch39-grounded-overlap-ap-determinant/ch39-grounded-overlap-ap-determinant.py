"""Enclose the source-free Dirac weight for one common spin structure."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import runpy
import sys

from flint import acb_mat, arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
KERNEL_SOURCE = "ch39-grounded-overlap-unit-flux.py"
KERNEL_PIN = "62e30244895b3e3d5a04ec6eebbad3d065386436"
KERNEL_HASH = "f26bae747253822c33ccd47302cf8c29ecc9c5d6f27b5c817b728cc0f73d3f9c"
SIDE = 3


def load_kernel_source():
    script = HERE / KERNEL_SOURCE
    assert sha256(script.read_bytes()).hexdigest() == KERNEL_HASH
    return runpy.run_path(str(script))


def antiperiodic_time(kernel, sites):
    """Change the sign of both orientations of each temporal seam entry."""
    volume = len(sites)
    index = {site: i for i, site in enumerate(sites)}
    for spatial in product(range(SIDE), repeat=3):
        end = index[(*spatial, SIDE - 1)]
        start = index[(*spatial, 0)]
        for a, b in product(range(4), repeat=2):
            row, column = a * volume + end, b * volume + start
            kernel[row, column] = -kernel[row, column]
            kernel[column, row] = -kernel[column, row]


def exact_ball(rational):
    return arb(fmpq(rational.numerator, rational.denominator))


def checked_interval(value, limits):
    lower, upper = (exact_ball(Fraction(endpoint)) for endpoint in limits)
    assert lower < value < upper, (value, limits)
    return limits


def magnetic_block(kernel, gamma5, mass, prior):
    error = prior["ERROR"]
    inertia, diagonal, q = prior["validated_congruence"](kernel)
    assert all(Fraction(1, 4) < abs(value) < 10 for value in diagonal)
    assert inertia(Fraction(-1, 4)) == inertia(Fraction(1, 4))
    counts = inertia(Fraction(0))
    index = (counts["negative"] - counts["positive"]) // 2
    assert index == (-1 if mass == 1 else 0)
    wilson_gap = min(map(abs, diagonal))

    # Enclose Gamma D by Gamma + Q sign(diag(diagonal)) Q*, as in the
    # periodic proof. The same estimates apply to the validated AP kernel.
    size = q.nrows()
    signed_q = acb_mat(size, size, [
        value if diagonal[i % size] > 0 else -value
        for i, value in enumerate(q.entries())
    ])
    approximation = gamma5 + signed_q * q.conjugate().transpose()
    del signed_q, q
    overlap_diagonal = prior["validated_congruence"](approximation)[1]
    assert all(abs(value) < 10 for value in overlap_diagonal)

    # The second congruence contributes 50 errors and the sign 210.
    radius = 260 * error
    zero_count = abs(index)
    magnitudes = sorted(map(abs, overlap_diagonal))
    assert all(value < radius for value in magnitudes[:zero_count])
    nonzero = magnitudes[zero_count:]
    assert all(value - radius > 1 for value in nonzero)
    nonzero_balls = [arb(exact_ball(value), exact_ball(radius)) for value in nonzero]
    log_det_reduced = sum(
        (value.log() for value in nonzero_balls), arb(0)
    )
    wilson_limits, overlap_limits = {
        1: (["0.34166160", "0.34166162"], ["1.36854393", "1.36854394"]),
        -1: (["1.64332056", "1.64332058"], ["1.90147083", "1.90147085"]),
    }[mass]
    return {
        "wilson_inertia": counts,
        "index_nplus_minus_nminus": index,
        "overlap_nullity": zero_count,
        "wilson_gap_open_interval": checked_interval(
            arb(exact_ball(wilson_gap), exact_ball(50 * error)), wilson_limits
        ),
        "nonzero_overlap_gap_open_interval": checked_interval(nonzero_balls[0], overlap_limits),
    }, log_det_reduced


def flat_block(mass):
    # (1 - cos p, sin^2 p), spatially periodic and temporally antiperiodic.
    periodic = [(Fraction(0), Fraction(0))] + [(Fraction(3, 2), Fraction(3, 4))] * 2
    antiperiodic = [(Fraction(1, 2), Fraction(3, 4))] * 2 + [(Fraction(2), Fraction(0))]
    log_det = arb(0)
    gap_squared = []
    for momentum in product(periodic, periodic, periodic, antiperiodic):
        a = sum(x for x, _ in momentum) - mass
        s2 = sum(s for _, s in momentum)
        h2 = a*a + s2
        gap_squared.append(h2)
        assert h2 > 0
        assert a > 0 or (mass == 1 and a == Fraction(-1, 2) and h2 == 1)
        # D has four equal singular values sqrt(d2) in this spin block.
        d2 = 2 + 2 * exact_ball(a) / exact_ball(h2).sqrt()
        log_det += 2 * d2.log()
    assert min(gap_squared) == (1 if mass == 1 else 3)
    if mass == 1:
        assert (Fraction(-1, 2), Fraction(1)) == (antiperiodic[0][0] - mass, min(gap_squared))
    return log_det


def main():
    if not __debug__ or len(sys.argv) != 1:
        raise SystemExit("Run with assertions enabled and with the two pinned inputs beside this file.")
    prior = load_kernel_source()
    ctx.prec = 96
    ctx.threads = 1
    ranks = prior["arithmetic_mass"](HERE / prior["INPUT"])
    gamma5, kernels = prior["magnetic_kernel"](SIDE)
    sites = list(product(range(SIDE), repeat=4))

    blocks = {}
    log_coefficient = arb(0)
    for mass in (1, -1):
        kernel = kernels.pop(mass)
        antiperiodic_time(kernel, sites)
        block, log_magnetic = magnetic_block(kernel, gamma5, mass, prior)
        del kernel
        blocks[str(mass)] = {"shell_multiplicity": ranks[mass], **block}
        log_coefficient += ranks[mass] * (log_magnetic - flat_block(mass))

    flux_index = sum(b["shell_multiplicity"] * b["index_nplus_minus_nminus"] for b in blocks.values())
    flux_nullity = sum(b["shell_multiplicity"] * b["overlap_nullity"] for b in blocks.values())
    assert flux_nullity == -flux_index == 3
    periodic_modes = prior["neutral_vacuum"](ranks)["overlap_zero_modes"]
    periodic_flat_nullity = sum(periodic_modes.values())
    assert periodic_flat_nullity == 12
    output = {
        "pinned_inputs": {
            KERNEL_SOURCE: {"commit": KERNEL_PIN, "sha256": KERNEL_HASH},
            prior["INPUT"]: {"commit": prior["PIN"], "sha256": prior["INPUT_SHA256"]},
        },
        "lattice_side": SIDE,
        "maximum_matrix_dimension": 4 * SIDE**4,
        "full_dirac_dimension": 4 * SIDE**4 * sum(ranks.values()),
        "spin_structure": "periodic in space, antiperiodic in time",
        "flux_k12_k34": [1, 1],
        "flux_blocks": blocks,
        "flux_index_nplus_minus_nminus": flux_index,
        "flux_overlap_zero_modes": {"positive_chirality": 0, "negative_chirality": flux_nullity},
        "flat_index_nplus_minus_nminus": 0,
        "flat_overlap_nullity": 0,
        "flat_wilson_and_overlap_gaps": 1,
        "regulator": "(1 - mu/2)*D + mu*I",
        "flux_over_flat_leading_mu_exponent": flux_nullity,
        "flux_over_flat_leading_coefficient_open_interval": checked_interval(
            log_coefficient.exp(), ["2.4798", "2.4800"]
        ),
        "periodic_flat_overlap_zero_modes": periodic_modes,
        "periodic_flux_over_flat_leading_mu_exponent": flux_nullity - periodic_flat_nullity,
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
