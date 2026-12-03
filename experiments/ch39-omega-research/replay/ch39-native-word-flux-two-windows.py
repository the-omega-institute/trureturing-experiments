"""Certify the marked native shell word in both fixed magnetic flux windows."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx


MODEL_PIN = "627e1b34486bafbd4cb674db319b2238376b7173"
MODEL_INPUTS = {
    "ch39-shell-clock-holonomy.py":
        "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    "ch39-prime19-signed-curvature-two-windows.py":
        "a9880c72f4ea398e33de6d90447774f4a56f2bfc13fe793268dfc1535b445c98",
}
MARK = (
    ((0, 7, 2, 8, 0), 147),
    ((0, 7, 1, 6, 0), 23),
    ((0, 7, 3, 8, 0), 1),
)
WINDOWS = ((0, 2048, 0, 1561), (2048, 4096, 1561, 3573))


def source_modules():
    root = Path(__file__).resolve().parent
    for name, digest in MODEL_INPUTS.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest, name
    return tuple(run_path(str(root / name)) for name in MODEL_INPUTS)


def marked_word(shell):
    sites, edges, _ = shell["build"]()
    assert (len(sites), len(edges)) == (19, 270)
    path = (0,) + tuple(site for walk, count in MARK for site in walk[1:] * count)
    assert len(path) - 1 == 684 and path[0] == path[-1] == 0
    assert [shell["transport"](walk, edges) for walk, _ in MARK] == [
        ((2, -2), (1, 0)), ((2, 0), (1, 0)), ((2, -1), (842, 85))
    ]
    address, berry = shell["transport"](path, edges)
    assert address == (342, -295) and berry == (842, 85)
    assert shell["transport"](path[::-1], edges) == ((-342, 295), (842, -85))

    # A closed path has zero net change of the indicator of the three inner sites.
    # Clock labels contribute a+b to that change. Neutral steps then require |a+b| hops.
    inner = {6, 7, 8}
    assert all(a + b == int(j in inner) - int(i in inner)
               for (i, j), (a, b, _) in edges.items() if a or b)
    assert sum(map(abs, address)) + abs(sum(address)) == len(path) - 1
    return address, berry


def rates(radius_squared):
    short, medium, long = ((1 - arb(d) / (2 * radius_squared)).acos() for d in (244, 724, 804))
    return medium - short, long - short


def certify_frequency(alpha, beta, address):
    """Rank addresses by rate error before any zero is used."""
    prime_rate = arb(19).log()
    a, b = address
    native_rate = a * alpha + b * beta
    error = abs(native_rate - prime_rate)
    assert arb("0.000037720006") < error < arb("0.000037720007")
    # Relax the path constraint to |m|+|n| <= 684. For each m, only the two
    # integers straddling the real minimizer, clamped to the feasible range, need inspection.
    for m in range(-684, 685):
        real_minimizer = (prime_rate - m * alpha) / beta
        floor = real_minimizer.floor().unique_fmpz()
        assert floor is not None
        lower, upper = abs(m) - 684, 684 - abs(m)
        for n in {max(lower, min(upper, int(floor) + i)) for i in (0, 1)}:
            if (m, n) != address:
                assert error < abs(m * alpha + n * beta - prime_rate)
    return native_rate, native_rate - prime_rate


def ordinates():
    last = WINDOWS[-1][-1]
    zeros = acb.zeta_zeros(1, last + 1)
    assert len(zeros) == last + 1
    assert all(zero.real == arb(1) / 2 for zero in zeros)
    heights = [zero.imag for zero in zeros]
    assert 0 < heights[0] and all(a < b for a, b in zip(heights, heights[1:]))
    for _, cutoff, _, count in WINDOWS:
        assert heights[count - 1] < cutoff < heights[count]
        assert arb(cutoff).zeta_nzeros() == count
        for side in (-1, 1):
            assert (arb(cutoff) + arb(side) / 1024).zeta_nzeros() == count
    return heights


def oriented_sums(heights, width, native_rate, berry):
    scores = {}
    for flux in (1, 3):
        harmonic = 3 // flux
        scale = 2 * (-3 * arb.pi() / (2 * flux)).exp() / width
        forward_phases = [acb(0, -harmonic * height * native_rate).exp() for height in heights]
        reverse_phases = [acb(0, harmonic * height * native_rate).exp() for height in heights]
        forward = scale * sum(forward_phases, acb(0)) * berry.conjugate() ** harmonic
        reverse = scale * sum(reverse_phases, acb(0)) * berry ** harmonic
        paired = (forward + reverse) / 2
        assert reverse.overlaps(forward.conjugate())
        assert paired.imag.contains(0) and paired.real.overlaps(forward.real)
        scores[flux] = forward, reverse, paired.real
    return scores


def cosine_sums(heights, width, radius_squared, address, berry_pair, marked):
    with ctx.workprec(224):
        alpha, beta = rates(radius_squared)
        a, b = address
        real, imaginary = berry_pair
        berry_angle = (arb(3).sqrt() * imaginary / real).atan() if marked else arb(0)
        phases = [height * (a * alpha + b * beta) + berry_angle for height in heights]
        return {
            flux: 2 * (-3 * arb.pi() / (2 * flux)).exp() / width
            * sum(((3 // flux) * phase).cos() for phase in phases)
            for flux in (1, 3)
        }


def certificate():
    shell, prior = source_modules()
    ctx.prec = 160
    bounds = prior["bounds"]
    address, berry_pair = marked_word(shell)
    native_rate, rate_error = certify_frequency(*rates(shell["R"]), address)
    real, imaginary = berry_pair
    raw_berry = acb(real, arb(3).sqrt() * imaginary)
    raw_berry /= abs(raw_berry)
    assert abs(raw_berry).contains(1)
    heights = ordinates()

    results = {}
    common = {}
    for label, berry in (("marked", raw_berry), ("zero_height_corrected", acb(1))):
        windows = []
        gaps = []
        for lo, hi, start, stop in WINDOWS:
            sample = heights[start:stop]
            scores = oriented_sums(sample, hi - lo, native_rate, berry)
            independent = cosine_sums(sample, hi - lo, shell["R"], address, berry_pair, label == "marked")
            for flux, (_, _, paired_real) in scores.items():
                assert paired_real.overlaps(independent[flux])
                assert bounds(paired_real, 12) == bounds(independent[flux], 12)
            one, three = (scores[flux][2] for flux in (1, 3))
            assert three < one < 0
            gap = one - three
            gaps.append(gap)
            windows.append({
                "height_window": "[0,2048]" if lo == 0 else "(2048,4096]",
                "zero_ordinals_inclusive": [start + 1, stop],
                "count": len(sample),
                "sectors_endpoints_times_1e12": {
                    str(flux): {
                        "forward_real": bounds(forward.real, 12),
                        "forward_imaginary": bounds(forward.imag, 12),
                        "reverse_real": bounds(reverse.real, 12),
                        "reverse_imaginary": bounds(reverse.imag, 12),
                        "paired_real": bounds(paired_real, 12),
                    }
                    for flux, (forward, reverse, paired_real) in scores.items()
                },
                "gap_endpoints_times_1e12": bounds(gap, 12),
                "sharp_coupling_lower_limit_endpoints_times_1e9": bounds(18 / gap, 9),
            })
        assert gaps[1] < gaps[0] or gaps[0] < gaps[1]
        worst = 0 if gaps[0] < gaps[1] else 1
        common[label] = 18 / gaps[worst]
        results[label] = {
            "windows": windows,
            "limiting_window": windows[worst]["height_window"],
            "sharp_common_coupling_lower_limit_endpoints_times_1e9": bounds(common[label], 9),
        }

    all_cases = max(common.values())
    first_integer_above = int(all_cases.floor().unique_fmpz()) + 1
    assert first_integer_above - 1 < all_cases < first_integer_above
    return {
        "model_pin": MODEL_PIN,
        "model_inputs_sha256": MODEL_INPUTS,
        "software": {"python-flint": __version__, "FLINT": __FLINT_VERSION__, "primary_precision_bits": 160,
                     "cosine_precision_bits": 224},
        "word": {
            "marked_loops_and_repetitions": MARK,
            "steps": 684,
            "address": address,
            "berry_primitive_in_basis_1_i_sqrt3": berry_pair,
            "berry_radians_endpoints_times_1e15": bounds(raw_berry.arg(), 15),
            "native_rate_endpoints_times_1e15": bounds(native_rate, 15),
            "native_rate_minus_log19_endpoints_times_1e15": bounds(rate_error, 15),
            "amplitude": 1,
            "fitted_offset": None,
        },
        "cutoff_neighbors_endpoints_times_1e9": {
            str(cutoff): {str(index): bounds(heights[index - 1], 9) for index in (count, count + 1)}
            for _, cutoff, _, count in WINDOWS
        },
        "flux_scores": results,
        "strict_ranking_for_either_orientation_in_both_windows": [3, 1, 2, 4, 5, "ascending_tail"],
        "sharp_common_lower_limit_all_cases_endpoints_times_1e9": bounds(all_cases, 9),
        "smallest_integer_coupling_for_all_cases": first_integer_above,
        "evidence": "exact integer shell transport and finite Arb enclosures with analytic sector comparison",
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(certificate(), indent=2, allow_nan=False))
