"""Certify selected clock characters on the frozen, ordered zero heights."""

from hashlib import sha256
import json
from pathlib import Path

from flint import acb, arb, ctx


CATALOG = Path(__file__).with_name("ch39-prime-two-zero-heights.u96be")
CATALOG_COUNT = 72152
CATALOG_SHA256 = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
CODE_BYTES = 12
SCALE = 2**80
SAMPLE_COUNT = 18038
CHECK_INDICES = (1, 2, 3, 4, 16, 32, 48, 64, 128, 18038, 36076, 54114, 72152)
CHARACTERS = (
    ((1, 2), (-2, 1), (1, 0)),
    ((1, 2), (-2, 1), (0, 1)),
    ((1, 2), (-2, 1), (-1, 1)),
    ((1, 2, 3), (1, -2, 1), (1, 0)),
    ((1, 2, 3), (1, -2, 1), (0, 1)),
    ((1, 2, 3), (1, -2, 1), (-1, 1)),
    ((1, 2, 3), (14, -19, 8), (1, 0)),
    ((1, 2, 4), (4, -4, 1), (1, 0)),
)


def load_codes():
    data = CATALOG.read_bytes()
    assert len(data) == CODE_BYTES * CATALOG_COUNT
    assert sha256(data).hexdigest() == CATALOG_SHA256
    codes = [
        int.from_bytes(data[offset:offset + CODE_BYTES], "big")
        for offset in range(0, len(data), CODE_BYTES)
    ]
    assert 0 < codes[0] and all(a <= b for a, b in zip(codes, codes[1:]))
    assert arb(56000).zeta_nzeros().unique_fmpz() == CATALOG_COUNT
    for index in CHECK_INDICES:
        zero = acb.zeta_zero(index)
        center_error = abs(zero.imag * SCALE - codes[index - 1])
        assert zero.real == arb(1) / 2 and center_error < arb(1) / 2
    return codes


def decimal_interval(value, places=12):
    """Return rational decimal endpoints rounded away from the ball."""
    scaled = value * 10**places
    low = scaled.lower().floor().unique_fmpz()
    high = scaled.upper().ceil().unique_fmpz()
    assert low is not None and high is not None

    def format_endpoint(endpoint):
        endpoint = int(endpoint)
        integral, fractional = divmod(abs(endpoint), 10**places)
        sign = "-" if endpoint < 0 else ""
        return f"{sign}{integral}.{fractional:0{places}d}"

    return [format_endpoint(low), format_endpoint(high)]


def character_interval(codes, dilations, weights, frequency):
    assert sum(r * weight for r, weight in zip(dilations, weights)) == 0
    assert SAMPLE_COUNT * max(dilations) <= len(codes)
    # Integer height sums first, then a half-code error for each original height.
    radius = arb(sum(abs(weight) for weight in weights)) / 2
    half_code_errors = arb(0, radius)
    real_sum, imag_sum = arb(0), arb(0)
    max_real_upper = arb(-2)
    first_angle = None
    for index in range(1, SAMPLE_COUNT + 1):
        center = sum(
            weight * codes[r * index - 1] for r, weight in zip(dilations, weights)
        )
        angle = frequency * (arb(center) + half_code_errors) / SCALE
        sine, cosine = angle.sin_cos()
        real_sum += cosine
        imag_sum += sine
        max_real_upper = max(max_real_upper, cosine.upper())
        if index == 1:
            first_angle = angle
    assert first_angle is not None
    assert max_real_upper < 1
    # A rational lower bound for 1 - Re(character) at every sampled index.
    separation = ((1 - max_real_upper) * 10**18).lower().floor().unique_fmpz()
    assert separation is not None and separation > 0
    return {
        "first_angle_radians": decimal_interval(first_angle),
        "mean_real": decimal_interval(real_sum / SAMPLE_COUNT),
        "mean_imag": decimal_interval(imag_sum / SAMPLE_COUNT),
        "all_samples_one_minus_real_at_least_times_1e18": int(separation),
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable certificate checks.")
    ctx.prec = 192
    codes = load_codes()
    theta_244, theta_724, theta_804 = (
        (1 - arb(chord) / 1734).acos() for chord in (244, 724, 804)
    )
    omega_1 = theta_724 - theta_244
    omega_2 = theta_804 - theta_244
    assert 0 < omega_1 < omega_2
    rows = []
    for dilations, weights, clock in CHARACTERS:
        frequency = clock[0] * omega_1 + clock[1] * omega_2
        rows.append({
            "dilations": dilations,
            "weights": weights,
            "clock": clock,
            **character_interval(codes, dilations, weights, frequency),
        })
    print(json.dumps({
        "catalog_sha256": CATALOG_SHA256,
        "catalog_count": CATALOG_COUNT,
        "independent_height_rechecks": CHECK_INDICES,
        "sample_count_per_character": SAMPLE_COUNT,
        "linearized_character": [1, 0],
        "characters": rows,
    }, indent=2))


if __name__ == "__main__":
    main()
