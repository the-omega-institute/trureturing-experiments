"""Prove the fixed-temperature flux threshold with finite rational arithmetic."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

MODEL_PIN = "7ae6603ce787cdae5de1ce94f308bb7e39c05231"
SOURCE = "ch39-prime-cubic-flux-selector.json"
MODEL_INPUTS = {SOURCE: "70c2ee882f43e54413642c8599874b32c9697148205c7bd6df4b8d6ad4af7f70"}


def positive_series_bounds(argument, *, bessel, degree):
    """Sum terms 0..degree; subsequent positive ratios decrease."""
    if argument < 0 or degree < 0:
        raise ValueError("bounds require a nonnegative argument and degree")
    numerator = (argument / 2) ** 2 if bessel else argument
    power = 2 if bessel else 1
    term = total = Fraction(1)
    for k in range(1, degree + 1):
        term *= numerator / k**power
        total += term
    ratio = numerator / (degree + 1)**power
    if ratio >= 1:
        raise ValueError("increase degree for the geometric remainder bound")
    return total, total + term * ratio / (1 - ratio)


def main():
    data = Path(__file__).with_name(SOURCE).read_bytes()
    if sha256(data).hexdigest() != MODEL_INPUTS[SOURCE]:
        raise ValueError("upstream amplitude certificate changed")
    certificate = json.loads(data)
    raw = certificate["finite"]["relaxed"]

    def amplitude(key):
        left, right = raw[key]
        return Fraction(-right, 10**9), Fraction(-left, 10**9)

    one_low, one_high = amplitude("flux_1")
    three_low, three_high = amplitude("flux_3")
    assert three_low > one_high > 0
    rows = []
    # Fixed displayed precision also accounts for rounding in the public inputs.
    for beta, lo, hi in [(Fraction(1, 4), 5667647, 5667650),
                         (Fraction(1), 4580375, 4580378),
                         (Fraction(4), 4214677, 4214680)]:
        exp_low, exp_high = positive_series_bounds(18 * beta, bessel=False, degree=220)
        for endpoint, below in [(lo, True), (hi, False)]:
            scale = beta * Fraction(endpoint, 10000)
            if below:
                _, three_upper = positive_series_bounds(scale * three_high, bessel=True, degree=160)
                one_lower, _ = positive_series_bounds(scale * one_low, bessel=True, degree=160)
                assert three_upper < exp_low * one_lower
            else:
                three_lower, _ = positive_series_bounds(scale * three_low, bessel=True, degree=160)
                _, one_upper = positive_series_bounds(scale * one_high, bessel=True, degree=160)
                assert three_lower > exp_high * one_upper
        rows.append({"inverse_temperature": str(beta),
                     "strict_threshold_times_10000": [lo, hi]})
    return {"source": MODEL_PIN, "positive_fluxes_only": True,
            "prime": certificate["prime"], "zeros": certificate["positive_zeros"],
            "height": certificate["height"], "bessel_degree": 160, "exp_degree": 220,
            "thresholds": rows}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    print(json.dumps(main(), indent=2))
