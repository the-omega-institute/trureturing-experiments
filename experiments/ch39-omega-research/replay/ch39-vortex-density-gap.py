"""Rational certificate for uniform seven-weight gaps on a unit square four-torus."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

MODEL_PIN = "9714a9fd9f7e02b054158d6628d1c7b4eb93e60e"
MODEL_INPUTS = {
    "ch39-vortex-seven-chiral-kernels.md": "3f8928cf462c0c4dfb06d44c4adf49c02e5cb91a65bea574def341473bd60d9a",
    "ch39-three-condensate-vortex-shape.md": "5e126cd7feb6e7d68014cb7a891841bc1e3dfc5f684a2c15340b782d7797031d",
}


def main():
    for name, digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    pi_lower = Q(314159, 100000)
    delta = Q(4, 3)
    v = Q(4, 7)
    assert (delta + 12*v)*(1-v) < 2*pi_lower*v
    p = Q(3, 5)
    t = Q(302, 1000)
    assert t * sum((2*p)**k / factorial(k) for k in range(8)) > 1
    theta = 1 + 2*(t + t**4/(1-t**5))
    lattice_sum = (theta**4-1)/4 + 6*t + 6*t*t + Q(8, 3)*t**3
    assert lattice_sum < Q(3908, 1000)
    early = Q(5829, 1000)
    late = Q(299, 100)
    assert (12+delta)**2 * p/pi_lower < early**2
    assert 3*delta*v*lattice_sum < late**2
    root = Q(36056, 10000)
    reference = Q(2959, 1000)
    assert root**2 > 13 and 2*pi_lower*(5-root) > reference**2
    gap = Q(1, 60)
    assert reference-(early+late)/3 > gap
    return {"source": MODEL_PIN, "kappa_lower_open": "12", "kappa_upper_closed": str(12+delta),
            "variance_fraction_strict_upper": str(v), "early_gradient_strict_upper": str(early),
            "late_gradient_strict_upper": str(late), "opposite_chiral_gap_strict_lower": str(gap),
            "zero_modes_per_weight_per_color": [3, 0]}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without optimization to check every certificate inequality.")
    print(json.dumps(main(), indent=2))
