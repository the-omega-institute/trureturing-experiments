#!/usr/bin/env python3
"""Rational upper bounds for the projected j=1 flat-tower thresholds."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SPECTRUM = "ch39-instantonic-collision-twist-spectrum"
PINNED = {
    f"{SPECTRUM}.py": "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    f"{SPECTRUM}.md": "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    "ch39-cyclic-serre-flat-double-dual-at-collision.md":
        "4b17d69e1fba34be41f76e1359110af3ea8a210112d5a5c61a496f424c58fdd5",
    "ch39-cyclic-serre-integer-phase-bubbling.md":
        "b740378480da9a87d731b8f20257524b68c6e1cf99b6c32035fe8bb95b7c418b",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
}
PI_LO, PI_HI = F("3.14159265358979"), F("3.14159265358980")
ROOT_LO, ROOT_HI = F("2.23606797749978"), F("2.23606797749980")
T = 7


def atan_bounds(x):
    upper = sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(13))
    return upper - x**27 / 27, upper


def check_constants():
    # Machin's identity and alternating arctangent series.
    a_lo, a_hi = atan_bounds(F(1, 5))
    b_lo, b_hi = atan_bounds(F(1, 239))
    assert PI_LO < 16*a_lo - 4*b_hi < 16*a_hi - 4*b_lo < PI_HI
    assert ROOT_LO**2 < 5 < ROOT_HI**2


def ceil_scaled(x, scale):
    return -((-scale * x.numerator) // x.denominator)


def upper_decimal(x, places):
    scale = 10**places
    units = ceil_scaled(x, scale)
    whole, digits = divmod(units, scale)
    return f"{whole}.{digits:0{places}d}"


def exp_upper(x):
    """Upper bound for exp(-x) from the positive Taylor sum for exp(x)."""
    assert x >= 0
    term = total = F(1)
    for j in range(1, 65):
        term *= x / j
        total += term
    scale = 10**16
    return F(ceil_scaled(1 / total, scale), scale)


def exponential_integral_upper(x):
    step = F(1, 8)
    nodes = [x + j*step for j in range(33)]
    # Left rectangles through x+4, then 1/u <= 1/(x+4).
    return step * sum(exp_upper(y)/y for y in nodes[:-1]) + exp_upper(nodes[-1])/nodes[-1]


def uv_bound(abs_weights):
    residues = Counter()
    for k in product(range(-2, 3), repeat=4):
        if k[2] != k[3]:
            total = sum(k)
            norm_times_five = 5*sum(v*v for v in k) - total**2
            residues[norm_times_five, total % 5] += 1
    assert sum(residues.values()) == 500
    cos1 = (ROOT_HI - 1) / 4
    cos2 = (ROOT_HI + 1) / 4
    cos_upper = (1, cos1, cos2, cos2, cos1)
    finite = F(0)
    for (norm_times_five, residue), count in residues.items():
        p_lower = PI_LO**2 * F(norm_times_five, 5)
        integral = (1 + p_lower/T) * exp_upper(p_lower/T) / p_lower**2
        finite += count * cos_upper[residue] * integral

    # A vector in shell m has p_k >= eta*m^2. Use the entire shell.
    eta = F(49, 10)
    assert PI_LO**2 / 2 > eta
    ratio = exp_upper(7*eta/T)
    tail_factor = (64 + F(16, 9)) * (1/(9*eta**2) + 1/(T*eta))
    tail = tail_factor * exp_upper(9*eta/T) * (3/(1-ratio) + ratio/(1-ratio)**2)
    prefactor = 4 * PI_HI * abs_weights / (3 * ROOT_LO)
    return prefactor * (finite + tail), prefactor * tail


def ir_bound(side_weights, gap):
    amplitude = (
        1 + exp_upper(F(3*T, 4))
        + exp_upper(F(2*T))/(1 - exp_upper(F(4*T)))
        + exp_upper(F(15*T, 4))/(1 - exp_upper(F(5*T)))
    )
    total = exponential_integral_upper(T*gap)
    for j in range(1, 5):
        total += comb(4, j) * amplitude**j * exponential_integral_upper(F(j*T, 4))
    return 4 * side_weights * total / (3 * PI_LO)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python's -O flag")
    for name, digest in PINNED.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    check_constants()
    source = run_path(str(HERE / f"{SPECTRUM}.py"))
    fields = [(name, charge) for name, charge, _ in source["source_fields"]() if charge]
    assert fields == [("Q", 1), ("U", -4), ("D", 2), ("L", -3), ("E", 6)]
    spins = source["SPINS"]
    assert tuple(spins) == tuple(product((0, 1), repeat=4))
    gaps = [source["spin_minimum"](1, bits, True) for bits in spins]
    gap = min(gaps)
    assert gap == F(7, 40)

    sm_beta = (F(41, 10), F(-19, 6), F(-7))
    b12, b23 = sm_beta[0] - sm_beta[1], sm_beta[1] - sm_beta[2]
    projection = (b23, -(b12 + b23), b12)
    group_dims = [(3, 2), (3, 1), (3, 1), (1, 2), (1, 1)]
    indices = [
        (F(3, 5)*F(q, 6)**2*d3*d2, F(d3, 2) if d2 == 2 else F(0),
         F(d2, 2) if d3 == 3 else F(0))
        for (_, q), (d3, d2) in zip(fields, group_dims, strict=True)
    ]
    assert tuple(map(sum, zip(*indices))) == (2, 2, 2)
    weights = tuple(sum(w*i for w, i in zip(projection, dynkin)) for dynkin in indices)
    assert weights == (F(-9), F(67, 10), F(22, 5), F(-22, 5), F(23, 10))
    side_weights = sum(w for w in weights if w > 0)
    assert sum(weights) == 0 and side_weights == F(67, 5)
    uv, uv_tail = uv_bound(2*side_weights)
    ir = ir_bound(side_weights, gap)

    boundary = (F("0.467453"), F("0.63811"), F("1.0583"))
    boundary_coefficient = 4 * sum(w/g**2 for w, g in zip(projection, boundary))
    assert boundary_coefficient < 0
    assert F("-40.581900702") < PI_HI * boundary_coefficient
    assert PI_LO * boundary_coefficient < F("-40.58190070")
    assert uv < F("3.64") and ir < F("2.98")
    bound = F("6.62")
    assert uv + ir < bound
    j_upper = F("-40.58190070") + bound
    assert j_upper < F("-33.96")
    assert -j_upper / (b12 + b23) > F("3.059")

    print("j=1; spins=16; charges=" + ",".join(str(q) for _, q in fields))
    print("gap m^2/M_KK^2 = 7/40")
    print("J weights on Dynkin indices = " + ", ".join(map(str, weights)))
    print("UV bound <= " + upper_decimal(uv, 8))
    print("UV tail contribution <= " + upper_decimal(uv_tail, 8))
    print("IR bound <= " + upper_decimal(ir, 8))
    print("weighted L1 bound <= " + upper_decimal(uv + ir, 8))
    print("-40.581900702 < J0 < -40.58190070")
    print("|Delta J| < 6.62; J < -33.96; inverse-coupling spread > 3.059")


if __name__ == "__main__":
    main()
