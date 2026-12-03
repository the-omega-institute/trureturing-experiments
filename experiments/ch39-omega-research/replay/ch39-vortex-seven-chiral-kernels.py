"""Rational bounds for the seven Dirac weights on a common three-section vortex."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODEL_PIN = "90853d2451c5f793e86caa5e1c6a4fb9a60715cf"
MODEL_INPUTS = {
    "ch39-three-condensate-vortex-shape.md": "5e126cd7feb6e7d68014cb7a891841bc1e3dfc5f684a2c15340b782d7797031d",
    "ch39-three-family-flux-proton-remnant-mass-obstruction.md": "9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571",
}


def exp_upper(x, order):
    ratio = x / (order + 2)
    assert 0 <= ratio < 1
    return sum(x**j/factorial(j) for j in range(order+1)) + x**(order+1)/factorial(order+1)/(1-ratio)


def main():
    for name, digest in MODEL_INPUTS.items():
        if sha256((HERE/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source digest changed for {name}")
    # First two integers are the coefficients of z and lambda in each Chern class.
    charges = ((1,2), (1,-1), (1,0), (1,-3), (-1,-2), (-1,1), (-1,3))
    bound = Q(69,100)
    rows = []
    for charge, cross in charges:
        norm = 10 + cross**2
        pfaffian = (charge*3*charge)
        assert pfaffian == 3
        assert bound**2 < Q(norm,2) and bound**4-norm*bound**2+pfaffian**2 > 0
        rows.append({"z":charge, "lambda":cross, "squared_frequency_sum":norm, "pfaffian":pfaffian})
    assert 4*Q(31,10)*bound > Q(29,10)**2
    M = 320
    assert exp_upper(Q(33,14), 12) < 11
    assert Q(256*11, 9) < M
    q = Q(1,100)
    assert ((1+q)/(1-q))**4-1 < 1
    C = Q(1,32*M)
    assert 6*M*C < Q(1,4)
    assert 24*M*C == Q(3,4)
    connection_shift = 6*3*M*C/3
    assert connection_shift == Q(3,16)
    return {"source":MODEL_PIN, "weights":rows,
            "C_strict_lower":0, "C_inclusive_upper":str(C),
            "mean_one_holomorphic_density_upper":M, "sup_ball_radius":str(Q(1,4)),
            "contraction_upper":str(24*M*C), "unit_charge_connection_shift_upper":str(connection_shift),
            "reference_opposite_chiral_gap_strict_lower":str(Q(29,10)),
            "vortex_opposite_chiral_gap_strict_lower":str(Q(29,10)-connection_shift),
            "positive_and_negative_zero_modes_per_weight_per_color":[3,0]}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable certificate checks.")
    print(json.dumps(main(), indent=2))
