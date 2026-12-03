"""Finite rational witness against unique selection of three by a linear flux reward."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODEL_PIN = "90853d2451c5f793e86caa5e1c6a4fb9a60715cf"
MODEL_INPUTS = {"ch39-three-condensate-vortex-shape.md":
                "5e126cd7feb6e7d68014cb7a891841bc1e3dfc5f684a2c15340b782d7797031d"}


def main():
    for name,digest in MODEL_INPUTS.items():
        if sha256((HERE/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Source digest changed for {name}")
    parameter = 12+Q(1,100000)
    roots = {2:(Q(14142,10000), Q(14143,10000)), 3:(Q(17320,10000),Q(17321,10000)),
             4:(Q(2),Q(2))}
    rows = {}
    for n,(lo,hi) in roots.items():
        assert 0 < lo <= hi and lo**2 <= n <= hi**2
        assert parameter > 6*hi
        rows[n] = (6*parameter*lo-9*n,6*parameter*hi-9*n)
    lo = rows[2][0]-2*rows[3][1]+rows[4][0]
    hi = rows[2][1]-2*rows[3][0]+rows[4][1]
    assert hi < -Q(7,2)
    assert 2*Q(22,7)*(parameter-12) < Q(1,10240)
    # Linear sector rewards cancel exactly in the neighboring second difference.
    assert 2-2*3+4 == 0
    assert 4*Q(7,8) < -hi
    return {"source":MODEL_PIN, "same_dimensionless_parameter":str(parameter),
            "square_three_flux_C_upper":str(2*Q(22,7)*(parameter-12)),
            "energies_at_their_optimal_shapes":{str(n):list(map(str,row)) for n,row in rows.items()},
            "second_difference_enclosure":list(map(str,(lo,hi))),
            "safe_absolute_error_in_each_sector_energy":str(Q(7,8))}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable certificate checks.")
    print(json.dumps(main(),indent=2))
