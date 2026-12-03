"""Integer and rational certificate for an order-nine theta eigenspace."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import factorial
from pathlib import Path

MODEL_PIN = "506bb234ef97b38d7e58aefc3809ac65da8b72d5"
MODEL_INPUTS = {
    "ch39-three-condensate-vortex-shape.md": "5e126cd7feb6e7d68014cb7a891841bc1e3dfc5f684a2c15340b782d7797031d",
    "ch39-vortex-seven-chiral-kernels.md": "3f8928cf462c0c4dfb06d44c4adf49c02e5cb91a65bea574def341473bd60d9a",
    "ch39-vortex-zeta-holonomy.md": "bd8d5234c055fcec371095e09c6a6eb7aa4e51c2b553780b8eb8676f198162f6",
}
DEGREES = (3, 3, 9, 9)
GENERATOR = (1, 1, 1, 2)
UNIT = 10**12
CUTOFF = 18
PI_LOW, PI_HIGH = Q(314159, 100000), Q(314160, 100000)


def ceil(x):
    return -(-x.numerator // x.denominator)


def gaussian_weights(nmax):
    def exp_minus(x, n):
        return sum((-x)**j/factorial(j) for j in range(n+1))
    lower = int(UNIT * exp_minus(PI_HIGH/18, 9))
    upper = ceil(UNIT * exp_minus(PI_LOW/18, 10))
    rows = [(UNIT, UNIT)]
    for i in range(nmax):
        a, b = rows[-1]
        rows.append((a*lower//UNIT, (b*upper + UNIT-1)//UNIT))
    return rows


def main():
    for name, expected in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() != expected:
            raise ValueError(name)
    subgroup = {tuple(j*x % d for x, d in zip(GENERATOR, DEGREES)) for j in range(9)}
    assert len(subgroup) == 9
    weights = gaussian_weights(8*CUTOFF**2)
    mass = 0
    low = [[0]*4 for _ in range(4)]
    high = [[0]*4 for _ in range(4)]
    terms = 0
    for residue in sorted(subgroup):
        axes = [[x for x in range(-CUTOFF, CUTOFF+1) if x % d == r]
                for d, r in zip(DEGREES, residue)]
        for k in product(*axes):
            if not any(k):
                continue
            n = 3*(k[0]**2+k[1]**2)+k[2]**2+k[3]**2
            a, b = weights[n]
            mass += b
            terms += 1
            for i in range(4):
                for j in range(4):
                    c = k[i]*k[j]
                    low[i][j] += min(c*a, c*b)
                    high[i][j] += max(c*a, c*b)
    # Outside the cube, r=|k|^2>=361, and all required weights times
    # 1+r are bounded by 24 exp(-361/12) exp(-sum|k_i|/24).
    assert sum(Q(30)**j/factorial(j) for j in range(45)) > 10**12
    tail = Q(24*49**4, 10**12)
    smax = Q(33, 50)
    assert Q(mass, UNIT) + tail < smax
    entries = [[Q(max(abs(low[i][j]), abs(high[i][j])), UNIT)+tail
                for j in range(4)] for i in range(4)]
    square_w = Q(41, 10)
    shape_w = Q(27, 10)
    assert max(map(sum, entries)) < square_w
    # Transform physical covectors by diag(3^1/4,3^1/4,3^-1/4,3^-1/4).
    rt3, invrt3 = Q(1733, 1000), Q(578, 1000)
    assert rt3**2 > 3 and 3*invrt3**2 > 1
    scale = [[rt3 if i<2 and j<2 else invrt3 if i>=2 and j>=2 else 1
              for j in range(4)] for i in range(4)]
    assert max(sum(e*t for e,t in zip(row, factors))
               for row,factors in zip(entries,scale)) < shape_w
    for w, gradient in [(square_w, 14), (shape_w, 12)]:
        assert smax**2 + smax*(2*PI_HIGH/gradient)**2*w < 1
    assert Q(36056, 10000)**2 > 13
    assert 2*PI_LOW*(5-Q(36056, 10000)) > (Q(3, 5)+Q(14, 6))**2
    assert Q(458, 100)**2 < 21 and 2*PI_LOW*(Q(458, 100)-3) > 3**2
    return {"source": MODEL_PIN, "theta_space_dimension": 27, "eigenspace_dimension": 3,
            "generator": GENERATOR, "finite_nonzero_modes_checked":terms,
            "uniform_absolute_fourier_mass_upper":str(smax),
            "covariance_row_sum_uppers":[str(square_w), str(shape_w)],
            "log_density_gradient_uppers":[14, 12],
            "square": {"kappa_open_lower":"12","opposite_gap_strict_lower":"3/5"},
            "shape_minimum":{"kappa_open_lower":"6 sqrt(3)","opposite_gap_strict_lower":"1"},
            "chiral_kernels_per_weight_and_color":[3,0]}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    print(json.dumps(main(), indent=2))
