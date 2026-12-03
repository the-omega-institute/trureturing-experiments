"""Check true light-projector bounds throughout a Hermitian entry box.

Python standard library only. Every acceptance check uses integers or Fraction.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import sys

STEM = "ch39-native-rational-light-projector"
PIN = "3837bd7401d3c9c4262b35a31ae67034f001dae8"
N = 19
K = 3
SCALE = 10**24
FINE = 10**40
ORBIT = [(1, 29, 5), (5, 1, 29), (29, 5, 1)]
BOX_SHA = "22179bc5587bd5b419721e7b785225456262199825cef2de5e8db28ea2272122"
TOP = F("0.862106278470"), F("0.862106278474")


@dataclass(frozen=True, slots=True)
class Gaussian:
    re: F = F(0)
    im: F = F(0)

    def __add__(self, other):
        return Gaussian(self.re + other.re, self.im + other.im)

    def __sub__(self, other):
        return Gaussian(self.re - other.re, self.im - other.im)

    def __mul__(self, other):
        return Gaussian(self.re * other.re - self.im * other.im,
                        self.re * other.im + self.im * other.re)

    def conj(self):
        return Gaussian(self.re, -self.im)

    def scale(self, scalar):
        return Gaussian(self.re * scalar, self.im * scalar)

    def norm_squared(self):
        return self.re**2 + self.im**2


ZERO = Gaussian()
ONE = Gaussian(F(1))


def identity(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def subtract(a, b):
    return [[x - y for x, y in zip(row, other)] for row, other in zip(a, b)]


def adjoint(a):
    return [[x.conj() for x in column] for column in zip(*a)]


def multiply(a, b):
    columns = list(zip(*b))
    return [[sum((x * y for x, y in zip(row, column) if x != ZERO and y != ZERO), ZERO)
             for column in columns] for row in a]


def matrix_scale(a, scalar):
    return [[x.scale(scalar) for x in row] for row in a]


def frobenius_squared(a):
    return sum(x.norm_squared() for row in a for x in row)


def ldl(a):
    """Unpivoted exact Hermitian L D L*, using real nonzero pivots."""
    lower = identity(len(a))
    diagonal = []
    for j, row in enumerate(a):
        pivot = row[j] - sum(
            (lower[j][k].scale(diagonal[k]) * lower[j][k].conj() for k in range(j)),
            ZERO,
        )
        assert pivot.im == 0 and pivot.re != 0, f"zero or nonreal LDL pivot at {j}"
        diagonal.append(pivot.re)
        for i in range(j + 1, len(a)):
            lower[i][j] = (a[i][j] - sum(
                (lower[i][k].scale(diagonal[k]) * lower[j][k].conj() for k in range(j)),
                ZERO,
            )).scale(1 / pivot.re)
    return lower, diagonal


def lower_inverse(lower):
    n = len(lower)
    inverse = identity(n)
    for i in range(1, n):
        for j in range(i):
            inverse[i][j] = ZERO - sum(
                (lower[i][k] * inverse[k][j] for k in range(j, i)), ZERO,
            )
    return inverse


def ldl_inverse(lower, diagonal):
    inv = lower_inverse(lower)
    scaled = [matrix_scale([row], 1 / pivot)[0] for row, pivot in zip(inv, diagonal)]
    return multiply(adjoint(inv), scaled)


def positive_definite(a):
    return all(d > 0 for d in ldl(a)[1])


def shifted(a, shift):
    return subtract(a, matrix_scale(identity(len(a)), shift))


def sqrt_interval(x, scale=FINE):
    assert x >= 0
    scaled = x * scale**2
    lower = isqrt(scaled.numerator // scaled.denominator)
    upper = lower + int(lower**2 != scaled)
    return F(lower, scale), F(upper, scale)


def interval_ticks(lo, hi, scale=SCALE):
    assert lo <= hi
    return [(lo * scale).__floor__(), (hi * scale).__ceil__()]


def box_center(rows, denominator):
    assert len(rows) == N
    center = [[ZERO for _ in range(N)] for _ in range(N)]
    width_squared = F(0)
    for i, row in enumerate(rows):
        assert len(row) == N - i
        for j, endpoints in enumerate(row, i):
            assert len(endpoints) == 4 and all(type(x) is int for x in endpoints)
            a, b, c, d = endpoints
            assert a <= b and c <= d
            assert i != j or c == d == 0
            center[i][j] = Gaussian(F(a + b, 2 * denominator), F(c + d, 2 * denominator))
            center[j][i] = center[i][j].conj()
            width_squared += (1 if i == j else 2) * F((b - a)**2 + (d - c)**2,
                                                       (2 * denominator)**2)
    return center, sqrt_interval(width_squared)[1]


def round_fixed(value):
    return Gaussian(F(round(value.re * FINE), FINE), F(round(value.im * FINE), FINE))


def seed(center, columns):
    """Propose X by a rounded polynomial iteration for the matrix sign."""
    iterate = matrix_scale(shifted(center, F(9)), F(1, 32))
    for _ in range(32):
        cube = multiply(multiply(iterate, iterate), iterate)
        update = matrix_scale(subtract(matrix_scale(iterate, 3), cube), F(1, 2))
        iterate = [[round_fixed(value) for value in row] for row in update]
    approximate_projector = matrix_scale(subtract(identity(N), iterate), F(1, 2))
    return [[approximate_projector[i][j] for j in columns] for i in range(N)]


def uniform_inertia(center, rho, shift):
    lower, pivots = ldl(shifted(center, shift))
    pivot_margin = min(abs(pivot) for pivot in pivots)
    congruence_error = rho * frobenius_squared(lower_inverse(lower))
    assert pivot_margin > congruence_error, f"interval inertia margin failed at {shift}"
    return sum(pivot < 0 for pivot in pivots), pivot_margin - congruence_error


def heavy_probability(y, p):
    """Enclose the first attaining heavy probability on the increasing branch."""
    assert 0 < p < y**2 < 1
    a, b = sqrt_interval(1 - p)
    c, d = sqrt_interval((1 - y**2) * p)
    lo, hi = y * a - d, y * b - c
    assert 0 < lo <= hi
    return lo**2, hi**2


def certify(rows, denominator, sites, low, high):
    center, rho = box_center(rows, denominator)
    at_low, low_margin = uniform_inertia(center, rho, low)
    at_high, high_margin = uniform_inertia(center, rho, high)
    assert low < 9 < high and at_low == at_high == K

    cols = [sites.index(site) for site in ORBIT]
    x = seed(center, cols)
    xt = adjoint(x)
    gram = multiply(xt, x)
    assert positive_definite(shifted(gram, F(1, 16)))
    projector = multiply(multiply(x, ldl_inverse(*ldl(gram))), xt)
    assert projector == adjoint(projector) and multiply(projector, x) == x

    hx = multiply(center, x)
    assert positive_definite(subtract(matrix_scale(gram, low - rho), multiply(xt, hx)))
    center_residual = multiply(subtract(identity(N), projector), hx)
    residual_bound = 4 * sqrt_interval(frobenius_squared(center_residual))[1] + 2 * rho
    angle_bound = residual_bound / (high - low)
    assert angle_bound < F("1e-25")

    assert all(row[i].im == 0 for i, row in enumerate(projector))
    diagonals = [row[i].re for i, row in enumerate(projector)]
    intervals = [(p - angle_bound, p + angle_bound) for p in diagonals]
    minimum_max = max(lo for lo, _ in intervals)
    maximum_max = max(hi for _, hi in intervals)
    assert min(intervals[i][0] for i in cols) > max(
        hi for i, (_, hi) in enumerate(intervals) if i not in cols
    )
    assert 0 < minimum_max <= maximum_max < F("0.862106")**2
    heavy_lower = heavy_probability(TOP[0], maximum_max)[0]
    heavy_upper = heavy_probability(TOP[1], minimum_max)[1]
    return {
        "spectral_count_below_nine": at_low,
        "spectral_gap_interval_excluded": [str(low), str(high)],
        "inertia_slack_lower_ticks": [
            (low_margin * SCALE).__floor__(), (high_margin * SCALE).__floor__(),
        ],
        "entry_operator_error_upper_fine_ticks": (rho * FINE).__ceil__(),
        "ritz_residual_upper_fine_ticks": (residual_bound * FINE).__ceil__(),
        "projector_error_upper_fine_ticks": (angle_bound * FINE).__ceil__(),
        "named_site": list(ORBIT[0]),
        "named_site_probability_ticks": interval_ticks(*intervals[cols[0]]),
        "all_site_probability_ticks": [interval_ticks(lo, hi) for lo, hi in intervals],
        "maximum_site_probability_ticks": interval_ticks(minimum_max, maximum_max),
        "maximum_site_amplitude_ticks": interval_ticks(
            sqrt_interval(minimum_max)[0], sqrt_interval(maximum_max)[1],
        ),
        "minimum_light_gram_cross_slack_ticks": interval_ticks(1 - maximum_max, 1 - minimum_max),
        "minimum_heavy_probability_over_reference_band_ticks": interval_ticks(heavy_lower, heavy_upper),
    }


def verify(raw):
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    assert sha256(raw).hexdigest() == BOX_SHA, "entry box hash mismatch"
    source = json.loads(raw)
    assert source["model_commit"] == PIN and source["ordinal"] == 2_852_211_511
    assert tuple(map(F, source["reference_top"])) == TOP
    sites = [tuple(site) for site in source["sites"]]
    assert len(sites) == len(set(sites)) == N
    assert source["denominator_bits"] == 112
    denominator = 1 << source["denominator_bits"]
    result = {
        "model_commit": PIN,
        "ordinal": source["ordinal"],
        "entry_box_sha256": BOX_SHA,
        "probability_and_amplitude_tick_denominator": SCALE,
        "fine_tick_denominator": FINE,
        "sites": sites,
        "reference_top": source["reference_top"],
        "reference_top_site_witness_gram_cross_slack_ticks": interval_ticks(
            1 - TOP[1]**2, 1 - TOP[0]**2,
        ),
        "charges": {
            str(q): certify(source["charges"][str(q)], denominator, sites, F("8.9"), F("9.1"))
            for q in (1, -4)
        },
    }
    return (json.dumps(result, indent=2) + "\n").encode()


def main():
    if len(sys.argv) > 2:
        raise SystemExit(f"Usage: {STEM}.py [entries.json]")
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_name(f"{STEM}-entries.json")
    sys.stdout.buffer.write(verify(path.read_bytes()))


if __name__ == "__main__":
    main()
