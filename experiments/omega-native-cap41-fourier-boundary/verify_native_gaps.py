"""Replay rational native obstructions at 22 and 23 stations."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import json
import sys

directory = Path(__file__).resolve().parent
if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_native_gaps.py stationary-cap41-native.py")
kernel = Path(sys.argv[1]).resolve()
sharp = directory / "verify_sharp_acceleration.py"
sys.argv = [str(sharp), str(kernel)]
base = run_path(str(sharp))["checked"]["base"]
interval, cosine = base["I"], base["cosine"]
certificates = json.loads((directory / "native-gap-data.json").read_text())
assert len(certificates) == 2

def verify_separator(data, lags, upper, stride_coefficient):
    denominator = data["denominator"]
    assert denominator > 0
    normal = [Q(c, denominator) for c in data["normal"]]
    assert len(normal) == data["lags"] == lags
    assert Q(data["stride"]) == stride_coefficient
    assert Q(data["upper"]) == upper
    multipliers = {p: [] for p in range(2, 42)}
    for kind, period, stride, numerator in data["multipliers"]:
        assert period in multipliers and numerator >= 0
        assert ((kind == "residual" and stride == 0)
                or (kind == "stride" and 1 <= stride <= period//2))
        multipliers[period].append((kind, stride, Q(numerator, denominator)))

    checked = 0
    for period in range(2, 42):
        for h in range(1, period//2 + 1):
            q = Q(h, period)
            slack = sum((c*(1 - cosine(j*q)) for j, c in enumerate(normal, 1)), interval(0))
            for kind, stride, coefficient in multipliers[period]:
                if kind == "residual":
                    slack -= coefficient * base["two_step_residual"](q)
                else:
                    energy = 2 - 2*cosine(stride*q)
                    slack -= coefficient * energy * (energy - stride_coefficient)
            assert slack.lo > 0
            checked += 1
    assert checked == 420

    ramp = -sum(j*c for j, c in enumerate(normal, 1))
    error = Q(2, 41) * sum(j*j*abs(c) for j, c in enumerate(normal, 1))
    assert ramp > 0 and ramp/(2*upper) > error
    return normal


upper22 = Q("5.578e-11")
normal22 = verify_separator(certificates[0], 21, upper22, Q(1, 9))
assert base["pairing"](normal22, upper22, upper22).hi < -Q(1, 100000)
assert sum(map(abs, normal22)) < 2
assert Q("5.576e-11") / (41 * Q(1, 20) * 2 * 10**5) > Q(1, 10**16)
print(f"22 stations excluded for 0 < T <= {upper22}, with pair error > 1e-16 on the stated overlap.")

upper23 = Q("0.000266096")
sharp_stride = Q(5719, 50000)
# The local constant doubles after phase averaging; compare with 2 - 4 sqrt(2)/3.
assert 0 < sharp_stride < 2 and 9*(2 - sharp_stride)**2 > 32
normal23 = verify_separator(certificates[1], 22, upper23, sharp_stride)
assert base["exact_pairings"]([normal23], upper23)[0].hi < -Q(8, 10**7)
print(f"23 stations excluded for 0 < T <= {upper23} using the sharper stride inequality.")

# This last 21-column basis consists of normalized cycles of the previous
# 1,929-row common table, with the same phases and original lag deficits.
old_upper = Q("0.000266087888")
indices = base["data"]["bases"][0][-1]
assert len(indices) == len(set(indices)) == 21
matrix = [[base["deficit"](base["cycles"][index], lag) for index in indices]
          for lag in range(1, 22)]
inverse = base["checked_inverse"](matrix)
weights = [base["pairing"](row, old_upper, upper23) for row in inverse]
assert min(w.lo for w in weights) > Q(1, 40)
assert sum(w.hi for w in weights)*upper23/(41*base["M"].lo) < Q(3, 500)
print(f"The common table still matches 22 stations on [{old_upper}, {upper23}].")
