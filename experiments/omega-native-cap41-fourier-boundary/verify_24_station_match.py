"""Verify a 24-station match on one table in the original signed integer model."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_24_station_match.py stationary-cap41-native.py")

source = Path(__file__).resolve().parent
kernel = Path(sys.argv[1]).resolve()
assert sha256(kernel.read_bytes()).hexdigest() == (
    "e3f810b14612eeb84230829b1c68556088527193056ecb90bb387b559722d74c"
)
frozen = run_path(str(kernel))
I, exp, log = frozen["I"], frozen["exp"], frozen["log"]
data = json.loads((source / "native24-launches.json").read_text())
span, radius = Q(data["span"]), Q(data["radius"])
assert (span, radius) == (Q("0.0104"), Q("0.0000001"))
cap = frozen["P"]
assert cap == 41
spacing = I(span - radius, span + radius) / cap
lags = range(1, 24)
assert 0 < spacing.lo and max(lags) * spacing.hi < Q(1, 100)
launches = [(tuple(gates), tuple(seed)) for gates, seed in data["launches"]]
assert len(launches) == len(set(launches)) == 23
words = tuple(("gate-word", (seed, gates)) for gates, seed in launches)
row_count = frozen["compile_and_replay"](words)
assert row_count == 1 + sum(len(gates) for gates, _ in launches) == 529

matrix = [[frozen["atom"](word, lag) for word in words] for lag in lags]
inverse = frozen["inverse"](matrix)
for i, row in enumerate(matrix):
    for j, column in enumerate(zip(*inverse)):
        assert sum(a * b for a, b in zip(row, column, strict=True)) == int(i == j)

# Apply each inverse row before evaluating the two shared constants.
terms = []
for lag in lags:
    time = lag * spacing
    q = exp(-time)
    positive_half, negative_half = exp(time / 2), exp(-time / 2)
    trivial = 1 - (1 + 1 / q) * log(1 + q) / 2 + (1 / q - 1) * log(1 - q) / 2
    terms.append((2 - positive_half * (1 - time) - negative_half * trivial,
                  negative_half - 1, 1 - positive_half))

log_two_pi = log(2 * frozen["PI"])
weights = []
for row in inverse:
    core, log_weight, gamma_weight = (
        sum((a * b for a, b in zip(row, column, strict=True)), I(0))
        for column in zip(*terms)
    )
    scaled_weight = (
        core + log_two_pi * log_weight - frozen["LN2"] * sum(row)
        + frozen["GAMMA"] * gamma_weight
    ) / spacing
    weights.append(scaled_weight)
minimum = min(weight.lo for weight in weights)
mass = (sum(weights, I(0)) * spacing / frozen["M"]).hi
assert minimum > Q(1, 100) and mass < Q(7, 50)
print(f"Checked {row_count - 1} full nonconstant tagged states and the constant orbit.")
print(f"Minimum scaled weight > {float(minimum):.8f}; total nonconstant probability < {float(mass):.8f}.")
print(f"One fixed {row_count}-row table matches 24 stations throughout [{span - radius}, {span + radius}].")
