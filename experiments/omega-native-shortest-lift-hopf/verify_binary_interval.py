"""Replay the inherited Fourier enclosure and the binary exclusion extension."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

if not __debug__ or len(sys.argv) != 4:
    raise SystemExit("Use python3 -I -B verify_binary_interval.py PRIOR STATION_DIR KERNEL")

prior, station, kernel = (Path(path).resolve() for path in sys.argv[1:])
assert sha256(prior.read_bytes()).hexdigest() == (
    "07ec00d09832b326781b611461e5897b5935091c3e52633ed27ba8711e7758c6"
)
sys.argv = [str(prior), str(station), str(kernel)]
known = run_path(str(prior))
base = known["base"]

# Certify every nontrivial cosine upper integer used by binary_order11.rs.
scale = 10**9
upper = (841253533, 415415014, -142314838, -654860733, -959492973)
for i, bound in enumerate(upper, 1):
    assert base["cosine"](Q(i, 11)).hi < Q(bound, scale)

# Rust gives e >= s/50 for all binary words at cap 41.
# For the numerical step use e >= s/50 and L(U)<=s+2||L||_1 e.
# The polynomial separator is >= e/250.
coefficient = 1 / (250 * (50 + 2 * known["readout_size"]))
d = Q(1, 10**9)
assert known["upper_derivative"] < 100
assert known["f"](known["bracket_hi"]).lo > 100 * d
assert 100 * d < coefficient / 100
print(f"Readout norm upper bound {float(known['readout_size']):.8f}; normalized correction > {float(coefficient):.10f}.")
print("The binary native closure is excluded on the whole interval through tau_24 + 10^-9.")
