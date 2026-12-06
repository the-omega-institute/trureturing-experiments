"""Replay the small-buffer slab for the sharp four-read collision limit."""
from itertools import combinations
from pathlib import Path
from runpy import run_path
import json

from flint import arb

root = Path(__file__).resolve().parent
replay = run_path(str(root / "native-seam-hopf-log-pointwise.py"))
rows = json.loads((root / "native-seam-hopf-log-pointwise-table.json").read_text())
specs = replay["SPECS"]
diagonal = replay["DIAGONAL"]
chi = replay["CHI"]
epsilon_slab = arb(".001")
delta_slab = arb(".00033")
slope_floor = arb(".001")

first_rows = [row for row in rows if row[0] == 0]
assert len(first_rows) == 220
for index, (e0, e1, y0, y1, reference) in enumerate(first_rows):
    assert e0 == 0 and e1 == 100
    assert y0 == -11000 + 100*index and y1 == y0+100

count_two_sides = 0
minimum_slope = arb(1)
for _, _, y0, y1, reference in first_rows:
    records = replay["candidates"](arb(0), epsilon_slab, arb(y0)/10000, arb(y1)/10000)
    assert replay["verify_reference"](reference, records, epsilon_slab) > 0
    normalized = replay["reference_values"](reference)
    data = []
    for label, low, high in records:
        a, b, center = specs[label]
        if b is None:
            continue
        p = replay["dot"](normalized, a)
        q = replay["dot"](normalized, b)
        derivatives = (
            -p*low.sin()+q*low.cos(),
            -p*high.sin()+q*high.cos(),
            (q-p)/arb(2).sqrt(),
        )
        values = (p*low.cos()+q*low.sin(), p*high.cos()+q*high.sin())
        data.append((label, center, min(v.lower() for v in values),
                     max(v.upper() for v in values), derivatives))
    for one, two in combinations(data, 2):
        label, center, low, high, slopes = one
        other_label, other_center, other_low, other_high, other_slopes = two
        if label == other_label or center != other_center:
            continue
        ordinary_gap = max(((1+low)/(1+other_high)).log(),
                           ((1+other_low)/(1+high)).log())/2
        if ordinary_gap > 2*delta_slab:
            continue
        # Both labels can survive only here. Swapping the two signed
        # coordinate axes reverses the parameter at their common diagonal.
        # Opposite derivative signs therefore give one monotone function
        # of the signed offset between the two retained segments.
        assert ((all(s > slope_floor for s in slopes) and
                 all(s < -slope_floor for s in other_slopes)) or
                (all(s < -slope_floor for s in slopes) and
                 all(s > slope_floor for s in other_slopes)))
        count_two_sides += 1
        minimum_slope = min(minimum_slope, *(abs(s).lower() for s in slopes+other_slopes))

# The derivative of a planar projection is sinusoidal. Positive
# consecutive endpoint derivatives bound it below in between since its
# second derivative is negative there. The negative case follows by
# sign reversal. The log metric has slope at least 1/4 of this value
# because its projections are at most one.
assert count_two_sides > 0
assert minimum_slope > arb(".21")
print("Small-buffer report bins:", len(first_rows))
print("Retained same-center pairs needing monotonic continuation:", count_two_sides)
print("Minimum signed projection slope:", minimum_slope)
print("Uniform pre-gate log slope floor:", arb(".21")/4)

# Axial branch: the first post-gate reading is uniformly valid and
# monotone through each of its four limiting diagonal centers.
rho = replay["RHO"]
a = arb(".72")
gamma = (arb(1)/3).atan()
assert a < chi and 0 < gamma-rho < gamma+rho < arb.pi()/4
axial_slope = a*(gamma-rho).sin()/(2*(1+a))
assert axial_slope > arb(".039")
adjacent_gap = ((1+a*(gamma+rho).cos())/(1+a*(gamma+rho).sin())).log()/4
central_gap = ((1+a*(gamma-rho).sin())/(1-a*(gamma-rho).sin())).log()/4
assert min(adjacent_gap, central_gap) > delta_slab
print("Axial first-postread log slope floor:", axial_slope)
print("Axial first-postread log half-gap:", min(adjacent_gap, central_gap))

# Finite pointwise loss for two terminal reads. At every positive
# center nearest the first reference, all projected values are valid
# and the log function has Lipschitz constant at most this L.
L = ((arb.pi()/4+rho)/2).tan()/2
T = ((1+chi)/(1-chi)).sqrt()
assert L < arb(".25")
# On 0<m<.066 the derivative of log(cos(m)+T*sin(m)) is
# uniformly >2, by bounding numerator below and denominator above.
derivative_lower = (T*arb(".066").cos()-arb(".066").sin())/(1+T*arb(".066").sin())
assert derivative_lower > 2
print("Positive-centre first-read log slope ceiling:", L)
print("Unrestricted G(m)/m lower bound:", derivative_lower/2)
