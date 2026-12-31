"""Check exact matches with new orientation choices on the existing table."""
from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path
import json
import sys

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_logarithmic_joins.py stationary-cap41-native.py")
here = Path(__file__).resolve().parent
source, kernel = here, Path(sys.argv[1]).resolve()
prior = source / "verify_extended_windows.py"
sys.argv = [str(prior), str(kernel)]
known = run_path(str(prior))
base = known["base"]
letters, apply = known["letters"], known["apply"]
table = known["rows"]

def exact_cycle(word, laps, seed):
    assert len(seed) == 4 and gcd(*seed) == 1
    assert 2 <= len(word)*laps <= 41
    block, initial_phase = known["station"]["canonical"](word)
    offset, tags = known["blocks"][block]
    current = start = tuple(2*v for v in seed)
    states, payloads = [], []
    for t, gate in enumerate(word*laps):
        phase = (initial_phase + t) % len(word)
        states.append(tuple(tags[phase]*v for v in current))
        payloads.append(current)
        doubled = apply(letters[gate], current)
        assert all(value % 2 == 0 for value in doubled)
        current = tuple(value//2 for value in doubled)
    assert current == start
    first = states.index(states[0], 1) if states[0] in states[1:] else len(states)
    assert first % len(word) == 0 and len(states) % first == 0
    states, payloads = states[:first], payloads[:first]
    assert len(states) == len(set(states))
    for t, state in enumerate(states):
        images = [apply(letter, state) for letter in letters]
        designated = offset + (initial_phase+t)%len(word)
        passing = []
        for row, (a,b,g) in enumerate(table):
            if all(a*x%b == 0 for x in images[g]):
                passing.append(row)
                if row == designated:
                    assert tuple(a*x//b for x in images[g]) == states[(t+1)%first]
        assert passing == [designated, len(table)-1]
    return payloads

groups = json.loads((source/"orientation-data.json").read_text())
left_points = json.loads((here/"common-table-launches.json").read_text())
assert len(groups) == 2
for count, left, right, group in (
    (22, Q("5.46e-9"), Q("6.26e-9"), groups[0]),
    (23, Q("0.00065715"), Q("0.00065751"), groups[1]),
):
    old = left_points[str(count)]
    assert Q(old["span"]) == left and Q(group["span"][0]) == right
    assert group["lags"] == count-1 and 0 < left < right
    left_basis = [(tuple(word), laps, tuple(seed)) for word,laps,seed in old["launches"]]
    right_basis = [(tuple(group["launches"][i][0]), 1, tuple(group["launches"][i][1]))
                   for i in group["corner_bases"][0]]
    log_width = base["log"](base["I"](right/left)).hi
    assert log_width > 0 and 23*right/41 < Q(1,250)
    for endpoint, basis in ((left,left_basis), (right,right_basis)):
        assert len(basis) == len(set(basis)) == count-1
        cycles = [exact_cycle(*key) for key in basis]
        if endpoint == left:
            print(f"Checked {sum(map(len, cycles))} tagged states at the {count}-station left endpoint.")
        inverse = base["checked_inverse"]([
            [base["deficit"](cycle,j) for cycle in cycles] for j in range(1,count)
        ])
        values = (base["exact_pairings"](inverse, endpoint) if count == 23 else
                  [base["pairing"](row,endpoint,endpoint) for row in inverse])
        # For h=log T, absolute second derivatives of b_j are at most
        # 6*j^2*T/41, using |R''| <= 4 and |t R' - R| <= 2 t^2.
        errors = [6*right*log_width*log_width/(41*8)*
                  sum(j*j*abs(value) for j,value in enumerate(row,1))
                  for row in inverse]
        floor = min(value.lo-error for value,error in zip(values,errors,strict=True))
        mass = sum(value.hi+error for value,error in zip(values,errors,strict=True))*right/(41*base["M"].lo)
        assert floor>Q(1,1000) and mass<Q(1,50), (count,endpoint,float(floor),float(mass))
        print(f"Support at {endpoint}: weights > {float(floor):.8g}, total mass < {float(mass):.8g}.")
    if count == 23:
        assert max(base["pairing"](base["wider"],left,right,a,b).hi
                   for a,b in product((left,right),repeat=2)) < 0
    print(f"The unchanged fixed table matches {count} stations for every T in [{left}, {right}].")
