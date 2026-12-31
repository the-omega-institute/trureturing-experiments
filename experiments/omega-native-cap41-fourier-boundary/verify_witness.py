"""Verify the new common table, exact integer returns, and the earlier matching span."""
import json
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
from runpy import run_path
import sys

here = Path(__file__).resolve().parent
if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_alternate_table.py stationary-cap41-native.py")
kernel = Path(sys.argv[1]).resolve()
data = json.loads((here/"witness-data.json").read_text())
T = Q(data["span"])
basis = data["launches"]
assert len(basis)==22

sys.argv = [str(here/"verify.py"),str(kernel)]
base=run_path(str(here/"verify.py"))
letters = base["doubled"]
apply = base["K"]["apply"]
tag_iter = base["K"]["tags"]()
offsets, rows, cycles, states_by_cycle = [], [], [], []
for word, primitive in basis:
    assert gcd(*primitive)==1 and 2<=len(word)<=41
    initial = tuple(2*v for v in primitive)
    payload = initial
    cycle = []
    addresses = [next(tag_iter) for _ in word]
    offsets.append(len(rows))
    for j,g in enumerate(word):
        cycle.append(payload)
        rows.append((addresses[(j+1)%len(word)],2*addresses[j],g))
        mapped = apply(letters[g],payload)
        assert all(v%2==0 for v in mapped)
        payload=tuple(v//2 for v in mapped)
    assert payload==initial
    states=[tuple(q*v for v in x) for q,x in zip(addresses,cycle)]
    assert len(set(states))==len(word)
    cycles.append(cycle)
    states_by_cycle.append(states)

constant = len(rows)
rows.append((1,2,0))
all_states=[state for group in states_by_cycle for state in group]
assert len(set(all_states))==len(all_states)
for k,states in enumerate(states_by_cycle):
    for j,state in enumerate(states):
        images=[apply(g,state) for g in letters]
        passing=[]
        for row,(numerator,denominator,g) in enumerate(rows):
            image=tuple(numerator*v for v in images[g])
            if all(v%denominator==0 for v in image):
                passing.append(row)
                if row==offsets[k]+j:
                    assert tuple(v//denominator for v in image)==states[(j+1)%len(states)]
        assert passing==[offsets[k]+j,constant]
constant_state = (1, 0, 0, 0)
for numerator, denominator, g in rows[:-1]:
    image = apply(letters[g], constant_state)
    assert any(numerator*v % denominator for v in image)
assert apply(letters[rows[-1][2]], constant_state) == (2, 0, 0, 0)

D=[[base["deficit"](cycle,j) for cycle in cycles] for j in range(1,23)]
inverse=base["checked_inverse"](D)
intervals=base["exact_pairings"](inverse,T)
smallest=min(w.lo for w in intervals)
mass=sum(w.hi for w in intervals)*T/(41*base["M"].lo)
assert smallest > Q(1,40) and mass < Q(3,200)
assert len(all_states) + 1 == len(rows) and len(rows) == 490
print(f"Exact 23-station match at {T}; minimum scaled weight > {smallest}.")
print(f"Checked {len(all_states)} phase states and all {len(rows)} rows in the new common table; mass < {mass}.")

lower, upper = Q("0.000675"), Q("0.000685")
enclosures = [base["pairing"](row, lower, upper) for row in inverse]
assert min(weight.lo for weight in enclosures) > Q(9, 500)
assert sum(weight.hi for weight in enclosures) * upper / (41 * base["M"].lo) < Q(1, 50)
print(f"The unchanged 490 rows match exactly for every T in [{lower}, {upper}].")
