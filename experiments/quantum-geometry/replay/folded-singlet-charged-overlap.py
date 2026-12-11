"""Exact full-record lower certificate for the folded R97 charged model."""
from collections import defaultdict
from functools import cache
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import floor, log
from pathlib import Path
from runpy import run_path
from subprocess import run
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")

HERE = Path(__file__).resolve().parent
PINNED = {
    "folded-singlet-herald-transport.py": "44bd7b29169dcd667efa9fdeb7a4c5ce4ccaf4eb723061038eaa21d4a391530e",
    "flat-product-fixed-herald-singlet.py": "c820b80f56d9fa77fc97e41b7bc1bada449a4e64f6db085701f8d33fb1444693",
}
for name, digest in PINNED.items():
    assert sha256((HERE / name).read_bytes()).hexdigest() == digest
registered = run_path(str(HERE / "folded-singlet-herald-transport.py"))
flags = registered["check_herald"]()
registered["check_coherent_route_schedule"]()

P = Q(16, 25)
RETENTION = Q(13, 25)
LIMIT = Q(8, 25)
OTHER = Q(396, 625), -Q(1413, 2500)
COHERENCE = Q(4, 5), Q(1, 2)
GAIN = Q(47, 50), -Q(2, 25)
assert registered["multiply"](registered["ideal_overlap"](1, 1), GAIN) == COHERENCE
assert (GAIN[0] - 1)**2 + GAIN[1]**2 == Q(1, 100)

def full_raw(sectors):
    returned = {}
    for z, (left, right, cross, coherence) in sectors.items():
        assert 0 <= left <= 1 and 0 <= right <= 1 and cross >= 0
        assert cross**2 == left*right and sum(part**2 for part in coherence) <= 1
        for basis, component in enumerate(coherence):
            for outcome in (1, -1):
                returned[basis, z, outcome] = (left + right + 2*outcome*cross*component)/16
    retained = sum(returned.values())
    assert 0 <= retained <= 1
    law = {}
    for i, j, basis in product(range(4), range(4), range(2)):
        flag = Q(flags[i][j], 400)
        herald = i < 2 and j < 2
        law[i, j, basis, 0, 0] = flag*(1 - retained if herald else 1)/2
        if herald:
            for z, outcome in product((1, -1), repeat=2):
                law[i, j, basis, z, outcome] = flag*returned[basis, z, outcome]
    assert len(law) == 64 and sum(law.values()) == 1 and min(law.values()) >= 0
    assert sum(value for (i, j, _, _, _), value in law.items() if i < 2 and j < 2) == P
    return law

def cell(atom):
    i, j, basis, z, outcome = atom
    if z == 0:
        return 3 if i < 2 and j < 2 else 5
    if z == -1:
        return 4
    if basis == 0:
        return 2
    return 0 if outcome == 1 else 1

def projection(law):
    bins = defaultdict(Q)
    for atom, probability in law.items():
        bins[cell(atom)] += probability
    return tuple(bins[i] for i in range(6))

vertex_low = full_raw({
    1: (Q(1, 4), 1, Q(1, 2), COHERENCE),
    -1: (1, 1, 1, OTHER),
})
vertex_high = full_raw({
    1: (1, 1, 1, COHERENCE),
    -1: (Q(5, 8), Q(5, 8), Q(5, 8), OTHER),
})
assert projection(vertex_low) == (Q(7, 100), Q(3, 100), Q(1, 10), Q(3, 25), LIMIT, 1-P)
assert projection(vertex_high) == (Q(3, 25), Q(1, 25), Q(4, 25), Q(3, 25), Q(1, 5), 1-P)

def pair(q0, q1):
    mix_high = (q1 - Q(1, 10))/Q(3, 50)
    signal = {atom:(1-mix_high)*mass + mix_high*vertex_high[atom] for atom, mass in vertex_low.items()}
    d = projection(signal)
    assert d == (5*q1/6-Q(1, 75), q1/6+Q(1, 75), q1, P-RETENTION, RETENTION-2*q1, 1-P)
    assert sum(d[i] for i in (0, 1, 2, 4)) == RETENTION
    b0 = min(LIMIT, d[4]*(P-2*q0)/(P-2*q1))
    selected_arm = 25*q0/4
    other_arm = 25*b0/8
    x_bias = Q(8, 5)*((1-mix_high)/2+mix_high)/(25*q1/2)
    null = full_raw({
        1: (selected_arm, selected_arm, selected_arm, (x_bias, Q(0))),
        -1: (other_arm, other_arm, other_arm, OTHER),
    })
    a = projection(null)
    assert a == (q0/2, q0/2, q0, P-2*q0-b0, b0, 1-P)
    for atom, mass in null.items():
        i = cell(atom)
        assert mass*d[i] == signal[atom]*a[i]
    return a, d


height = 1000
base = Q(height + 1, height)
unit = 2**32 - 1
radius = 16*height
cap = 1289
window = 120
center_cut = Q(1023, 1000)
s_grid = [Q(i,100000) for i in (10000,10001,10003,10007,10015,10030,10060,10120,10250,10750,16000)]
q_lo, q_hi, q_den = 1200, 3100, 20000
count = q_hi-q_lo+1
rows = [[radius, cap, count, window, len(s_grid)]]
shifts = []

@cache
def power(k):
    return base**k

def split(a, d):
    j = floor(log(float(a/d))/log(float(base)))
    while power(j) > a/d:
        j -= 1
    while power(j+1) <= a/d:
        j += 1
    lower, upper = power(j), power(j+1)
    assert lower <= a/d < upper
    signal_hi = (a-d*lower)/(upper-lower)
    signal_lo = d-signal_hi
    assert signal_hi >= 0 and signal_lo >= 0
    assert signal_lo*lower+signal_hi*upper == a
    shifts.extend((j, j+1))
    return j, int(unit*signal_lo), j+1, int(unit*signal_hi)

for s in s_grid:
    for i in range(q_lo, q_hi+1):
        a, d = pair(Q(i, q_den), s)
        row = [piece for x,y in zip(a,d,strict=True) for piece in split(x,y)]
        assert 0 <= unit-sum(row[1::2]) <= 12
        rows.append(row)

subunit = 2**72
center = int(center_cut*subunit)
terminal = [0]*(2*radius+1)
terminal[radius] = min(unit,center*unit//subunit)
negative = positive = center
for k in range(1,radius+1):
    negative = negative*height//(height+1)
    positive = min(subunit,positive*(height+1)//height)
    terminal[radius-k] = min(unit, negative*unit//subunit)
    terminal[radius+k] = positive*unit//subunit
rows.append(terminal)
payload = "\n".join(" ".join(map(str,row)) for row in rows)+"\n"
print(f"PASS {count*len(s_grid)} exact 64-atom lifts and likelihood brackets [{min(shifts)},{max(shifts)}]",flush=True)
print("payload SHA256",sha256(payload.encode()).hexdigest(),flush=True)
assert sha256(payload.encode()).hexdigest() == "d9a94c53c22e2020c8397670d93b9e0ef3d6bec249e6c8a23e8cb6b95f98dc32"
assert (min(shifts), max(shifts)) == (-1387, 950)
with TemporaryDirectory(prefix="folded-r97-overlap-") as temp:
    binary = Path(temp) / "overlap"
    command = ["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
               str(HERE / "folded-singlet-charged-overlap.cpp"), "-o", str(binary)]
    run(command, check=True)
    result = run([str(binary)], check=True, capture_output=True, text=True, input=payload)
assert result.stderr == "", result.stderr
lines = result.stdout.splitlines()
assert len(lines) == 3 and lines[1].startswith("root_action_index ")
group, index = divmod(int(lines[1].split()[1]),count)
print(lines[1], "q", Q(q_lo+index,q_den), "s", s_grid[group])

attempts, *entries = map(int, lines[2].split())
assert attempts == cap and len(entries) == 2 * window + 1
weight = center_cut * power(3)
overlap = Q(entries[window + 3], unit)
assert (weight, overlap) == (Q(1026072070023, 10**12), Q(87002789, unit))
eta = Q(3058803, 10**12)
level = Q(1, 100)
budget = (1 + weight) * level
gap = (1 - eta) * overlap + (1 + weight) * eta - budget
assert gap == Q(2001506686264904808109890271, 858993459000000000000000000000000)
assert gap * 10**12 // 1 == 2330060

# This lower enclosure at zero charge cannot decide conditional feasibility.
conditional_gap = overlap - budget
assert conditional_gap * 10**12 // 1 == -3805333
allowance_lower = (budget - overlap) / (1 + weight - overlap)
assert allowance_lower == Q(326875612346979557, 172298209781234697955700)
print(f"cap={cap} weight={weight} good_overlap_lower={overlap}")
print(f"charged_gap={gap} gap_floor_e12={gap * 10**12 // 1}")
print(f"good_only_enclosure_gap_floor_e12={conditional_gap * 10**12 // 1}")
print(f"allowance_lower_exclusive={allowance_lower}")
