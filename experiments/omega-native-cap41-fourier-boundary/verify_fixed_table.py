"""Exact verification of the first-match bracket for the original gate table."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import gcd, lcm
from pathlib import Path
from runpy import run_path
import json
import sys

source = Path(__file__).resolve().parent
if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_fixed_table.py stationary-cap41-native.py")
kernel = Path(sys.argv[1]).resolve()
verifier = source/"verify.py"
sys.argv = [str(verifier),str(kernel)]
base = run_path(str(verifier))
words = base["words"]
letters = base["doubled"]
identity = letters[0]

def compose(g, h):
    raw = [[sum(g[i][k]*h[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    assert all(v%2 == 0 for row in raw for v in row)
    return tuple(tuple(v//2 for v in row) for row in raw)

def fixed_basis(w):
    rows = [[Q(v-identity[i][j]) for j,v in enumerate(row)] for i,row in enumerate(w)]
    pivots = []
    for j in range(4):
        pivot = next((i for i in range(len(pivots),4) if rows[i][j]), None)
        if pivot is None:
            continue
        k = len(pivots)
        rows[k],rows[pivot] = rows[pivot],rows[k]
        diagonal = rows[k][j]
        rows[k] = [v/diagonal for v in rows[k]]
        for i in range(4):
            if i != k:
                scale = rows[i][j]
                rows[i] = [v-scale*u for v,u in zip(rows[i],rows[k])]
        pivots.append(j)
    coordinates = []
    for j in range(4):
        if j in pivots:
            continue
        x = [Q(int(i==j)) for i in range(4)]
        for i,k in enumerate(pivots):
            x[k] = -rows[i][j]
        integer = [int(lcm(*(v.denominator for v in x))*v) for v in x]
        content = gcd(*integer)
        coordinates.append(tuple(v//content for v in integer))
    return tuple(coordinates)

def push(column,w):
    return tuple(sum(x*v for x,v in zip(row,column)) for row in w)

def lag_matrices(prefixes, space):
    size = len(space)
    period = len(prefixes)
    orbit = [[push(column, w) for column in space] for w in prefixes]
    matrices = []
    for j in range(1,23):
        sums = [[0]*size for _ in range(size)]
        for t,before in enumerate(orbit):
            after = orbit[(t+j)%period]
            delta = [tuple(v-u for u,v in zip(x,y)) for x,y in zip(before,after)]
            for r in range(size):
                for s in range(size):
                    sums[r][s] += sum(x*y for x,y in zip(delta[r],delta[s]))
        matrices.append(sums)
    return matrices

def blocks():
    all_blocks = []
    for index,(seed,word) in enumerate(words):
        prefixes = [identity]
        seen = set()
        for lap in range(1,41//len(word)+1):
            for k in word:
                prefixes.append(compose(letters[k],prefixes[-1]))
            space = fixed_basis(prefixes[-1])
            assert space
            if lap==1:
                assert push(seed,prefixes[-1]) == tuple(2*v for v in seed)
            if space in seen:
                continue
            seen.add(space)
            all_blocks.append((index,lap,space,lag_matrices(prefixes[:-1],space)))
    return all_blocks

data = json.loads((source/"fixed-table-data.json").read_text())
lower = data["exclusion"]
upper = data["match"]
lower_span = Q(lower["span"])
upper_span = Q(upper["span"])
assert 0 < lower_span < upper_span <= Q("0.00084665")
assert len(lower["normal_numerators"]) == len(upper["launches"]) == 22
normal = tuple(Q(v,10**9) for v in lower["normal_numerators"])

def determinant(matrix, indices):
    total = 0
    for cols in permutations(indices):
        sign = (-1)**sum(cols[i]>cols[j] for i in range(len(cols)) for j in range(i+1,len(cols)))
        term = sign
        for i,j in zip(indices,cols):
            term *= matrix[i][j]
        total += term
    return total

checked_minors = 0
table_blocks = blocks()
assert len(table_blocks) == 86
assert sum(len(space) == 2 for _, _, space, _ in table_blocks) == 29
assert sum(len(space) == 4 for _, _, space, _ in table_blocks) == 57
for index,lap,space,A in table_blocks:
    d = len(space)
    matrix = [[sum(v*lag[i][j] for v,lag in zip(lower["normal_numerators"],A))
               for j in range(d)] for i in range(d)]
    for size in range(1, d+1):
        for subset in combinations(range(d),size):
            assert determinant(matrix,subset)>=0, (index,lap,subset)
            checked_minors += 1

pairing = base["exact_pairings"]([normal], lower_span)[0]
assert pairing.hi < 0
ramp = -sum(j*v for j,v in enumerate(normal,1))
derivative_error = Q(2,41)*sum(j*j*abs(v) for j,v in enumerate(normal,1))
assert ramp > 0 and ramp/(2*lower_span) > derivative_error
assert base["cap"] == 41
print(f"Checked {checked_minors} exact principal minors across {len(table_blocks)} blocks.")
print(f"The original fixed table excludes every positive span through {lower_span}.")

apply = base["K"]["apply"]
tag_iter = base["K"]["tags"]()
tags, offsets, rows = [], [], []
for _,word in words:
    addresses = tuple(next(tag_iter) for _ in word)
    tags.append(addresses)
    offsets.append(len(rows))
    for j,letter in enumerate(word):
        rows.append((addresses[(j+1)%len(word)],2*addresses[j],letter))
row_count = len(rows)
assert row_count==1583
rows.append((1,2,0))

cycles = []
checked_phases = 0
for index,lap,primitive in upper["launches"]:
    word = words[index][1]
    assert gcd(*primitive)==1 and 2<=len(word)*lap<=41
    initial=tuple(2*v for v in primitive)
    payload=initial
    cycle,states=[],[]
    for step,letter in enumerate(word*lap):
        cycle.append(payload)
        states.append(tuple(tags[index][step%len(word)]*v for v in payload))
        mapped=apply(letters[letter],payload)
        assert all(v%2==0 for v in mapped)
        payload=tuple(v//2 for v in mapped)
    assert payload==initial
    first_return=states.index(states[0],1) if states[0] in states[1:] else len(states)
    assert len(states)%first_return==0
    cycle,states=cycle[:first_return],states[:first_return]
    assert len(set(states))==len(states)
    for j,state in enumerate(states):
        accepted=[]
        images=[apply(g,state) for g in letters]
        for row,(numerator,denominator,letter) in enumerate(rows):
            output=tuple(numerator*v for v in images[letter])
            if all(v%denominator==0 for v in output):
                accepted.append(row)
                if row==offsets[index]+j%len(word):
                    assert tuple(v//denominator for v in output)==states[(j+1)%first_return]
        assert accepted==[offsets[index]+j%len(word),row_count], (index,j,accepted)
        checked_phases += 1
    cycles.append(cycle)

D=[[base["deficit"](cycle,j) for cycle in cycles] for j in range(1,23)]
inverse=base["checked_inverse"](D)
intervals=base["exact_pairings"](inverse,upper_span)
smallest=min(w.lo for w in intervals)
mass=sum(w.hi for w in intervals)*upper_span/(41*base["M"].lo)
assert smallest>0 and mass<1
print(f"Exact 23-station match at {upper_span}; minimum scaled weight > {smallest}.")
print(f"Checked {checked_phases} tagged states against the original {len(rows)} rows; mass < {mass}.")
