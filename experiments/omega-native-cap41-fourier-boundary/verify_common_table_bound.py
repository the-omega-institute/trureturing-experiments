"""Check the full real stationary closure of the fixed 1,929 rows."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import gcd, lcm
from pathlib import Path
from runpy import run_path
import json
import sys

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_common_table_bound.py stationary-cap41-native.py")
here = Path(__file__).resolve().parent
source, kernel = here, Path(sys.argv[1]).resolve()
prior = source / "verify_extended_windows.py"
sys.argv = [str(prior), str(kernel)]
known = run_path(str(prior))
base = known["base"]
letters = known["letters"]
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

def determinant(matrix, indices):
    total = 0
    for cols in permutations(indices):
        sign = (-1)**sum(cols[i]>cols[j] for i in range(len(cols)) for j in range(i+1,len(cols)))
        term = sign
        for i,j in zip(indices,cols):
            term *= matrix[i][j]
        total += term
    return total


certificates = json.loads((here / "common-table-bound.json").read_text())
assert len(certificates) == 2
counts = {2: 0, 4: 0}
return_blocks = []
for word in known["blocks"]:
    prefixes = [identity]
    spaces = set()
    for lap in range(1, 41//len(word) + 1):
        for gate in word:
            prefixes.append(compose(letters[gate], prefixes[-1]))
        space = fixed_basis(prefixes[-1])
        assert space
        if space in spaces:
            continue
        spaces.add(space)
        counts[len(space)] += 1
        return_blocks.append((space, lag_matrices(prefixes[:-1], space)))
assert counts == {2: 34, 4: 72}

for data, (lag_count, span) in zip(certificates, ((21, Q("5.43e-9")), (22, Q("0.0006570"))), strict=True):
    assert Q(data["span"]) == span and data["lags"] == lag_count
    assert len(data["normal"]) == lag_count and data["denominator"] > 0
    normal = [Q(v, data["denominator"]) for v in data["normal"]]
    checked = 0
    for space, matrices in return_blocks:
        d = len(space)
        summed = [[sum(v * A[i][j] for v, A in zip(data["normal"], matrices))
                   for j in range(d)] for i in range(d)]
        for k in range(1, d+1):
            for subset in combinations(range(d), k):
                assert determinant(summed, subset) >= 0
                checked += 1
    assert len(return_blocks) == data["blocks"] == 106
    assert checked == data["principal_minors"] == 1182
    ramp = -sum(j*c for j,c in enumerate(normal,1))
    error = Q(2,41)*sum(j*j*abs(c) for j,c in enumerate(normal,1))
    assert ramp > 0 and ramp/(2*span) > error
    bound = base["pairing"](normal, span, span)
    assert bound.hi < 0
    print(f"The 1,929-row table excludes {lag_count+1} stations on (0, {span}].")
    print(f"Checked {checked} exact principal minors across {len(return_blocks)} fixed-return blocks.")
