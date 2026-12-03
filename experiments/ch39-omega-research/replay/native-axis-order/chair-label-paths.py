"""Exact path parity conditioned on an actual Chair44 cell label.

Pass the pinned upstream certificates/candidate_certificate.json as the first argument.
"""
import hashlib
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

DIGITS = list(product(range(2), repeat=3))
CELLS = DIGITS[:-1]
PAPER_CERTIFICATE = "44e9b3f6048497de02d1be72d0c80ddc94aaaf235382138c7468ffdbc5de5ff2"

def transitions(certificate):
    raw = certificate.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PAPER_CERTIFICATE
    data = json.loads(raw)
    frames = [(tuple(perm), tuple(sgn)) for perm, sgn in data["orientation_group"]]
    poses = data["children"]
    labels = [(frame, cell) for frame in frames for cell in CELLS]
    index = {label: k for k, label in enumerate(labels)}
    def lower(frame, site):
        perm, sgn = frame
        return tuple(sgn[i] * site[perm[i]] - (sgn[i] < 0) for i in range(3))
    maps = {digit: [] for digit in DIGITS}
    for perm, sgn in frames:
        owners = {}
        for (child_perm, child_sign), child_origin in poses:
            frame = (tuple(child_perm[i] for i in perm), tuple(sgn[i]*child_sign[perm[i]] for i in range(3)))
            origin = tuple(sgn[i]*child_origin[perm[i]] for i in range(3))
            for cell in CELLS:
                lower_corner = tuple(a+b for a,b in zip(origin, lower(frame,cell)))
                assert lower_corner not in owners
                owners[lower_corner] = index[frame,cell]
        assert len(owners) == 56
        for cell in CELLS:
            parent = lower((perm,sgn),cell)
            for digit in DIGITS:
                maps[digit].append(owners[tuple(2*a+b for a,b in zip(parent,digit))])
    assert Counter(x for table in maps.values() for x in table) == {i:8 for i in range(168)}
    return maps

def label_masks(tables, offset, label):
    """Preimages of the marked label along the successive digits of offset."""
    ancestors = frozenset([label])
    yield ancestors
    while True:
        digit = tuple(value % 2 for value in offset)
        ancestors = frozenset(i for i,child in enumerate(tables[digit]) if child in ancestors)
        yield ancestors
        offset = tuple(value//2 for value in offset)

def mass(tables, offset, label):
    """P(v2(p-U) odd and r has label), with offset = r-p."""
    pullbacks = label_masks(tables,offset,label)
    n = 0
    seen = {}
    partial = []
    for ancestors in pullbacks:
        key = (ancestors,n%2,tuple(x//(2**n) for x in offset))
        if key in seen:
            start = seen[key]
            # The signed series starts at k=1. If the period begins at 0,
            # first consume the constant term with its alternating sign.
            ratio = Fraction(1,8**(n-start))
            signed = sum(partial[:start]) + sum(partial[start:])/(1-ratio)
            return signed + Fraction(1,168), [abs(x)*168*8**i for i,x in enumerate(partial)], start
        seen[key] = n
        partial.append(Fraction((-1 if n%2==0 else 1)*len(ancestors),168*8**n))
        n += 1

def main():
    tables = transitions(Path(sys.argv[1]))
    offsets = ((0,0,2),(1,1,1))
    conditional = [tuple(168*mass(tables,d,label)[0] for d in offsets) for label in range(168)]
    assert all(sum(row[i] for row in conditional)/168 == Fraction(1,9) for i in range(2))
    assert conditional[78] == (Fraction(77,192),Fraction(1,64))
    assert len(Counter(conditional)) == 8
    distance = sum(abs(floor-pole) for floor,pole in conditional)/168
    assert distance == Fraction(53,288)
    print("conditional bright pairs and label multiplicities",sorted(Counter(conditional).items()))
    print("total variation",distance,"optimal equal-prior success",(1+distance)/2)
    for offset in offsets:
        probability,counts,repeat = mass(tables,offset,78)
        print("offset",offset,"joint mass",probability,"label preimage sizes",counts,"repeat index",repeat)

if __name__ == "__main__":
    main()
