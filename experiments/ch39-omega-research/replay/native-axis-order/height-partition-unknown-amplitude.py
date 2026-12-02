"""Compare the same two-height gate protocols with known or unknown amplitude.

The noise-free reports are centered at the common Haar baseline 75/512. An
unknown amplitude is positive and shared by the three population rates of a
hypothesis. Different hypotheses can use different allowed amplitudes.
"""
from importlib import import_module
from itertools import product
from math import prod

from flint import acb, arb, ctx

replay = import_module("three-readout-height-partition")
gate = replay.gate


def scores(n, partitions, coefficients, logs, mean, half_difference):
    frequencies = [k*x for k,x in zip(n, logs, strict=True)]
    common = (mean*sum(frequencies)).cos()
    factors = {}
    for part in partitions:
        block_sums = [sum(x for x,b in zip(frequencies, part, strict=True) if b == j)
                      for j in range(1+max(part))]
        factors[part] = common*prod((half_difference*x).cos() for x in block_sums)
    return {(j, part): c*factors[part] for j,c in enumerate(coefficients) for part in partitions}


def certify_directions(tables, partitions):
    """Use signed slopes, checking overlapping x enclosures against the y slope."""
    unit = (1,0,0,0)
    cyclic = (1,1,1,1)
    i, j = map(gate.FRAMES.index, (unit, cyclic))
    rows = []
    for key, first in tables[0].items():
        assert not first.contains(0)
        rows.append((first > 0, tables[1][key]/first, tables[2][key]/first, key))
    repeated = set()
    for orientation in (False,True):
        # Use exact lower endpoints and true ball comparisons to justify pruning.
        side = sorted((row for row in rows if row[0] == orientation),
                      key=lambda row: row[1].lower())
        for pos, (_,x,y,key) in enumerate(side):
            for idx in range(pos+1,len(side)):
                _,u,v,other = side[idx]
                if u.lower() > x.upper():
                    break
                if x.overlaps(u) and y.overlaps(v):
                    repeated.add(frozenset((key,other)))
    expected = {frozenset(((i,part),(j,part))) for part in partitions}
    assert repeated == expected
    # Cyclically permuting both imaginary triples conjugates the gate law and
    # fixes each of these two rays. Their Fourier coefficients are therefore
    # separately constant across the three modes. For a given partition the
    # carrier factor is common to both rays in each coordinate.
    return i,j


def main():
    ctx.prec = 192
    heights = [z.imag for z in acb.zeta_zeros(1,2)]
    g,h = heights
    logs = tuple(arb(x).log() for x in replay.PRIMES)
    parts = replay.partitions(6)
    assert len(parts) == 203
    cell_words = [(cell,gate.side_word(*cell)) for cell in product(range(gate.CELLS),repeat=3)]
    endpoints = sorted({w for _,w in cell_words})
    words = [(cell,endpoints.index(w)) for cell,w in cell_words]
    accepts = [[(i,j) for i,l in enumerate(endpoints) for j,r in enumerate(endpoints)
                if gate.accepts(F,l,r)] for F in gate.FRAMES]
    tables, gate_coefficients = [], []
    for n in (*replay.MODES,(5,3,2,-1,-2,-1)):
        left,right = (replay.side_measure(o,words) for o in (n[:3],n[3:]))
        c = [sum(left[i]*right[j] for i,j in table) for table in accepts]
        gate_coefficients.append(c)
        tables.append(scores(n,parts,c,logs,(g+h)/2,(h-g)/2))
    i,j = certify_directions(tables[:3],parts)
    ratio = gate_coefficients[0][j]/gate_coefficients[0][i]
    assert 0 < ratio < 1
    for c in gate_coefficients[1:3]:
        assert (c[j]/c[i]).overlaps(ratio)
    mixed = {key:(tables[0][key]+2*tables[1][key]+4*tables[2][key])/7 for key in tables[0]}
    print("Single pooled report, units of amplitude:",replay.report(mixed)[0])
    print("Single six-clock harmonic, units of amplitude:",replay.report(tables[3])[0])
    print("Amplitude ratio for the only positive ray collisions (one per partition):",ratio)


if __name__ == "__main__":
    main()
