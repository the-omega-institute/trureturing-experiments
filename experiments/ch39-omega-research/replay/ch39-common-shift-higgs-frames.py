"""Four-dimensional common-shift force signs on a finite sourced shell."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, ctx


def shell():
    source = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    ctx.prec = 192
    sites = source["sites"]
    pole = sites.index((17, 17, 17))
    keep = [i for i in range(len(sites)) if i != pole]
    index = {i: j for j, i in enumerate(keep)}
    phases = source["phases"](source["h0"])
    assert len(keep) == 18 and len(source["edges"]) == 135
    matrix = acb_mat(18, 18)
    for i, j, distance, unit in source["edges"]:
        for v in (i, j):
            if v in index:
                matrix[index[v], index[v]] += 1
        if i in index and j in index:
            link = unit * phases.get(distance, 1)
            matrix[index[i], index[j]] = -link
            matrix[index[j], index[i]] = -link.conjugate()
    # Grounded unit magnetic Laplacian. The source's onsite potentials
    # are omitted in this explicit model choice.
    return matrix


DEN = 1 << 40
TIMES = (F(1, 64), F(1, 32))


def rational_cell(value):
    """Enclose an Arb value by exact rational endpoints."""
    low = int((value.lower() * DEN).floor().unique_fmpz())
    high = int((value.upper() * DEN).ceil().unique_fmpz())
    assert 0 < low < high and high-low <= 2
    return F(low, DEN), F(high, DEN)


def moments(cells):
    return {j: tuple(sum(a / t**j for a, t in zip(side, TIMES))
                     for side in zip(*cells))
            for j in (-1, 0, 1, 2)}


def verify_model(q, curvature, eh):
    heat = [(-arb(t.numerator)/t.denominator*q).exp().trace() for t in TIMES]
    assert all(z.imag.contains(0) and z.real > 0 for z in heat)
    rows = []
    for s in (0, 1):
        cells = [rational_cell(z.real*(-arb(t.numerator)*s/t.denominator).exp()/2)
                 for t, z in zip(TIMES, heat)]
        h = moments(cells)
        lo = {j: v[0] for j, v in h.items()}
        hi = {j: v[1] for j, v in h.items()}
        # Rational lower bounds on the two moment determinants.
        d = lo[2]*lo[0]-hi[1]**2
        d1 = lo[1]*lo[-1]-hi[0]**2
        assert d > 0 and d1 > 0
        # Exact two-atom Hankel factorization, tested at all box corners.
        for a in cells[0]:
            for b in cells[1]:
                values = {j: a/TIMES[0]**j+b/TIMES[1]**j for j in h}
                assert values[2]*values[0]-values[1]**2 == a*b*32**2
                assert values[1]*values[-1]-values[0]**2 == a*b/2
        # Fixed curvature derivative divided by the common positive factor.
        if s == 0:
            assert curvature*lo[0] > 12*hi[1]
            assert 2*lo[2]*lo[0] > hi[1]*(hi[1]+eh)
        else:
            assert curvature*hi[0] < 12*lo[1]
            assert 2*hi[2]*hi[0] < lo[1]*(lo[1]+eh)
        # Coupled-metric force and Einstein potential derivative both positive.
        assert 2*lo[2]*lo[0]-hi[1]**2 > 0
        print("s =", s, "weight cells (integer numerators / 2^40) =",
              [(int(a*DEN), int(b*DEN)) for a,b in cells])
        print("Rcrit in", 12*lo[1]/hi[0], 12*hi[1]/lo[0])
        print("EH threshold in", 2*lo[2]*lo[0]/hi[1]-hi[1],
              2*hi[2]*hi[0]/lo[1]-lo[1])
        print("determinant rational lower bounds >", d, d1)
        rows.append((lo, hi))
    (lo0, hi0), (lo1, hi1) = rows
    assert all(hi1[j] < lo0[j] for j in lo0)
    # Strict finite comparison without dividing by an interval.
    assert lo1[2]*lo0[1]**2 > hi0[2]*hi1[1]**2


def verify_atom():
    # The equalities hold for any weight; rational endpoint arithmetic
    # needs no evaluation of the transcendental common factor.
    for t in TIMES:
        for weight in (F(1, 7), F(19, 13)):
            h = {j: weight/t**j for j in (-1, 0, 1, 2)}
            assert h[2]*h[0] == h[1]**2
            assert h[1]*h[-1] == h[0]**2
            assert 2*h[2]*h[0]-h[1]**2 == h[1]**2 > 0
            assert 12*h[1]/h[0] == 12/t


if __name__ == "__main__":
    b = shell()
    print("Internal mass squared Q0=B")
    verify_model(b, 597, 780)
    print("Internal mass squared Q0=B^2")
    verify_model(b*b, 648, 108)
    verify_atom()
    print("All finite rational/Hankel sign certificates passed.")
