"""Certify global reconstruction of both clock phases using five untwisted site moments."""
from collections import defaultdict
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
from flint import arb, acb, arb_mat, ctx

shell = run_path(str(Path(__file__).with_name('ch39-shell-clock-holonomy.py')))
CHARGES = ((1, 0), (0, 1), (1, -1))


def certificate():
    ctx.prec = 192
    sites, edges, _ = shell['build']()
    selected = (11, 14, 6, 0, 9)
    pairs = {i: defaultdict(lambda: defaultdict(int)) for i in selected}
    for i, j, k in permutations(range(len(sites)), 3):
        if i not in pairs or not all(e in edges for e in ((i, j), (j, k), (k, i))):
            continue
        addr, q = shell['transport']((i, j, k, i), edges)
        pairs[i][addr][q] += 1
    def term(q):
        u, v = q
        return acb(u, arb(3).sqrt()*v) / arb(u*u+3*v*v).sqrt()
    coefficients = {}
    for i, row in pairs.items():
        assert set(row) <= {(0, 0), *CHARGES, *((-a,-b) for a,b in CHARGES)}
        for (a, b), rays in list(row.items()):
            assert {(u,-v): count for (u,v),count in rays.items()} == row[-a,-b]
        for addr in CHARGES:
            if i in (6, 11, 14):
                assert all(row[addr][u, -v] == n for (u,v),n in list(row[addr].items()))
        coefficients[i] = [sum((n*term(q) for q,n in row[addr].items()),acb(0)) for addr in CHARGES]
    even = arb_mat([[z.real for z in coefficients[i]] for i in (11,14,6)])
    det_even = even.det()
    assert abs(det_even) > arb('.0099')
    assert not pairs[9][(1,-1)]
    p, q, r = [z.imag for z in coefficients[0]]
    m, n, _ = [z.imag for z in coefficients[9]]
    # The determinant is affine on the square (cos first angle, cos second angle).
    corners = [p*n-q*m+r*(n*y+m*x) for x in (-1, 1) for y in (-1, 1)]
    assert all(v>arb('.014') for v in corners)
    return dict(sites=selected, chords_at_spectral_parameter_zero=True,
                real_determinant=det_even.str(18),
                sine_matrix_corner_determinants=[v.str(18) for v in corners],
                signed_coefficients={str(i):[[v.real.str(16),v.imag.str(16)] for v in row]
                                     for i,row in coefficients.items()},
                constant_terms={str(i):sum((n*term(q).real for q,n in row[0,0].items()),arb(0)).str(16)
                                for i,row in pairs.items()},
                minimum_order=3, recovered_characters=[[1,0],[0,1],[1,-1]])


if __name__ == '__main__':
    print(json.dumps(certificate(),indent=2))
