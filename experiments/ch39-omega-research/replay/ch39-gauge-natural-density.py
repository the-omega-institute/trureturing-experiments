"""Check a regular point for every cutoff determinant of the unit radial slice."""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

area = run_path(str(Path(__file__).with_name("ch39-gauge-coset-torus-area.py")))


def verify():
    ctx.prec = 256
    lower, middle = (15-arb(189).sqrt())/2, (15+arb(189).sqrt())/2
    upper = (15+arb(261).sqrt())/2
    for q in (1,2,3,4,6):
        matrix = acb_mat(19,19)
        for i,j,_,factor in area["edges"]:
            matrix[i,i] += 1
            matrix[j,j] += 1
            matrix[i,j] = -factor**q
            matrix[j,i] = matrix[i,j].conjugate()
        counts = []
        for cut in (lower,middle,upper):
            shifted = acb_mat(matrix)
            for i in range(19):
                shifted[i,i] -= cut
            determinant = shifted.det()
            assert determinant.imag.contains(0) and not determinant.real.contains(0)
            counts.append(area["negative_count"](area["schur_data"](q,cut),acb(1),acb(1)))
        assert counts[0]+counts[2]-counts[1] == 3
        print(q, "regular origin, counts below the three endpoints", *counts)


if __name__ == "__main__":
    verify()
