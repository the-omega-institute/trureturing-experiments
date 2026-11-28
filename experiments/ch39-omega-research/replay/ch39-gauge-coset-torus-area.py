"""Haar-area bounds for the five simultaneous three-generation cuts."""
from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

geometry = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
edges = geometry["edges"]
clocks = [(i,j) for i,j,d,_ in edges if d in (724,804)]
right = sorted({j for i,j in clocks})
left = sorted(set(range(19))-set(right))


def block(matrix, rows, columns):
    return acb_mat([[matrix[i,j] for j in columns] for i in rows])


def adjoint(matrix):
    return matrix.conjugate().transpose()


def schur_data(charge, cut):
    """Precompute the inertia of the constant block and the phase coefficients."""
    matrix = acb_mat(19,19)
    clock_blocks = {d: acb_mat(16,3) for d in (724,804)}
    for i,j,d,transport in edges:
        matrix[i,i] += 1
        matrix[j,j] += 1
        value = -transport**charge
        if d in clock_blocks:
            clock_blocks[d][left.index(i),right.index(j)] = value
        else:
            matrix[i,j] = value
            matrix[j,i] = value.conjugate()
    for i in range(19):
        matrix[i,i] -= cut
    constant = block(matrix, left, left)
    eig = constant.eig(multiple=True)
    assert all(v.real > 0 or v.real < 0 for v in eig)
    negatives = sum(v.real < 0 for v in eig)
    inverse = constant.inv()
    cross = [block(matrix,left,right), clock_blocks[724], clock_blocks[804]]
    center = block(matrix,right,right) - sum((adjoint(b)*inverse*b for b in cross), acb_mat(3,3))
    terms = [-adjoint(cross[i])*inverse*cross[j] for i,j in ((0,1),(0,2),(1,2))]
    return negatives, center, terms


def negative_count(data, z, w):
    negatives, center, coeff = data
    terms = coeff[0]*z + coeff[1]*w + coeff[2]*(z.conjugate()*w)
    matrix = center + terms + adjoint(terms)
    a,b,c = (matrix[i,i].real for i in range(3))
    d,e,f = matrix[0,1], matrix[0,2], matrix[1,2]
    det2 = a*b - abs(d)**2
    det3 = det2*c - a*abs(f)**2 - b*abs(e)**2 + 2*(d*f*e.conjugate()).real
    previous = 1
    for minor in (a,det2,det3):
        assert not minor.contains(0)
        sign = 1 if minor > 0 else -1
        negatives += previous != sign
        previous = sign
    return negatives


@cache
def thresholds(size, charge):
    # Weyl radius on this square plus radial perturbation and motion of all three roots.
    error = arb(8).sqrt()*charge*arb.pi()/size + arb("1e-10")
    a,b = (15-arb(189).sqrt())/2, (15+arb(189).sqrt())/2
    c = (15+arb(261).sqrt())/2
    return [schur_data(charge,cut) for root in (a,b,c) for cut in (root-error,root+error)]


@cache
def phase(size, coordinate, charge):
    return acb(0,(2*coordinate+1)*arb.pi()*charge/size).exp()


def light_count(size, i, j, charge):
    z,w = phase(size,i,charge), phase(size,j,charge)
    a_lo,a_hi,b_lo,b_hi,c_lo,c_hi = [negative_count(data,z,w) for data in thresholds(size,charge)]
    return a_lo + max(0,c_lo-b_hi), a_hi + max(0,c_hi-b_lo)


def cover(last=4096, *, possible_at_256=None):
    ctx.prec = 160
    assert len(edges) == 135 and len(right) == 3 and len(left) == 16
    assert set(i for i,j in clocks).isdisjoint(right)
    assert max(Counter(i for i,j in clocks).values()) == 2
    assert max(Counter(j for i,j in clocks).values()) == 4
    size = 32
    assert last >= size and last & (last-1) == 0
    cells = [(i,j) for i in range(size) for j in range(size)]
    inside = 0
    while True:
        uncertain = []
        for i,j in cells:
            definite = True
            for q in (1,2,3,4,6):
                low,high = light_count(size,i,j,q)
                if low > 3 or high < 3:
                    break
                definite = definite and low == high == 3
            else:
                if size == 256 and possible_at_256 is not None and not possible_at_256(i,j):
                    continue
                if definite and (possible_at_256 is None or size >= 256):
                    inside += 1
                else:
                    uncertain.append((i,j))
        print(size, "inside", inside, "possible", inside+len(uncertain), "total", size**2, flush=True)
        if size == last:
            return inside, inside+len(uncertain)
        size *= 2
        inside *= 4
        cells = [(2*i+a,2*j+b) for i,j in uncertain for a in (0,1) for b in (0,1)]


if __name__ == "__main__":
    assert cover() == (119736,133458)
