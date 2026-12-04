"""Exact noise gains for singleton tagged-port measurements on cycle flows.

Run beside waist-tagged-spin-tomography.py with python-flint. Setting weights
sum to one. The input norm counts each unordered edge once. The output norm
uses all vertex rows, including the dependent row in each component.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, lcm
from pathlib import Path
from runpy import run_path

from flint import fmpq_mat, fmpz_mat

tomography = run_path(str(Path(__file__).with_name("waist-tagged-spin-tomography.py")))
dot = tomography["dot"]
relative = tomography["relative"]
apply_word = tomography["apply_word"]
native = sorted({apply_word(w) for w in [(), *((i,) for i in range(64)), *product(range(64), repeat=2)]})
five = [apply_word(w) for w in ((22,), (21,), (0, 8), (8, 36), (0, 10))]
witness = (0, 1, 4, 7, 9, 10, 12, 15, 16, 19, 20, 23, 25, 26, 28, 29, 31, 35,
           38, 39, 40, 42, 45, 46, 50, 52, 53, 55, 56, 60, 62, 64, 67, 68, 69, 71)
# Bounds in units of 10^-7, in the component order of tomography.components().
gain_floors = [(350622, 17544010), (327705, 16614185), (273321, 16490532), (355418, 17556657)]
tight_gain_squared = Fraction(195844, 294849)


a, b = tomography["spin_a"], tomography["spin_b"]
spin_norm = isqrt(dot(a,a)*dot(b,b))
assert spin_norm**2 == dot(a,a)*dot(b,b)
overlap = Fraction(dot(a,b),spin_norm)
assert overlap == Fraction(180,181)
assert Fraction(2,9)*(2+overlap**2) == tight_gain_squared


def signed_color(matrix):
    sign = 1 if next(x for x in matrix if x) > 0 else -1
    return tuple(sign*x for x in matrix), sign


colors = sorted({signed_color(relative[e])[0] for e in tomography["exceptional"]})
assert len(colors) == 9
# The nine matrices divided by 16 form an orthogonal basis for the symmetric
# traceless 4x4 matrices, with squared Frobenius norm 4 each.
for i, matrix in enumerate(colors):
    assert all(matrix[4*a+b] == matrix[4*b+a] for a, b in product(range(4), repeat=2))
    assert sum(matrix[5*a] for a in range(4)) == 0
    assert all(dot(matrix, m) == 1024*int(i == j) for j, m in enumerate(colors))


def physical_weights(setting):
    a, b = setting
    squared = dot(a, a)*dot(b, b)
    norm = isqrt(squared)
    assert norm*norm == squared
    probe = tuple(x*y for x in a for y in b)
    return [Fraction(dot(color, probe), 16*norm) for color in colors]


def covariance(settings):
    weights = [physical_weights(p) for p in settings]
    scale = lcm(*(x.denominator for row in weights for x in row))
    matrix = fmpz_mat([[int(x*scale) for x in row] for row in weights])
    return matrix.transpose()*matrix, len(settings)*scale**2


def gram_terms(nodes, edges):
    incidence = fmpz_mat([[int(i == v)-int(j == v) for i, j in edges] for v in nodes])
    kernel, count = incidence.nullspace()
    assert count == 57
    basis = fmpz_mat([[kernel[i,j] for j in range(count)] for i in range(len(edges))])
    maps = []
    for color in colors:
        signed = [s if c == color else 0 for c, s in (signed_color(relative[e]) for e in edges)]
        block = fmpz_mat([[incidence[i,j]*s for j, s in enumerate(signed)] for i in range(len(nodes))])
        maps.append(block*basis)
    terms = {}
    for i, j in combinations_with_replacement(range(9), 2):
        term = maps[i].transpose()*maps[j]
        terms[i,j] = term if i == j else term+term.transpose()
    return basis.transpose()*basis, terms


def positive_eigenvalues(gram, metric, scale, cut):
    # Sylvester inertia under congruence reduces the generalized threshold to
    # this symmetric integer matrix. All characteristic roots are real and
    # nonzero, so Descartes sign variations count the positive roots exactly.
    q = cut**2
    shifted = q.denominator*gram - q.numerator*scale*metric
    divisor = gcd(*shifted.entries())
    reduced = fmpz_mat(57, 57, [x//divisor for x in shifted.entries()])
    polynomial = reduced.charpoly()
    assert polynomial[0] != 0
    signs = [c > 0 for c in polynomial if c]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def check_gains():
    eye = fmpz_mat([[int(i == j) for j in range(9)] for i in range(9)])
    for design in (native, [native[i] for i in witness]):
        cov, scale = covariance(design)
        assert 2*tight_gain_squared.denominator*cov == scale*tight_gain_squared.numerator*eye
    cov, scale = covariance(five)
    for k, (nodes, edges) in enumerate(tomography["components"]()):
        metric, terms = gram_terms(nodes, edges)
        inverse = fmpq_mat(metric).inv()
        gram = fmpz_mat(57, 57)
        for (i,j), term in terms.items():
            gram += cov[i,j]*term
            # Trace on the Euclidean cycle space of an arbitrary common rotation.
            trace = sum(inverse[a,b]*term[b,a] for a,b in product(range(57), repeat=2))
            assert 3*trace == 38*int(i == j)
        assert sum((terms[i,i] for i in range(9)), fmpz_mat(57,57)) == 2*metric
        if k == 0:
            # A tight cycle measurement already determines the color covariance.
            entries = list(combinations_with_replacement(range(57), 2))
            assert fmpz_mat([[term[i,j] for i,j in entries] for term in terms.values()]).rank() == 45
        for floor, counts in zip(gain_floors[k], ((57,56),(1,0)), strict=True):
            for offset, count in enumerate(counts):
                cut = Fraction(floor+offset,10**7)
                assert positive_eigenvalues(gram,metric,scale,cut) == count
    print("Five-setting minimum gain in (0.0273321, 0.0273322).")
    print("Tight squared gain for all 228 cycle directions:",tight_gain_squared)


def check_equal_weight_minimum():
    weights = [physical_weights(p) for p in native]
    den = lcm(*(x.denominator for row in weights for x in row))
    rows = [tuple(int(x*den) for x in w) for w in weights]
    center, = {max(map(abs,row)) for row in rows}
    groups = defaultdict(list)
    for k, row in enumerate(rows):
        i, = [i for i,x in enumerate(row) if abs(x)==center]
        groups[i].append(k)
    assert len(groups)==9 and all(len(g)==8 for g in groups.values())
    # Count each possible nonzero diagonal square, even when a setting repeats.
    squares = sorted({v*v for row in rows for v in row if v})
    total = sum(x*x for x in rows[0])
    assert all(sum(x*x for x in row)==total for row in rows)
    feasible = set()
    for counts in product(range(36), repeat=len(squares)):
        num = 9*dot(counts,squares)
        m, rem = divmod(num,total)
        if rem == 0 and sum(counts)<=m<36:
            feasible.add((m, counts[-1]))
    assert feasible == {(0,0),(9,1),(18,2),(27,3)}

    pairs = list(combinations(range(9),2))
    balances = []
    for i,j in pairs:
        values = sorted({abs(w[i]*w[j]) for w in rows}-{0})
        assert all(not any(v) for v in product(range(-35,36),repeat=len(values)) if dot(v,values)==0)
        for value in values:
            balances.append([int(w[i]*w[j]==value)-int(w[i]*w[j]==-value) for w in rows])
    # Each group has a sign balance supported on every one of its eight entries.
    options = []
    for group in groups.values():
        local = [b for b in balances if {i for i,v in enumerate(b) if v} == set(group)]
        assert local
        # Even multiplicity per group excludes totals 9 and 27. At total 18,
        # even pairs with both occurrences on one setting are considered.
        options.append([pair for pair in combinations_with_replacement(group,2)
                        if all(b[pair[0]]+b[pair[1]]==0 for b in local)])
    # Encode all diagonal counts and signed balances as coefficients. Over 18
    # occurrences each coefficient difference is smaller than the radix.
    codes = [0]*len(rows)
    for i in range(9):
        for square in squares:
            codes = [256*c+int(row[i]**2==square) for c,row in zip(codes,rows)]
    for balance in balances:
        codes = [256*c+b for c,b in zip(codes,balance)]
    target,rem = divmod(sum(codes),4)
    assert rem == 0
    choices = [[codes[i]+codes[j] for i,j in group] for group in options]
    left = {sum(sub) for sub in product(*choices[:4])}
    assert all(target-sum(sub) not in left for sub in product(*choices[4:]))
    print("Smallest equally weighted native tight design, counting repetitions: 36.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the exact certificate.")
    check_gains()
    check_equal_weight_minimum()
