"""Replay finite power dilations and a two-interval radiative rank witness."""

import cmath
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import atan2, cos, expm1, sin, sqrt
from pathlib import Path
from runpy import run_path


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def adjoint(a):
    return [[entry.conjugate() for entry in row] for row in zip(*a)]


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, column)) for column in zip(*b)]
            for row in a]


def add(a, b):
    return [[x+y for x, y in zip(row, other)] for row, other in zip(a, b)]


def scale(a, scalar):
    return [[scalar*x for x in row] for row in a]


def diagonal(entries):
    return [[x if i == j else 0 for j in range(len(entries))]
            for i, x in enumerate(entries)]


def block_matrix(rows):
    return [[entry for block in row for entry in block[i]]
            for row in rows for i in range(len(row[0]))]


def rank(a):
    """Exact row reduction for rational matrices."""
    a = [[F(x) for x in row] for row in a]
    next_row = 0
    for column in range(len(a[0])):
        pivot = next((i for i in range(next_row, len(a)) if a[i][column]), None)
        if pivot is None:
            continue
        a[next_row], a[pivot] = a[pivot], a[next_row]
        pivot_row = a[next_row]
        for i in range(next_row+1, len(a)):
            ratio = a[i][column]/pivot_row[column]
            a[i] = [x-ratio*y for x, y in zip(a[i], pivot_row)]
        next_row += 1
    return next_row


def toeplitz_gram(powers):
    m = len(powers)-1
    return block_matrix([[powers[j-i] if j >= i else adjoint(powers[i-j])
                          for j in range(m+1)] for i in range(m+1)])


def innovation_transform(k, m):
    d = len(k)
    zero = scale(k, 0)
    return block_matrix([[identity(d) if j == i else scale(k, -1) if j == i+1 else zero
                          for j in range(m+1)] for i in range(m+1)])


def rational_dilation(rotation, cosines, sines, m):
    """Rotate the source and last memory, shifting the other memories."""
    d = len(cosines)
    k = matmul(rotation, diagonal(cosines))
    active = [i for i, s in enumerate(sines) if s]
    r = len(active)
    if m == 0:
        return k, identity(d)
    n = d+m*r
    u = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(d):
        for j in range(d):
            u[i][j] = k[i][j]
    last = d+(m-1)*r
    for a, j in enumerate(active):
        for i in range(d):
            u[i][last+a] = -rotation[i][j]*sines[j]
        u[d+a][j] = sines[j]
        u[d+a][last+a] = cosines[j]
    for step in range(1, m):
        for a in range(r):
            u[d+step*r+a][d+(step-1)*r+a] = F(1)
    return k, u


def check_exact():
    rotation = [[F(3, 5), -F(4, 5), F(0)], [F(4, 5), F(3, 5), F(0)],
                [F(0), F(0), F(1)]]
    lossy = [(F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)), (F(8, 17), F(15, 17))]
    d = len(rotation)
    for r in range(d+1):
        pairs = lossy[:r]+[(F(1), F(0))]*(d-r)
        cosines, sines = zip(*pairs)
        for m in (0, 1, 2, 4):
            k, u = rational_dilation(rotation, cosines, sines, m)
            n = d+m*r
            assert matmul(adjoint(u), u) == identity(n)
            q = add(identity(d), scale(matmul(adjoint(k), k), -1))
            assert rank(q) == r
            v = [row[:d] for row in identity(n)]
            powers = [identity(d)]
            for _ in range(m):
                v = matmul(u, v)
                powers.append(matmul(powers[-1], k))
                assert v[:d] == powers[-1]
            t = toeplitz_gram(powers)
            z = innovation_transform(k, m)
            zero = scale(q, 0)
            expected = block_matrix([[identity(d) if i == j == 0 else q if i == j else zero
                                      for j in range(m+1)] for i in range(m+1)])
            assert matmul(matmul(adjoint(z), t), z) == expected
            assert rank(t) == n
    k, _ = rational_dilation(rotation, *zip(*lossy), 2)
    assert matmul(k, adjoint(k)) != matmul(adjoint(k), k)
    assert max(c for c, _ in lossy) == F(3, 5)
    assert (1-F(3, 5))/(2*(1+F(3, 5))) == F(1, 8)
    print("16 exact rational grids: ranks, Gram congruences and optimal unitaries verified.")
    print("Strict nonnormal contraction, d=3, m=2: excitation dimension 9, with ground 10.")
    print("Its norm-based eight-state amplitude-error lower bound equals 1/8.")


def check_seven_dimensional_return():
    """An optimal second-step return with exactly calibrated first step."""
    rotation = [[F(3, 5), -F(4, 5), F(0)], [F(4, 5), F(3, 5), F(0)],
                [F(0), F(0), F(1)]]
    # Descending squared loss: q1 > q2 > q3.
    cosines = [F(5, 13), F(8, 17), F(3, 5)]
    sines = [F(12, 13), F(15, 17), F(4, 5)]
    a, one_step = rational_dilation(rotation, cosines, sines, 1)
    u = [row+[F(0)] for row in one_step]+[[F(0)]*6+[F(1)]]
    # Permute output record coordinates so the largest defect moves into the
    # fourth record coordinate and the other two return through crossed modes.
    u[3], u[6] = u[6], u[3]
    u[4], u[5] = u[5], u[4]
    assert matmul(adjoint(u), u) == identity(7)
    assert [row[:3] for row in u[:3]] == a
    a2 = [row[:3] for row in matmul(u, u)[:3]]
    residual = add(a2, scale(matmul(a, a), -1))
    b = [row[3:] for row in u[:3]]
    c = [row[:3] for row in u[3:]]
    assert residual == matmul(b, c)
    inverse_input_root = diagonal([1/s for s in sines])
    inverse_output_root = matmul(matmul(rotation, inverse_input_root), adjoint(rotation))
    normalized = matmul(matmul(inverse_output_root, residual), inverse_input_root)
    assert matmul(adjoint(normalized), normalized) == diagonal([0, 1, 1])
    sharp = sines[1]*sines[2]
    assert matmul(adjoint(residual), residual) == diagonal([0, sharp**2, sharp**2])
    print(f"Seven-dimensional exact-first-step return achieves the sharp norm {sharp}.")


def symmetric_eigenvalues(matrix):
    """Jacobi diagonalization of a small real symmetric matrix."""
    a = [row[:] for row in matrix]
    n = len(a)
    for _ in range(100*n*n):
        p, q = max(((i, j) for i in range(n) for j in range(i+1, n)),
                   key=lambda pair: abs(a[pair[0]][pair[1]]))
        if abs(a[p][q]) < 1e-14:
            return sorted(a[i][i] for i in range(n))
        angle = atan2(2*a[p][q], a[q][q]-a[p][p])/2
        c, s = cos(angle), sin(angle)
        ap, aq, off = a[p][p], a[q][q], a[p][q]
        for i in range(n):
            if i != p and i != q:
                x, y = a[i][p], a[i][q]
                a[i][p] = a[p][i] = c*x-s*y
                a[i][q] = a[q][i] = s*x+c*y
        a[p][p] = c*c*ap-2*c*s*off+s*s*aq
        a[q][q] = s*s*ap+2*c*s*off+c*c*aq
        a[p][q] = a[q][p] = 0.0
    raise ArithmeticError("Jacobi iteration failed to converge")


def hermitian_eigenvalues(a):
    """Realification duplicates the eigenvalues of a Hermitian matrix."""
    real = [[entry.real for entry in row] for row in a]
    imag = [[entry.imag for entry in row] for row in a]
    doubled = symmetric_eigenvalues(block_matrix([[real, scale(imag, -1)], [imag, real]]))
    assert all(abs(x-y) < 2e-10 for x, y in zip(doubled[::2], doubled[1::2]))
    return [(x+y)/2 for x, y in zip(doubled[::2], doubled[1::2])]


def infinity_norm(a):
    return max(sum(abs(x) for x in row) for row in a)


def exponential(a):
    """Taylor expansion at small matrix norm, followed by squaring."""
    reduced = a
    squares = 0
    while infinity_norm(reduced) > 0.25:
        reduced = scale(reduced, 0.5)
        squares += 1
    result = term = identity(len(a))
    for order in range(1, 40):
        term = scale(matmul(term, reduced), 1/order)
        result = add(result, term)
        if infinity_norm(term) < 1e-17:
            break
    else:
        raise ArithmeticError("Matrix exponential series failed to converge")
    for _ in range(squares):
        result = matmul(result, result)
    return result


def reflection_exponential(a, b, j, j2, delta):
    """Independent analytic even/odd exponential for the physical generator."""
    root2 = sqrt(2)
    basis = [[1/root2, 0, 1/root2], [0, 1, 0], [1/root2, 0, -1/root2]]
    even_upper = -1j*j2-(1+b)/2
    even_lower = -1j*delta-0.5
    off = root2*(-1j*j-a/2)
    mean = (even_upper+even_lower)/2
    diff = (even_upper-even_lower)/2
    splitting = cmath.sqrt(diff*diff+off*off)
    positive = cmath.exp(mean+splitting)
    negative = cmath.exp(mean-splitting)
    common = (positive+negative)/2
    factor = (positive-negative)/(2*splitting)
    odd = cmath.exp(1j*j2-(1-b)/2)
    evolution = [[common+factor*diff, factor*off, 0],
                 [factor*off, common-factor*diff, 0], [0, 0, odd]]
    return matmul(matmul(basis, evolution), adjoint(basis))


def check_radiation():
    current = Path(__file__).parent
    overlap = run_path(str(current/"ch39-collective-graviton-emission.py"))["overlap"]
    transfer = run_path(str(current/"ch39-collective-graviton-exchange.py"))["retarded_transfer"]
    print("y       setting    smallest defect     lambda_8(T)/2   norm bound      fixed-first-step return")
    with localcontext() as context:
        context.prec = 100
        for y in map(Decimal, ("0.1", "0.2", "0.4")):
            a, b = overlap(y), overlap(2*y)
            j, j2 = -transfer(y)[0], -transfer(2*y)[0]
            g = [[1, float(a), float(b)], [float(a), 1, float(a)], [float(b), float(a), 1]]
            smallest_g = hermitian_eigenvalues(g)[0]
            assert smallest_g > 0
            for setting, delta in (("untuned", Decimal(0)), ("tuned", j2-b*j/a)):
                h = [[0, float(j), float(j2)], [float(j), float(delta), float(j)],
                     [float(j2), float(j), 0]]
                generator = add(scale(h, -1j), scale(g, -0.5))
                # Dimensionless interval Gamma_0*tau=1. The reflection formula
                # avoids loss of precision from many squarings at large exchange.
                k = reflection_exponential(*map(float, (a, b, j, j2, delta)))
                comparison = exponential(generator)
                assert infinity_norm(add(k, scale(comparison, -1))) < 5e-9
                q = add(identity(3), scale(matmul(adjoint(k), k), -1))
                defects = hermitian_eigenvalues(q)
                assert defects[0] > 0
                # The contraction norm bound follows from the differential inequality.
                assert defects[0] >= -expm1(-smallest_g)-1e-12
                if setting == "tuned":
                    assert abs(defects[0]+expm1(-smallest_g)) < 1e-12
                contraction_norm = sqrt(1-defects[0])
                t = toeplitz_gram([identity(3), k, matmul(k, k)])
                z = innovation_transform(k, 2)
                zero = scale(k, 0)
                expected = block_matrix([[identity(3), zero, zero],
                                         [zero, q, zero], [zero, zero, q]])
                residual = add(matmul(matmul(adjoint(z), t), z), scale(expected, -1))
                assert infinity_norm(residual) < 1e-11
                eigenvalues = hermitian_eigenvalues(t)
                assert eigenvalues[0] > 0
                simple = (1-contraction_norm)/(2*(1+contraction_norm))
                spectral = eigenvalues[1]/2  # second-smallest = lambda_8 descending
                assert eigenvalues[0]/2 >= simple-1e-11
                assert spectral >= simple-1e-11
                fixed_first = sqrt(defects[0]*defects[1])
                print(f"{y:<7} {setting:<10} {defects[0]:.9g}       {spectral:.9g}     "
                      f"{simple:.9g}     {fixed_first:.9g}")
    print("Six radiative contractions: positive defect, Gram congruence and rank bounds verified.")


if __name__ == "__main__":
    check_exact()
    check_seven_dimensional_return()
    check_radiation()
