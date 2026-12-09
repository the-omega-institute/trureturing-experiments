"""Sharp two-step return bounds for fixed first-step amplitudes."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import expm1, sqrt
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).parent
previous = run_path(str(ROOT / "ch39-finite-radiation-dilation.py"))
identity = previous["identity"]
adjoint = previous["adjoint"]
matmul = previous["matmul"]
add = previous["add"]
scale = previous["scale"]
diagonal = previous["diagonal"]
block_matrix = previous["block_matrix"]
rank = previous["rank"]
toeplitz_gram = previous["toeplitz_gram"]
rational_dilation = previous["rational_dilation"]
reflection_exponential = previous["reflection_exponential"]
hermitian_eigenvalues = previous["hermitian_eigenvalues"]


def zeros(rows, columns):
    return [[0] * columns for _ in range(rows)]


def direct_sum(a, b):
    return block_matrix([[a, zeros(len(a), len(b))],
                         [zeros(len(b), len(a)), b]])


def pad_identity(a, dimension):
    assert len(a) <= dimension
    if len(a) == dimension:
        return a
    return direct_sum(a, identity(dimension-len(a)))


def plane_rotation(d):
    rotation = identity(d)
    if d > 1:
        rotation[0][:2] = [Fraction(3, 5), -Fraction(4, 5)]
        rotation[1][:2] = [Fraction(4, 5), Fraction(3, 5)]
    return rotation


def sharp_squared(defects, record_dimension):
    """The defects are sorted in increasing order."""
    d = len(defects)
    k = max(0, 2*d-record_dimension)
    return max((defects[i]*defects[k-1-i] for i in range(k)), default=0)


def normalized_gram(a, a2, rotation, sines, normalized):
    """Eliminate the middle time, whiten both defects, then eliminate F."""
    d = len(a)
    one, zero = identity(d), zeros(d, d)
    t = toeplitz_gram([one, a, a2])
    transform = block_matrix([[zero, one, zero],
                              [one, scale(adjoint(a), -1), scale(a, -1)],
                              [zero, zero, one]])
    inverse_in = diagonal([1/s for s in sines])
    inverse_out = matmul(matmul(rotation, inverse_in), adjoint(rotation))
    whiten = direct_sum(one, direct_sum(inverse_out, inverse_in))
    eliminate = block_matrix([[one, zero, zero],
                              [zero, one, scale(normalized, -1)],
                              [zero, zero, one]])
    transform = matmul(matmul(transform, whiten), eliminate)
    result = matmul(matmul(adjoint(transform), t), transform)
    defect_f = add(one, scale(matmul(adjoint(normalized), normalized), -1))
    assert result == direct_sum(one, direct_sum(one, defect_f))
    assert rank(t) == 2*d+rank(defect_f)
    return t


def check_exact_return(rotation, cosines, sines, return_left, return_right,
                       return_cosines, return_sines, record_dimension):
    """Build the prescribed unitary and check both compressed steps exactly."""
    d = len(cosines)
    a, initial = rational_dilation(rotation, cosines, sines, 1)
    initial = pad_identity(initial, d+record_dimension)
    _, record = rational_dilation(return_left, return_cosines, return_sines, 1)
    record = pad_identity(record, record_dimension)
    record = matmul(record, pad_identity(adjoint(return_right), record_dimension))
    u = matmul(direct_sum(identity(d), record), initial)
    assert matmul(adjoint(u), u) == identity(d+record_dimension)
    assert [row[:d] for row in u[:d]] == a
    a2 = [row[:d] for row in matmul(u, u)[:d]]
    residual = add(a2, scale(matmul(a, a), -1))
    b = [row[d:] for row in u[:d]]
    c = [row[:d] for row in u[d:]]
    assert residual == matmul(b, c)
    root_in = diagonal(sines)
    root_out = matmul(matmul(rotation, root_in), adjoint(rotation))
    expected_f = scale(matmul(matmul(matmul(rotation, return_left),
                                     diagonal(return_cosines)),
                              adjoint(return_right)), -1)
    assert residual == matmul(matmul(root_out, expected_f), root_in)
    normalized_gram(a, a2, rotation, sines, expected_f)
    f_defect = add(identity(d), scale(matmul(adjoint(expected_f), expected_f), -1))
    assert rank(f_defect) <= record_dimension-d
    return residual


def check_sharp():
    # Exact rational cosines and sines with increasing squared defects.
    pairs = [(Fraction(24, 25), Fraction(7, 25)),
             (Fraction(12, 13), Fraction(5, 13)),
             (Fraction(15, 17), Fraction(8, 17)),
             (Fraction(4, 5), Fraction(3, 5)),
             (Fraction(3, 5), Fraction(4, 5)),
             (Fraction(5, 13), Fraction(12, 13))]
    configurations = [pairs[:d] for d in range(1, len(pairs)+1)]
    configurations.append([pairs[1], pairs[1], pairs[3], pairs[3]])
    count = singular_count = 0
    for configuration in configurations:
        d = len(configuration)
        cosines, sines = zip(*configuration)
        defects = [s*s for s in sines]
        for r in range(d, 2*d+2):
            k = max(0, 2*d-r)
            permutation = identity(d)
            for i in range(k):
                permutation[i] = identity(d)[k-1-i]
            residual = check_exact_return(plane_rotation(d), cosines, sines,
                                          permutation, identity(d),
                                          [1]*k+[0]*(d-k),
                                          [0]*k+[1]*(d-k), r)
            expected = [defects[i]*defects[k-1-i] if i < k else 0
                        for i in range(d)]
            assert matmul(adjoint(residual), residual) == diagonal(expected)
            assert max(expected) == sharp_squared(defects, r)
            count += 1
            # For the h-th singular value, retain h-1 large defect
            # directions and reverse the smaller k-h+1.
            for h in range(2, k+1):
                smaller = k-h+1
                permutation = identity(d)
                for i in range(smaller):
                    permutation[i] = identity(d)[smaller-1-i]
                residual = check_exact_return(plane_rotation(d), cosines, sines,
                                              permutation, identity(d),
                                              [1]*k+[0]*(d-k),
                                              [0]*k+[1]*(d-k), r)
                paired = [defects[i]*defects[smaller-1-i] for i in range(smaller)]
                expected = paired+[q*q for q in defects[smaller:k]]+[0]*(d-k)
                assert matmul(adjoint(residual), residual) == diagonal(expected)
                assert sorted(expected, reverse=True)[h-1] == max(paired)
                singular_count += 1
    print(f"{count} exact reversal constructions, including repeated defects and surplus records.")
    print(f"{singular_count} further exact constructions attaining individual singular-value floors.")


def check_feasibility():
    # A strictly contractive nonnormal first step. Prescribe rational F in its
    # defect eigenvector coordinates with zero, partial and unit singular values.
    d = 3
    rotation = plane_rotation(d)
    cosines = [Fraction(12, 13), Fraction(15, 17), Fraction(3, 5)]
    sines = [Fraction(5, 13), Fraction(8, 17), Fraction(4, 5)]
    a, _ = rational_dilation(rotation, cosines, sines, 1)
    assert matmul(adjoint(a), a) != matmul(a, adjoint(a))
    root_in = diagonal(sines)
    root_out = matmul(matmul(rotation, root_in), adjoint(rotation))
    checked = realizations = 0
    rejected = 0
    pairs = [(1, 0), (Fraction(3, 5), Fraction(4, 5)), (0, 1)]
    # The cases with a singular value 6/5 cannot be realized at any dimension.
    for first in range(4):
        for second in range(3):
            for third in range(3):
                choices = (first, second, third)
                singulars = [pairs[i][0] if i < 3 else Fraction(6, 5)
                             for i in choices]
                modal = matmul(matmul(rotation, diagonal(singulars)), adjoint(rotation))
                f = scale(matmul(rotation, modal), -1)
                residual = matmul(matmul(root_out, f), root_in)
                a2 = add(matmul(a, a), residual)
                t = normalized_gram(a, a2, rotation, sines, f)
                expected_defect = matmul(
                    matmul(rotation, diagonal([1-x*x for x in singulars])),
                    adjoint(rotation))
                assert add(identity(d), scale(matmul(adjoint(f), f), -1)) == expected_defect
                positive = all(x <= 1 for x in singulars)
                minimum_records = rank(t)-d
                for r in range(d, 2*d+2):
                    feasible = positive and minimum_records <= r
                    assert feasible == (positive and sum(x != 1 for x in singulars) <= r-d)
                    checked += 1
                    if feasible:
                        rebuilt = check_exact_return(rotation, cosines, sines,
                                                     rotation, rotation, singulars,
                                                     [pairs[i][1] for i in choices], r)
                        assert rebuilt == residual
                        realizations += 1
                    else:
                        rejected += 1
    print(f"{checked} first/second-step feasibility checks. "
          f"{realizations} exact unitary realizations and {rejected} failures.")


def check_radiation():
    overlap = run_path(str(ROOT / "ch39-collective-graviton-emission.py"))["overlap"]
    transfer = run_path(str(ROOT / "ch39-collective-graviton-exchange.py"))["retarded_transfer"]
    print("y      setting      7 states       8 states       9 states       10 states")
    with localcontext() as context:
        context.prec = 100
        for y in map(Decimal, ("0.4", "0.2", "0.1", "0.05", "0.025")):
            a, b = overlap(y), overlap(2*y)
            j, j2 = -transfer(y)[0], -transfer(2*y)[0]
            for setting, delta in (("untuned", Decimal(0)), ("tuned", j2-b*j/a)):
                if setting == "tuned":
                    # Commuting generator. Its defect spectrum needs only G,
                    # avoiding large exchange phases in the small-y limit.
                    split = (b*b+8*a*a).sqrt()
                    rates = ((2+b-split)/2, 1-b, (2+b+split)/2)
                    defects = sorted(float(1-(-rate).exp()) for rate in rates)
                else:
                    k = reflection_exponential(*map(float, (a, b, j, j2, delta)))
                    q = add(identity(3), scale(matmul(adjoint(k), k), -1))
                    defects = hermitian_eigenvalues(q)
                assert 0 < defects[0] <= defects[1] <= defects[2] < 1
                bounds = [sqrt(sharp_squared(defects, r)) for r in range(3, 7)]
                assert bounds == sorted(bounds, reverse=True) and bounds[-1] == 0
                print(f"{str(y):<7}{setting:<12}" + " ".join(f"{x:<14.8g}" for x in bounds))
                if y == Decimal("0.025"):
                    # Check the near-zone hierarchy numerically against the
                    # independently derived limits at dimensionless hold s=1.
                    odd, dark = 22/21, 20/1323
                    if setting == "tuned":
                        expected = [odd*float(y)**2,
                                    sqrt(odd*dark)*float(y)**3, dark*float(y)**4]
                    else:
                        even = -expm1(-(3-257/sqrt(8193))/2)
                        expected = [even, sqrt(odd*even)*float(y), odd*float(y)**2]
                    assert all(abs(actual/theory-1) < 0.02
                               for actual, theory in zip(bounds, expected))
    print("Ten radiation cases verified, including the small-spacing slot hierarchy.")


if __name__ == "__main__":
    check_sharp()
    check_feasibility()
    check_radiation()
