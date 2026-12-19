"""Check exact parity bounds on signed complex and quaternion product Grams."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


HERALD = run_path(str(Path(__file__).with_name("flat-product-fixed-herald-singlet.py")))
TABLE = HERALD["OCTONION_TABLE"]

# Columns e5,e6 of MonsterTwistedOctonionNorm.mul in the same convention.
OCTONION_EXTENSION = ((6, 7), (-5, -8), (8, -5), (-7, 6), (2, 3))


def signed_blocks(rows, width):
    """Return the signed output label for each input pair."""
    if rows == 2:
        left = (0, 1)
        full = (0, 1)
        tail = (0,)
    else:
        left = (1, 2, 3) if rows == 3 else tuple(range(4))
        full = (0, 1, 2, 3)
        tail = (1, 2, 3) if width % 4 == 3 else (0,)
    blocks = [full] * (width // len(full))
    if width % len(full):
        assert len(tail) == width % len(full)
        blocks.append(tail)

    columns = {}
    offset = 0
    for block, right in enumerate(blocks):
        for row, col in product(range(rows), range(len(right))):
            entry = TABLE[left[row]][right[col]]
            columns[row, offset + col] = ((block, abs(entry)), 1 if entry > 0 else -1)
        offset += len(right)
    assert offset == width
    return columns


def check_fixture(rows, width, expected, columns=None, spectrum=None):
    if columns is None:
        columns = signed_blocks(rows, width)
    cells = tuple(product(range(rows), range(width)))
    assert len(columns) == rows * width

    def gram(first, second):
        label, sign = columns[first]
        other_label, other_sign = columns[second]
        return sign * other_sign if label == other_label else 0

    for (i, j), (k, ell) in product(cells, repeat=2):
        # Exact real flatness by cancellation under the second-factor
        # transpose. Positivity follows from the signed column factor.
        assert gram((i, j), (k, ell)) + gram((i, ell), (k, j)) == 2*(i == k and j == ell)
    counts = Counter(label for label, sign in columns.values())
    eigenvalues = sorted(counts.values(), reverse=True)
    assert sum(eigenvalues) == rows * width
    assert sum(eigenvalues[:width]) == expected
    if spectrum is not None:
        assert eigenvalues == spectrum


def check_equality_fixtures():
    check_fixture(4, 3, 9, spectrum=[3]*4)
    check_fixture(4, 5, 17, spectrum=[4]*4 + [1]*4)
    octonion = [base + extra for base, extra in zip(TABLE, OCTONION_EXTENSION, strict=True)]
    columns = {}
    for i, j in product(range(5), range(7)):
        entry = octonion[i][j]
        columns[i, j] = ((0, abs(entry)), 1 if entry > 0 else -1)
    check_fixture(5, 7, 31, columns, [5]*3 + [4]*5)

    columns = signed_blocks(4, 3)
    columns.update({(4, j): ((1, j), 1) for j in range(3)})
    check_fixture(5, 3, 9, columns, [3]*4 + [1]*3)


def check_five_by_five_gap():
    columns = {}
    for i, j in product(range(5), repeat=2):
        entry = TABLE[i][j]
        columns[i, j] = ((0, abs(entry)), 1 if entry > 0 else -1)
    check_fixture(5, 5, 19, columns, [5, 4, 4, 4, 2, 2, 2, 2])

    bound = Fraction(58, 3)
    half = Fraction(1, 2)
    # The degree-two identity is determined by these three rational values.
    for d in (0, half, 1):
        assert (1-d)**2 + d == Fraction(3, 4) + (d-half)**2
    # Each affine remainder is determined by two exact values.
    for delta in (0, 1):
        assert bound - (19 + Fraction(delta, 3)) == Fraction(1-delta, 3)
    for delta in (1, 5):
        assert bound - (22 - Fraction(8*delta, 3)) == Fraction(8*(delta-1), 3)
    assert 21 - bound == Fraction(5, 3)
    print("PASS five-by-five octonion lower bound 19 and deficit ceiling 58/3.")


def check_psd_completion_estimate():
    # Nonnegative rational points on the unit circle give exact d_i roots.
    points = [
        (1, 0),
        (0, 1),
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(12, 13)),
    ]
    for (p_i, s_i), (p_j, s_j) in product(points, repeat=2):
        d_i, d_j = 1-p_i**2, 1-p_j**2
        assert (d_i, d_j) == (s_i**2, s_j**2)
        a, c = p_i*p_j, s_i*s_j
        weight = Fraction((1-p_i)*(1+p_j) + c, 2)
        additive = Fraction(d_i + d_j + p_j - p_i, 2)
        assert weight == additive + Fraction((c-a)*(1-a-c), 2)
        assert c**2-a**2 == d_i+d_j-1

    eighth = Fraction(1, 8)
    ceiling = Fraction(305, 16)
    for r in (0, eighth, Fraction(1, 3)):
        assert 19+r-4*r*r == ceiling-4*(r-eighth)**2
    assert 5*Fraction(19, 5) == 19
    assert ceiling < Fraction(58, 3)
    print("PASS PSD completion weight identity and five-by-five ceiling 305/16.")


def check_fourth_eigenvalue_rigidity_controls():
    first = ((0, -1, 0, 0), (1, 0, 0, 0), (0, 0, 0, -1), (0, 0, 1, 0))
    second = ((0, 0, -1, 0), (0, 0, 0, 1), (1, 0, 0, 0), (0, -1, 0, 0))

    def entry(left, right, i, j):
        return sum(left[i][k] * right[k][j] for k in range(4))

    for matrix in (first, second):
        for i, j in product(range(4), repeat=2):
            assert matrix[i][j] == -matrix[j][i]
            assert entry(matrix, matrix, i, j) == -(i == j)
    for i, j in product(range(4), repeat=2):
        assert entry(first, second, i, j) == -entry(second, first, i, j)

    # The mixed branch can occur for a single transverse direction.
    # These nine input pairs determine each bivariate quadratic identity.
    reference = tuple(tuple(int(i == j and i < 4) for j in range(5)) for i in range(5))
    mixed = ((0, -1, 0, 0, 0), (1, 0, 0, 0, 0), (0, 0, 0, 0, 1),
             (0, 0, 0, 0, 0), (0, 0, 0, 1, 0))
    # Full slice energy alone permits a retained deficit of two.
    assert sum(value**2 for row in reference for value in row) == 4
    assert sum(value**2 for row in mixed for value in row) == 4
    assert sum(value**2 for row in mixed[:4] for value in row[:4]) == 2
    for a, b in product((-1, 0, 1), repeat=2):
        pencil = tuple(tuple(a * p + b * q for p, q in zip(row_p, row_q, strict=True))
                       for row_p, row_q in zip(reference, mixed, strict=True))
        vector = (0, 0, b, 0, -a)
        for i, j in product(range(5), repeat=2):
            deficit = (a*a + b*b) * (i == j) - sum(row[i] * row[j] for row in pencil)
            assert deficit == vector[i] * vector[j]
    print("PASS fourth-eigenvalue rigidity controls and exact mixed branch.")
    check_guarded_rectangle(first, second)


def check_guarded_rectangle(first, second):
    """Check the polynomial deficit and the affine weighted Gram."""
    identity = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    zero = tuple((0,)*4 for _ in range(4))
    third = tuple(tuple(sum(first[i][k]*second[k][j] for k in range(4))
                        for j in range(4)) for i in range(4))
    # The quaternion blocks are shared with the rigidity controls.
    retained = (identity, first, second, third, zero)
    k = (1, 0, 0, 0)
    h = tuple(row[0] for row in third)
    assert sum(x*x for x in h) == 1
    assert sum(x*y for x, y in zip(h, k, strict=True)) == 0

    slices = []
    deficit_factors = []
    for mode, q in enumerate(retained):
        border = int(mode == 4)
        corner = -int(mode == 3)
        a = tuple(q[i] + (border*h[i],) for i in range(4))
        a += (tuple(border*value for value in k) + (corner,),)
        slices.append(a)
        # M(z) = [t(I-kk^T) | -(Q^T h-r3 k)].
        g = tuple(sum(q[j][i]*h[j] for j in range(4)) + corner*k[i]
                  for i in range(4))
        m = tuple(tuple(border*(identity[i][j]-k[i]*k[j]) for j in range(4))
                  + (-g[i],) for i in range(4))
        deficit_factors.append(m)

    # Stacking A and M makes their quadratic identity an exact
    # coefficient check on five 9-by-5 matrices. The 15 coefficients
    # exhaust the monomials z_u^2 and z_u*z_v, u<v.
    stacked = [a + m for a, m in zip(slices, deficit_factors, strict=True)]
    for u in range(5):
        for v in range(u, 5):
            for i, j in product(range(5), repeat=2):
                coefficient = sum(row_u[i]*row_v[j]
                                  for row_u, row_v in zip(stacked[u], stacked[v], strict=True))
                if u != v:
                    coefficient += sum(row_v[i]*row_u[j]
                                       for row_u, row_v in zip(stacked[u], stacked[v], strict=True))
                assert coefficient == int(u == v and i == j)

    # Row-major vectorization uses the ordered product coordinates (i,j).
    vectors = [tuple(value for row in a for value in row) for a in slices]
    energies = (4, 4, 4, 5, 2)
    for u, v in product(range(5), repeat=2):
        inner = sum(x*y for x, y in zip(vectors[u], vectors[v], strict=True))
        assert inner == energies[u]*int(u == v)

    # C(a,b) = C0 + a Ca + b Cb. Check its exact spectral action
    # coefficientwise, including the normalization of both variable rows.
    c0 = tuple(tuple(sum(vectors[u][i]*vectors[u][j] for u in range(3))
                     for j in range(25)) for i in range(25))
    ca = tuple(tuple(Fraction(x*y, 5) for y in vectors[3]) for x in vectors[3])
    cb = tuple(tuple(Fraction(x*y, 2) for y in vectors[4]) for x in vectors[4])
    for matrix, eigenvalues in ((c0, (4, 4, 4, 0, 0)),
                                (ca, (0, 0, 0, 1, 0)),
                                (cb, (0, 0, 0, 0, 1))):
        for vector, eigenvalue in zip(vectors, eigenvalues, strict=True):
            assert tuple(sum(x*y for x, y in zip(row, vector, strict=True))
                         for row in matrix) == tuple(eigenvalue*x for x in vector)

    # At (a,b)=(5,2), the rank-five witness vanishes on e4 tensor e1.
    assert all(a[4][1] == 0 for a in slices)

    # A wrong sign on the r3 corner fails the product cap on (h,1),(k,1).
    x, y = h + (1,), k + (1,)
    pairing = tuple(sum(x[i]*a[i][j]*y[j] for i, j in product(range(5), repeat=2))
                    for a in slices)
    cap = sum(value*value for value in x)*sum(value*value for value in y)
    assert pairing == (0, 0, 0, 0, 2)
    assert sum(value*value for value in pairing) == cap == 4
    assert (pairing[3]+2)**2 + pairing[4]**2 == 8 > cap
    print("PASS guarded rectangle: 15 matrix coefficients, diagonal covariance, "
          "and affine Gram spectral action.")


def check_explicit_rigidity_gap():
    """Replay exact arithmetic in the explicit fourth-eigenvalue estimate."""
    delta = Fraction(1, 400)
    tau = Fraction(1, 20)
    alpha = tau + delta
    beta = tau + 2*delta
    rho = delta + 4*alpha**2 + 2*beta
    assert tau**2 == delta
    assert (alpha, beta, rho) == (Fraction(21, 400), Fraction(11, 200), Fraction(4941, 40000))
    t_squared = 2*tau
    assert delta/t_squared + t_squared/4 + 2*delta == beta
    assert 0 < alpha**2 < 1-rho < Fraction(15, 16)**2
    assert rho + 2*alpha*Fraction(15, 16) - alpha**2 < Fraction(15, 32)**2
    retained_bound = Fraction(15, 32) + 2*alpha
    assert retained_bound == Fraction(459, 800)
    assert 2 + 3*retained_bound**2 == Fraction(1912043, 640000) < 3
    assert delta**2 == Fraction(1, 160000)
    assert delta <= Fraction(1, 32) < 2*rho
    # The scalar spectral bounds admit an ordered tuple inside the gap.
    s = Fraction(1, 800)
    eta = s/2
    lead = 4-s**2
    scalar_spectrum = (lead, lead, lead, 4+eta+3*s**2-s, 3+s)
    assert all(a >= b for a, b in zip(scalar_spectrum, scalar_spectrum[1:]))
    assert 19 < sum(scalar_spectrum) == 19+eta < Fraction(305, 16)
    assert scalar_spectrum[3] > 4-delta and scalar_spectrum[4] > 3
    assert lead > 4-delta**2

    def diag(entries):
        return tuple(tuple(x if i == j else 0 for j in range(len(entries)))
                     for i, x in enumerate(entries))

    def mm(left, right):
        return tuple(tuple(sum(a*b for a, b in zip(row, col, strict=True))
                           for col in zip(*right, strict=True)) for row in left)

    def transpose(matrix):
        return tuple(zip(*matrix, strict=True))

    def add(left, right, scale=1):
        return tuple(tuple(a+scale*b for a, b in zip(row_l, row_r, strict=True))
                     for row_l, row_r in zip(left, right, strict=True))

    # Distinct rational retained diagonals and a dense transverse slice
    # exercise the signed congruence with both border vectors present.
    p = tuple(1-Fraction(i, 20000) for i in range(1, 5))
    assert sum(1-x*x for x in p) <= delta
    reference = diag((*p, 0))
    transverse = ((1, 2, 3, 4, 5), (6, 8, 10, 12, 14), (1, 3, 7, 11, 13),
                  (0, 2, 6, 7, 8), (4, 2, -3, 5, 0))
    for block in (transverse, transpose(transverse)):
        gram = mm(transpose(block), block)
        for t in (Fraction(1, 5), Fraction(3, 7), Fraction(9, 10)):
            def congruent_deficit(signed_t):
                pencil = add(reference, block, signed_t)
                deficit = add(diag((1+t*t,)*5), mm(transpose(pencil), pencil), -1)
                scale = diag((1/signed_t,)*4+(1,))
                return mm(scale, mm(deficit, scale))

            twice_average = add(congruent_deficit(t), congruent_deficit(-t))
            cross = tuple(-p[i]*block[i][4] for i in range(4))
            expected = tuple(
                tuple((1+(1-p[i]**2)/t**2)*(i == j)-gram[i][j] for j in range(4))
                + (cross[i],) for i in range(4)
            ) + (cross + (1+t*t*(1-gram[4][4]),),)
            assert twice_average == add(expected, expected)

    # The projection sends the six skew coordinate matrices into two
    # explicit independent anticommuting directions.
    rotation = ((0, -1, 0, 0), (1, 0, 0, 0), (0, 0, 0, -1), (0, 0, 1, 0))

    def elementary(i, j):
        return tuple(tuple(int((a, b) == (i, j))-int((a, b) == (j, i))
                           for b in range(4)) for a in range(4))

    image_basis = (add(elementary(0, 2), elementary(1, 3), -1),
                   add(elementary(0, 3), elementary(1, 2)))
    assert image_basis[0][0][2] == image_basis[1][0][3] == 1
    assert image_basis[0][0][3] == image_basis[1][0][2] == 0
    projected = set()
    for i in range(4):
        for j in range(i+1, 4):
            skew = elementary(i, j)
            twice_projection = add(skew, mm(rotation, mm(skew, rotation)))
            assert add(mm(rotation, twice_projection),
                       mm(twice_projection, rotation)) == diag((0,)*4)
            projected.add(twice_projection)
    assert projected == {diag((0,)*4), image_basis[0], image_basis[1],
                         add(diag((0,)*4), image_basis[0], -1)}

    print("PASS explicit fourth-eigenvalue threshold, signed averages, and skew projection.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    for width in range(1, 14, 2):
        for rows in (2, 3, 4):
            check_fixture(rows, width, (width - 1)*rows + 1)
    for width in range(2, 14, 2):
        check_fixture(2, width, 2*width)
    check_equality_fixtures()
    print("PASS exact sharp odd-width spectra for two through four rows, five-row edge cases, and even-width complex spectra")
    check_five_by_five_gap()
    check_psd_completion_estimate()
    check_fourth_eigenvalue_rigidity_controls()
    check_explicit_rigidity_gap()
