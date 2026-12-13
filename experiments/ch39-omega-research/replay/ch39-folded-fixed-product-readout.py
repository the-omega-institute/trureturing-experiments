"""Exact Chapter 39 folded-cut certificates. Run with python3 -IBS."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
import json

BITS = (0, 1)
BASIS = tuple(product(BITS, repeat=3))
TETRA = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
I, X, Y_IMAGINARY, Z = (
    ((1, 0), (0, 1)),
    ((0, 1), (1, 0)),
    ((0, -1), (1, 0)),
    ((1, 0), (0, -1)),
)


def matrix(n, entry):
    return tuple(tuple(Q(entry(i, j)) for j in range(n)) for i in range(n))


def combine(*terms):
    n = len(terms[0][1])
    return matrix(n, lambda i, j: sum(weight * m[i][j] for weight, m in terms))


def mul(a, b):
    return matrix(len(a), lambda i, j: sum(r * s for r, s in zip(a[i], (row[j] for row in b))))


def tensor(a, b):
    n = len(b)
    return matrix(len(a) * n, lambda i, j: a[i // n][j // n] * b[i % n][j % n])


def rank(m):
    rows = [list(row) for row in m]
    pivot_row = 0
    for j in range(len(rows[0])):
        pivot = next((i for i in range(pivot_row, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        for i in range(pivot_row + 1, len(rows)):
            ratio = rows[i][j] / rows[pivot_row][j]
            rows[i] = [x - ratio * y for x, y in zip(rows[i], rows[pivot_row])]
        pivot_row += 1
    return pivot_row


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def action(m, v):
    return tuple(dot(row, v) for row in m)


def commutator_rank(a, p):
    return rank(combine((1, mul(a, p)), (-1, mul(p, a))))


def triplet_singlet(a, b):
    return combine((a, TRIPLET), (b, SINGLET))


I4, I8 = tensor(I, I), tensor(tensor(I, I), I)
SWAP = matrix(4, lambda i, j: i == 2 * (j % 2) + j // 2)
TRIPLET = combine((Q(1, 2), I4), (Q(1, 2), SWAP))
SINGLET = combine((Q(1, 2), I4), (-Q(1, 2), SWAP))
P = matrix(8, lambda i, j: Q(sum(
    BASIS[i] == tuple(BASIS[j][k] for k in perm)
    for perm in permutations(range(3))
), 6))
Q_SECTOR = combine((1, I8), (-1, P))
PAULI_CORRELATION = (tensor(X, X), combine((-1, tensor(Y_IMAGINARY, Y_IMAGINARY))), tensor(Z, Z))


def tetra_effect(sign):
    # Each local effect is (I + n·sigma)/4 or (I - n·sigma)/4.
    # The single-wing terms cancel. The quadratic terms use n=u/sqrt(3).
    assert [sum(v[j] for v in TETRA) for j in range(3)] == [0, 0, 0]
    assert all(dot(u, u) == 3 for u in TETRA)
    assert all(dot(u, v) == -1 for u, v in combinations(TETRA, 2))
    moments = [[sum(v[j] * v[k] for v in TETRA) for k in range(3)] for j in range(3)]
    assert moments == [[4 * (j == k) for k in range(3)] for j in range(3)]
    for u in TETRA:
        scores = [(1 + dot(u, v)) ** 2 for v in TETRA]
        assert sum(scores) == 16
        assert scores.count(16) == 1 and scores.count(0) == 3
    return combine((Q(1, 4), I4), *((Q(sign, 12), m) for m in PAULI_CORRELATION))


def fixed_binary_tables():
    # On the actual planar marked settings, an invariant effect must have
    # its missing ZZ coefficient equal to zero. Test all Boolean tables in
    # the equivalent complex matrix algebra using real and imaginary parts.
    alice = ((0, -1), (-1, 0))  # coefficients (Y,X) for -X and -Y
    bob = ((Q(4, 5), Q(3, 5)), (-Q(4, 5), Q(3, 5)))
    tested = native = 0
    for (ay, ax), (by, bx) in product(alice, bob):
        for table in product(BITS, repeat=4):
            real_terms, imag_terms = [], []
            for (s, t), weight in zip(product((1, -1), repeat=2), table):
                w = Q(weight, 4)
                a = combine((1, I), (s * ax, X))
                b = combine((1, I), (t * bx, X))
                yi = combine((s * ay, Y_IMAGINARY))
                yj = combine((t * by, Y_IMAGINARY))
                real_terms.extend(((w, tensor(a, b)), (-w, tensor(yi, yj))))
                imag_terms.extend(((w, tensor(a, yj)), (w, tensor(yi, b))))
            real, imag = combine(*real_terms), combine(*imag_terms)
            is_native = (
                commutator_rank(tensor(real, I), P) == 0
                and commutator_rank(tensor(imag, I), P) == 0
            )
            assert is_native == (len(set(table)) == 1)
            tested += 1
            native += is_native
    return {"deterministic_tables": tested, "native_tables": native}


def geometry():
    def null_box(x, lo, hi):
        return ((lo - x, hi - x), (lo + x, hi + x))

    a = null_box(0, 2, 11)
    b = null_box(32, 24, 33)
    gaps = (a[0][0] - b[0][1], b[1][0] - a[1][1])
    assert gaps == (1, 45)
    latest_arrivals = (11 + abs(0 - 16), 33 + abs(32 - 16))
    assert max(latest_arrivals) == 49
    assert -18 + 16 < min(2, 24)
    return {
        "opposite_null_gaps": gaps,
        "earliest_match_on_site_16": max(latest_arrivals),
        "example_match": {"site": 16, "time": 50},
        "upstream_flag_seal": [-19, -18],
    }


def main():
    assert mul(P, P) == P and rank(P) == 4
    opposite = tetra_effect(-1)
    same = tetra_effect(1)
    assert opposite == triplet_singlet(Q(1, 6), Q(1, 2))
    assert same == triplet_singlet(Q(1, 3), 0)
    assert [rank(opposite), rank(same)] == [4, 3]
    for m in (opposite, same, combine((1, I4), (-1, opposite)), combine((1, I4), (-1, same))):
        assert commutator_rank(tensor(m, I), P) == 0

    # Rotate one matched antipodal vertex to Z. The symmetric W vector is
    # represented unnormalized, and the final norm is divided by its norm².
    plus = ((1, 0), (0, 0))
    minus = ((0, 0), (0, 1))
    k = combine((Q(1, 2), tensor(tensor(plus, minus), I)))
    w = tuple(Q(sum(bits) == 1) for bits in BASIS)
    assert action(P, w) == w
    leaked = action(Q_SECTOR, action(k, w))
    leakage = dot(leaked, leaked) / dot(w, w)
    assert leakage == Q(1, 18)
    assert commutator_rank(mul(k, k), P) == 4

    # The equality effect and its complement span every native postprocessing
    # of this apparatus. Check rational stochastic rules including endpoints.
    weights = tuple(Q(i, 8) for i in range(9))
    for r, s in product(weights, repeat=2):
        effect = combine((r, opposite), (s, combine((1, I4), (-1, opposite))))
        assert effect == triplet_singlet((r + 5 * s) / 6, (r + s) / 2)
        assert commutator_rank(tensor(effect, I), P) == 0

    print(json.dumps({
        "antipodal_tetra_equal": ["1/6", "1/2"],
        "antipodal_tetra_unequal": ["5/6", "1/2"],
        "aligned_tetra_equal": ["1/3", "0"],
        "aligned_tetra_unequal": ["2/3", "1"],
        "tetra_effect_ranks": [rank(opposite), rank(same)],
        "tetra_postprocessing_rules_checked": len(weights)**2,
        "antipodal_luders_matched_branch_Q_probability_on_W": str(leakage),
        "fixed_chsh_tables": fixed_binary_tables(),
        "folded_chart": geometry(),
    }, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
