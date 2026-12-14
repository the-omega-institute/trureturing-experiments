"""Independent R526 rooted DFA and homogeneous Pauli score enclosure."""
from fractions import Fraction as Q
from itertools import product

DEPTHS = range(44, 50)
ROWS = "123"
SWAP = str.maketrans("12", "21")
T = Q(196, 25)
GRID = 2**256
REPORT = 10**55
ACCEPT = {0, 2, 4, 10}
TRANSITIONS = (
    (1, 2, 3), (4, 5, 6), (0, 5, 7), (0, 8, 6),
    (9, 10, 9), (1, 10, 11), (1, 12, 9), (13, 2, 11),
    (13, 12, 3), (4, 14, 14), (4, 14, 14), (15, 5, 14),
    (15, 14, 6), (15, 8, 7), (9, 10, 9), (9, 12, 11),
)
MIRROR = (2, 5, 0, 7, 10, 1, 11, 3, 13, 14, 4, 6, 15, 8, 9, 12)
EVEN = {0, 4, 5, 6, 7, 8, 14, 15}
ODD = set(range(16)) - EVEN


def tagged(word, start=0):
    for row in word:
        start = TRANSITIONS[start][int(row) - 1]
    return start


def preimages(word, tag):
    return {start for start in range(16) if tagged(word, start) == tag}


def check_mirror(word):
    mirror = word.translate(SWAP)
    canonical_tags = {tagged(word, state) for state in range(16)}
    mirror_tags = {tagged(mirror, state) for state in range(16)}
    assert canonical_tags & ACCEPT == {10} and mirror_tags & ACCEPT == {4}
    assert preimages(mirror, 4) == {MIRROR[i] for i in preimages(word, 10)}


def predecessors(length):
    return ("".join(rows) for rows in product(ROWS, repeat=length))


def ceildiv(n, d):
    return -(-n // d)


def qbox(lo, hi=None):
    return int((lo * GRID).__floor__()), int(((lo if hi is None else hi) * GRID).__ceil__())


SEED = tuple(qbox(Q(value, 5)) for value in (4, 3, 3, 5))


def square_polynomials(scale, x, a, b, z):
    return (
        scale**2 + 2*x*x + a*a + b*b + z*z,
        2*x*(scale + z), 2*(scale*a + b*z),
        2*(scale*b + a*z), 2*(scale*z + x*x + a*b),
    )


def step(state, row, retention):
    c_lo, c_hi = retention
    pinched = [
        (lo, hi) if row == axis else (lo*c_lo // GRID, ceildiv(hi*c_hi, GRID))
        for (lo, hi), axis in zip(state, "3123", strict=True)
    ]
    lo, hi = zip(*pinched, strict=True)
    norm_lo, *nums_lo = square_polynomials(GRID, *lo)
    norm_hi, *nums_hi = square_polynomials(GRID, *hi)
    # All unnormalized polynomial coefficients are nonnegative. Evaluate at
    # the two corners exactly, then use opposite norm endpoints to divide.
    return tuple((n*GRID // norm_hi, ceildiv(m*GRID, norm_lo))
                 for n, m in zip(nums_lo, nums_hi, strict=True))


def score_excess(state):
    (xl, xu), (al, au), (bl, bu), _ = state
    lower = (2*xl + al + bl)**2
    upper = (2*xu + au + bu)**2
    denominator = 25*GRID**2
    return (((25*lower - 196*GRID**2)*REPORT) // denominator,
            ceildiv((25*upper - 196*GRID**2)*REPORT, denominator))


def family(suffixes, depth):
    for canonical in sorted(suffixes):
        for suffix in (canonical, canonical.translate(SWAP)):
            suffix_tag = 10 if suffix == canonical else 4
            for prefix in predecessors(depth-len(suffix)):
                word = prefix + suffix
                actual = tagged(word)
                if actual in ACCEPT:
                    assert actual == suffix_tag
                    yield word, actual


def score_rows(rows, eta_lo, eta_hi, old):
    c = qbox(1-eta_hi, 1-eta_lo)
    prefix_states = {"": SEED}
    summary = None
    for word, tag in rows:
        prefix = word[:-39]
        if prefix not in prefix_states:
            state = SEED
            for row in prefix:
                state = step(state, row, c)
            prefix_states[prefix] = state
        state = prefix_states[prefix]
        for row in word[-39:]:
            state = step(state, row, c)
        lower, upper = score_excess(state)
        assert lower <= upper < 0, (word, lower, upper)
        previous_lo, previous_hi = old.pop((word, tag))
        assert previous_lo <= lower <= upper <= previous_hi, word
        if summary is None:
            summary = {
                "count": 0, "max_score_excess_e55": [lower, upper],
                "upper_witness": word, "upper_witness_tag": tag,
            }
        summary["count"] += 1
        summary["max_score_excess_e55"][0] = max(lower, summary["max_score_excess_e55"][0])
        if upper > summary["max_score_excess_e55"][1]:
            summary["max_score_excess_e55"][1] = upper
            summary["upper_witness"], summary["upper_witness_tag"] = word, tag
    assert summary is not None and not old
    summary["max_score_excess_e55"] = list(map(str, summary["max_score_excess_e55"]))
    return summary
