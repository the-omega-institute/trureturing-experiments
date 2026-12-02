"""Check the minimax budget for a fair choice between two fixed count rules.

Run from the replay directory using
    python3 native-binary-decisions/shell_triangle_fair_budget.py .
The calibration and python-flint version are those used in the Bernstein certificate.
"""
from math import comb

from flint import arb
import shell_triangle_residue_bernstein as certificate


BOUND = 3021
FIXED_POINT_SCALE = 10**40


def integer_upper(value):
    """Round up the right endpoint after exact integer scaling."""
    return int((value * FIXED_POINT_SCALE).upper().ceil().unique_fmpz())


def base_scores(destructive_count):
    """Five upper bounds for unnormalized scores at sample size 3021."""
    constructive_count = BOUND - destructive_count
    coefficient = comb(BOUND, destructive_count)

    def likelihood(p):
        return coefficient * p**constructive_count * (1 - p)**destructive_count

    grid = certificate.data
    atoms = certificate.atoms
    weights = [likelihood(p) for p, _ in grid]
    atom_weights = [prior * likelihood(p) for prior, p, _ in atoms]
    mass = certificate.Fourier(weights, BOUND) + sum(atom_weights)
    u_mid, j_mid = certificate.centers[0], certificate.centers[3]
    u_bounds, j_bounds = certificate.limits[0], certificate.limits[3]

    def centered_reading(column, degree, alias_error):
        values = [w * obs[column] for w, (_, obs) in zip(weights, grid)]
        discrete = sum(w * obs[column] for w, (_, _, obs) in zip(atom_weights, atoms))
        return discrete + certificate.Fourier(values, degree, alias_error)

    # The probability polynomial has degree three. Its certified approximation
    # error is uniform and is integrated against the nonnegative count likelihood.
    up = centered_reading(0, BOUND + 3, 0) + mass * arb(0, certificate.errors[0])
    width = certificate.width
    cutoff = certificate.grid // 2
    strip_bound = (certificate.maximum + abs(j_mid)) * width.cosh()**BOUND
    alias_error = 4 * strip_bound * (-width * cutoff).exp() / (1 - (-width).exp())
    signed_cp = centered_reading(3, cutoff, alias_error)
    low_up = up + (u_mid - u_bounds[0]) * mass
    high_up = (u_bounds[1] - u_mid) * mass - up
    low_cp = signed_cp + (j_mid - j_bounds[0]) * mass
    high_cp = (j_bounds[1] - j_mid) * mass - signed_cp
    separator = low_cp + certificate.slope * high_up
    return tuple(map(integer_upper, (low_up, high_up, low_cp, high_cp, separator)))


def reduce_degree(rows):
    """Bound every score one exposure earlier by positivity and degree elevation."""
    degree = len(rows) - 1
    smaller = []
    for k, (left, right) in enumerate(zip(rows, rows[1:])):
        # Condition on the count in degree trials to recover the count in the first
        # degree-1 trials. For signed scores both interpolation coefficients are positive.
        smaller.append(tuple(
            ((degree - k) * a + (k + 1) * b + degree - 1) // degree
            for a, b in zip(left, right)
        ))
    return smaller


def exclude_shorter_rules():
    top = [base_scores(k) for k in range(BOUND + 1)]
    rows = top
    possible = []
    # Check all depths, including zero. Successful selection requires the
    # equally weighted sum of the two unnormalized separators to be positive.
    while rows:
        n = len(rows) - 1
        possible.extend((n, k, row) for k, row in enumerate(rows) if row[4] > 0)
        rows = reduce_degree(rows)
    assert possible
    print("possible arms with positive separator", [(n, k) for n, k, _ in possible])
    largest = [max(row[column] for _, _, row in possible) for column in range(4)]
    rows = top
    tested = 0
    while rows:
        for k, partner in enumerate(rows):
            tested += 1
            if any(partner[j] + largest[j] <= 0 for j in range(4)):
                continue
            for n, h, candidate in possible:
                assert any(partner[j] + candidate[j] <= 0 for j in range(4)), (
                    "unresolved pair", len(rows) - 1, k, n, h
                )
        rows = reduce_degree(rows)
    assert tested == (BOUND + 1) * (BOUND + 2) // 2
    print("all potential partner arms checked", tested)


def attaining_pair():
    k = 18
    lengths = (3021, 3022)
    values = []
    rates = []
    for n in lengths:
        f = lambda p: p**(n - k) * (1 - p)**k
        grid_weights = [f(p) for p, _ in certificate.data]
        direct = sum(prior * f(p) for prior, p, _ in certificate.atoms)
        rate = comb(n, k) * (direct + certificate.Fourier(grid_weights, n))
        assert rate > 0
        rates.append(rate)
        values.append(certificate.read(n - k, k, True))
    total = sum(rates)
    readings = [(rates[0] * a + rates[1] * b) / total for a, b in zip(*values)]
    for j, (value, (lower, upper)) in enumerate(zip(readings, certificate.limits)):
        assert lower < value < upper
        display = value.sqrt() if j < 3 else value
        print("reading", j, display.lower().str(18), display.upper().str(18))
    acceptance = total / 2
    print("acceptance", acceptance.lower().str(18), acceptance.upper().str(18))


if __name__ == "__main__":
    attaining_pair()
    exclude_shorter_rules()
