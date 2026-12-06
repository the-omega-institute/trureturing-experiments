"""Check exact error gains against the six conditional CDFs with SymPy 1.14."""

from sympy import Matrix, Rational, simplify, sqrt

HALF = Rational(1, 2)
BREAK = sqrt(3) / 2


def conditional_rows(t, *, left=False):
    """Return both CDF coefficient rows on the five free class weights.

    The sixth class supplies the remaining probability. At t=1 both CDFs
    equal one, so that their coefficients on differences of laws vanish.
    """
    if t == 1 and not left:
        return [0] * 5, [0] * 5
    jump = int(bool(t > HALF or (t == HALF and not left)))
    cap = min(t / BREAK, 1)
    mixed = (min(t, HALF) + t) * Rational(2, 3)
    return [t, cap, 1, mixed, jump], [0, jump * cap, 0, mixed, jump]


def gains(measurements, targets):
    coefficients = (targets * measurements.inv()).applyfunc(simplify)
    return [simplify(sum(abs(x) for x in row)) for row in coefficients.tolist()]


def check_design(nodes, expected):
    observations = Matrix([conditional_rows(t, left=left)[0] for t, left in nodes])
    targets = Matrix([conditional_rows(t, left=left)[1] for t, left in
                      [(HALF, True), (HALF, False), (BREAK, False), (1, True)]])
    values = gains(observations, targets)
    if simplify(max(values) - expected) != 0:
        raise AssertionError(values)
    return values


if __name__ == "__main__":
    root = sqrt(3)
    endpoints = [(0, False), (HALF, True), (HALF, False), (BREAK, False), (1, True)]
    result = check_design(endpoints, 12 + 4 * root)
    expected_rows = [6 + 2 * root, 8 + 2 * root, 8 + 6 * root, 12 + 4 * root]
    if any(simplify(x - y) != 0 for x, y in zip(result, expected_rows, strict=True)):
        raise AssertionError(result)
    design = [0, Rational(1, 4), HALF, Rational(3, 4), Rational(15, 16)]
    rational_design = check_design([(t, False) for t in design], (180 + 140 * root) / 11)
    print("Limiting endpoint design:", max(result))
    print("Rational five-threshold design:", max(rational_design))
