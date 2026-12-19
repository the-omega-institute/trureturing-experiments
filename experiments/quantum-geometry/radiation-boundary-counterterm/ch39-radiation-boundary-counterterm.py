"""Terminal correction for two real-energy reference lines of a Wick Jacobi matrix."""

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve


def zero_energy_references(diagonal, upper):
    # The reference columns satisfy the homogeneous equation for k>=1.
    # They may have a residual at k=0, which is finite support.
    references = np.zeros((len(diagonal), 2))
    references[:2] = np.eye(2)
    for k in range(1, len(diagonal) - 1):
        references[k + 1] = (
            -diagonal[k] * references[k] - upper[k - 1] * references[k - 1]
        ) / upper[k]
    return references


def corrected_resolvent(cutoff, diagonal, upper, references, choice=None):
    finite_diagonal = diagonal[:cutoff + 1].copy()
    correction = 0.0
    if choice is not None:
        # At a singular terminal projection choose a nearby line with
        # nonzero value. This includes the exact zero at K=1 for choice 0.
        target = references[:, choice]
        auxiliary = references[:, 1 - choice]
        coefficient = 0.0
        if abs(target[cutoff]) < 1e-12 * abs(auxiliary[cutoff]):
            coefficient = 1e-9
        value = target[cutoff] + coefficient * auxiliary[cutoff]
        exterior = target[cutoff + 1] + coefficient * auxiliary[cutoff + 1]
        assert value != 0.0
        correction = upper[cutoff] * exterior / value
        finite_diagonal[-1] += correction
    matrix = diags(
        (upper[:cutoff], finite_diagonal - 1j, upper[:cutoff]), (-1, 0, 1),
        format="csc",
    )
    source = np.zeros(cutoff + 1)
    source[0] = 1.0
    return spsolve(matrix, source)[0], correction


def main():
    cutoffs = (1, 40, 41, 120, 121, 400, 401, 1200, 1201, 4000, 4001)
    # Odd parity of a†³a+a†a³+N, with N=a†a.
    n = 2 * np.arange(max(cutoffs) + 2, dtype=float) + 1
    diagonal = n
    upper = n[:-1] * np.sqrt((n[:-1] + 1) * (n[:-1] + 2))
    references = zero_energy_references(diagonal, upper)
    values = {}
    for cutoff in cutoffs:
        unmodified, _ = corrected_resolvent(cutoff, diagonal, upper, references)
        first, correction = corrected_resolvent(cutoff, diagonal, upper, references, 0)
        second, _ = corrected_resolvent(cutoff, diagonal, upper, references, 1)
        values[cutoff] = first, second
        print(f"K={cutoff:4d}: unmodified={unmodified:.8f}, "
              f"first={first:.8f}, second={second:.8f}, B0={correction:.3g}")
    before = np.array(values[4000])
    after = np.array(values[4001])
    assert np.max(np.abs(before - after)) < 1e-3
    assert abs(after[0] - after[1]) > 0.05
    print(f"last adjacent-cutoff change={np.max(np.abs(before - after)):.8g}")
    print(f"last distinct-line separation={abs(after[0] - after[1]):.8g}")


if __name__ == "__main__":
    main()
