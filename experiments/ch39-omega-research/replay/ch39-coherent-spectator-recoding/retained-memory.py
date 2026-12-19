"""Certify each forced coarse decoder's trace-preserving defect in the Bell frame."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy

from sympy import Matrix, Rational


def main():
    directory = Path(__file__).resolve().parent.parent / "ch39-four-label-serial"
    pinned_inputs = {
        "replay.py": "2f718490ad3c17e6d2de121d50969e2f5a37fa9d1e62646711d144b607363b3a",
        "certificate.json": "aff9a43f4fd2d807515f7b560d6099b79b1b79a39023425479ca72d4ec1f334a",
    }
    for filename, digest in pinned_inputs.items():
        assert sha256((directory / filename).read_bytes()).hexdigest() == digest
    serial = runpy.run_path(str(directory / "replay.py"))
    certificate = json.loads((directory / "certificate.json").read_bytes())
    rounded_basis = Matrix(serial["initial_basis"](
        certificate["cayley_skew_upper_integer_numerators"]).tolist()) / serial["U_SCALE"]
    labels = certificate["labels_by_shift_then_character"]
    scaling = [Rational(60, entry) for entry in serial["H"]]
    d = Rational(18, 10**21)
    # The true columns are orthonormal before permutation and scaling. Weyl's
    # inequality bounds the rounded least singular value by 10/11 - 2*d.
    assert min(map(abs, scaling)) == Rational(10, 11)
    assert max(map(abs, scaling)) == 2
    assert Rational(10, 11) - 2*d > Rational(9, 10)
    assert 2*d*(Rational(11, 10) + Rational(10, 9)) < 5*d
    partial_trace_error = 10*d
    intervals = {}
    for a, b in combinations(range(4), 2):
        remaining = [i for i, label in enumerate(labels) if label not in (a, b)]
        assert len(remaining) == 8
        # Vectorization is reference-first. Taking the adjoint transposes its
        # two coordinates, then H^{-1} scales the output coordinate.
        q0 = Matrix(16, 8, lambda row, col:
                    scaling[row % 4] * rounded_basis[4*(row % 4) + row//4, remaining[col]])
        projection = q0 * (q0.T * q0).inv() * q0.T
        marginal_defect = sum(projection[i, i] for i in range(4)) / 2 - 1
        scale = 10**5
        lower = Rational(int((scale * (marginal_defect - partial_trace_error)).floor()), scale)
        upper = Rational(int((scale * (marginal_defect + partial_trace_error)).ceiling()), scale)
        assert lower > 0 or upper < 0, (a, b, lower, upper)
        intervals[f"{a},{b}"] = [str(lower), str(upper)]
    report = json.dumps({
        "marginal_diagonal_input": "singlet",
        "quantity": "half the trace of the forced decoder projection on singlet input minus one",
        "strict_rational_intervals": intervals,
        "rounded_partial_trace_error_below": str(partial_trace_error),
    }, indent=2, sort_keys=True) + "\n"
    assert sha256(report.encode()).hexdigest() == "199303c29d1044836193d020b0fc6875f3086f4f12eb2c13ec654d9781ff570f"
    print("Exact retained-memory and fixed encoder grouping certificate verified.")


if __name__ == "__main__":
    main()
