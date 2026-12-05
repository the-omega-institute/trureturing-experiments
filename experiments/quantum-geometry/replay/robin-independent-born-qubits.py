"""Bound the error for independent direction qubits from two adjacent Robin cells.

The maximally mixed source makes each new direction uniform by spherical area
in the selected cell. Use python-flint 0.9.0 for all directed enclosures.
"""

from math import comb
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, ctx


replay = run_path(str(Path(__file__).with_name("robin-erasure-tomography.py")))
geometry = replay["geometry"]


def conditional_bloch_vector(address):
    area, moment = geometry["effect"](replay["vertices"](address))
    return tuple(component / area for component in moment)


def success_probability(copies, eigenvalues, cosine_squared):
    """Enclose the Helstrom probability via ten spin sectors and two weights per axis."""
    cosine = cosine_squared.sqrt()
    sine = (1 - cosine_squared).sqrt()
    kept_trace = arb(0)
    difference_norm = arb(0)

    for defect in range(10):
        degree = copies - 2 * defect
        multiplicity = comb(copies, defect)
        if defect:
            multiplicity -= comb(copies, defect - 1)

        # Highest and next highest weights of the degree-th symmetric power.
        signed_weights = []
        for sign, p in zip((1, -1), eigenvalues):
            first = multiplicity * p ** (copies - defect) * (1 - p) ** defect
            second = first * (1 - p) / p
            kept_trace += first + second
            signed_weights.extend((sign * first, sign * second))

        top = cosine**degree
        cross = arb(degree).sqrt() * sine * cosine ** (degree - 1)
        bottom = cosine ** (degree - 2) * (cosine_squared - (degree - 1) * sine**2)
        gram = ((1, 0, top, -cross), (0, 1, cross, bottom),
                (top, cross, 1, 0), (-cross, bottom, 0, 1))
        weighted_gram = acb_mat([[weight * entry for entry in row]
                                 for weight, row in zip(signed_weights, gram)])
        for root in weighted_gram.eig(algorithm="rump"):
            # The nonzero roots equal those of the Hermitian difference.
            assert root.imag.contains(0)
            difference_norm += abs(root.real)

    center = arb(1) / 2 + difference_norm / 4
    error = (2 - kept_trace) / 4
    assert 0 < error < arb("1.962e-13")
    return (center - error).union(center + error)


def chernoff_exponent(terms):
    """Minimize a positive sum of exponentials by bracketing its derivative."""
    coeffs = [(weight * b, (a / b).log()) for a, b, weight in terms]

    def evaluate(x, order):
        return sum(c * (x * slope).exp() * slope**order for c, slope in coeffs)

    lower, upper = arb(0), arb(1)
    assert evaluate(lower, 1) < 0 < evaluate(upper, 1)
    for _ in range(130):
        mid = (lower + upper) / 2
        slope = evaluate(mid, 1)
        if slope > 0:
            upper = mid
        else:
            assert slope < 0
            lower = mid
    return -evaluate(lower.union(upper), 0).log()


def certify():
    ctx.prec = 240
    a, b = map(conditional_bloch_vector, (323778, 323790))
    ra, rb = map(geometry["norm"], (a, b))
    alignment = geometry["dot"](a, b) / (ra * rb)
    eigenvalues = ((1 + ra) / 2, (1 + rb) / 2)
    probabilities = []
    for copies in (151423, 151424):
        probability = success_probability(copies, eigenvalues, (1 + alignment) / 2)
        probabilities.append(probability)
        print(f"Optimal success with {copies} independent preparations: {probability}")
    assert probabilities[0] < arb(2) / 3 < probabilities[1]

    quantum_terms = [((1 + i * ra) / 2, (1 + j * rb) / 2, (1 + i * j * alignment) / 2)
                     for i in (-1, 1) for j in (-1, 1)]
    quantum = chernoff_exponent(quantum_terms)
    assert arb("7.76333582383142e-7") < quantum < arb("7.76333582383144e-7")
    print("Optimal quantum error exponent per preparation:", quantum)

    normal = (-21, 32, 24)
    p, q = [(1 + geometry["dot"](normal, v) / geometry["norm"](normal)) / 2
            for v in (a, b)]
    measured = chernoff_exponent(((p, q, 1), (1 - p, 1 - q, 1)))
    ratio = quantum / measured
    assert arb("2.18141890") < ratio < arb("2.18141891")
    print("Ratio to the exponent from measuring the edge normal:", ratio)


if __name__ == "__main__":
    certify()
