#!/usr/bin/env python3
"""Exact two-qubit replay of conditional fixed-charge phase moments (stdlib only)."""
from dataclasses import dataclass
from fractions import Fraction as F
import json
from math import comb


@dataclass(frozen=True)
class Q:
    re: F = F(0)
    im: F = F(0)

    def __post_init__(self):
        object.__setattr__(self, "re", F(self.re))
        object.__setattr__(self, "im", F(self.im))

    def __add__(self, other):
        other = q(other)
        return Q(self.re + other.re, self.im + other.im)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.re, -self.im)

    def __sub__(self, other):
        return self + -q(other)

    def __mul__(self, other):
        other = q(other)
        return Q(self.re * other.re - self.im * other.im,
                 self.re * other.im + self.im * other.re)

    __rmul__ = __mul__

    def conj(self):
        return Q(self.re, -self.im)

    def norm_sq(self):
        return self.re**2 + self.im**2


def q(x):
    return x if isinstance(x, Q) else Q(x)


def matrix(rows):
    return [[q(x) for x in row] for row in rows]


def add(a, b):
    return [[x + y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def scale(t, a):
    return [[q(t) * x for x in row] for row in a]


def mul(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b))), Q())
             for j in range(len(b[0]))] for i in range(len(a))]


def kron(a, b):
    return [[x * y for x in ar for y in br] for ar in a for br in b]


def trace(a):
    return sum((a[i][i] for i in range(len(a))), Q())


def adjoint(a):
    return [[x.conj() for x in row] for row in zip(*a)]


def expect(rho, a):
    value = trace(mul(rho, a))
    assert value.im == 0
    return value.re


def covariance(rho, a, b):
    # Symmetrize before taking expectation: AB need not be Hermitian.
    return expect(rho, scale(F(1, 2), add(mul(a, b), mul(b, a)))) - expect(rho, a) * expect(rho, b)


def state(p, c):
    assert 0 <= p <= 1 and c.norm_sq() <= p * (1 - p)
    return matrix([[0, 0, 0, 0], [0, p, c.conj(), 0],
                   [0, c, 1 - p, 0], [0, 0, 0, 0]])


I = matrix([[1, 0], [0, 1]])
X = matrix([[0, 1], [1, 0]])
Y = matrix([[0, Q(0, -1)], [Q(0, 1), 0]])
Z = matrix([[1, 0], [0, -1]])
I4 = kron(I, I)
P = matrix([[0, 0, 0, 0], [0, 1, 0, 0],
            [0, 0, 1, 0], [0, 0, 0, 0]])
ZERO = scale(0, I4)


def additive(a, b):
    return add(kron(a, I), kron(I, b))


def check(p, c, af, bf, ag, bg):
    for a in (af, bf, ag, bg):
        assert adjoint(a) == a
    rho, dephased = state(p, c), state(p, Q())
    assert adjoint(rho) == rho and trace(rho) == Q(1)
    assert mul(additive(Z, Z), rho) == ZERO
    kf, kg = additive(af, bf), additive(ag, bg)
    means = [expect(rho, k) for k in (kf, kg)]
    assert means == [expect(dephased, k) for k in (kf, kg)]
    assert covariance(rho, kf, kg) == (covariance(rho, add(kf, kg), add(kf, kg))
           - covariance(rho, kf, kf) - covariance(rho, kg, kg)) / 2
    delta = covariance(rho, kf, kg) - covariance(dephased, kf, kg)
    formula = 2 * (c * (af[0][1] * bg[1][0] + ag[0][1] * bf[1][0])).re
    assert delta == formula
    variance_delta = covariance(rho, kf, kf) - covariance(dephased, kf, kf)
    assert variance_delta == 4 * (c * af[0][1] * bf[1][0]).re
    return {"means": list(map(str, means)), "connected_covariance_contrast": str(delta),
            "variance_contrast_f": str(variance_delta)}


def outgoing_transfer(u):
    """Normalized leading strain for the separately conserved TT profile, c_light=1.

    This coefficient assignment assumes the linear detector/source calibration.
    It does not construct a matter interaction or a finite-radius solution.
    """
    if abs(u) >= 1:
        return F(0)
    mass = sum((F(2 * (-1)**k * comb(8, k), 2*k + 1) for k in range(9)), F(0))
    third = sum(((-1)**k * comb(8, k) * (2*k) * (2*k-1) * (2*k-2)
                 * u**(2*k-3) for k in range(2, 9)), F(0))
    return -mass**3 * third


def main():
    phases = [Q(F(1, 2)), Q(F(-1, 2)), Q(0, F(1, 2)), Q(0, F(-1, 2))]
    scans = {}
    for label, b in (("XX", X), ("XY", Y)):
        k = additive(X, b)
        baseline = covariance(state(F(1, 2), Q()), k, k)
        values = [covariance(state(F(1, 2), c), k, k) for c in phases]
        reversed_k = additive(X, scale(-1, b))
        reversed_values = [covariance(state(F(1, 2), c), reversed_k, reversed_k) for c in phases]
        assert baseline == 2
        assert values == ([4, 0, 2, 2] if label == "XX" else [2, 2, 0, 4])
        assert reversed_values == ([0, 4, 2, 2] if label == "XX" else [2, 2, 4, 0])
        for c in phases:
            check(F(1, 2), c, X, b, X, b)
        scans[label] = {"variances": list(map(str, values)), "baseline": str(baseline),
                        "actuator_gain_reversed": list(map(str, reversed_values))}

    af = matrix([[1, Q(2, 1)], [Q(2, -1), -1]])
    bf = matrix([[2, Q(-1, 2)], [Q(-1, -2), 3]])
    ag = matrix([[-2, Q(1, -3)], [Q(1, 3), 4]])
    bg = matrix([[1, Q(2, -1)], [Q(2, 1), -3]])
    fixture = check(F(2, 5), Q(F(1, 5), F(1, 10)), af, bf, ag, bg)
    assert fixture == {"means": ["11/5", "1"],
                       "connected_covariance_contrast": "-13/5", "variance_contrast_f": "2"}
    # Zero actuator transfer removes both cross terms, even at nonzero coherence.
    zero_transfer = check(F(2, 5), Q(F(1, 5), F(1, 10)), af, scale(0, bf), ag, scale(0, bg))
    assert zero_transfer["connected_covariance_contrast"] == "0"
    assert zero_transfer["variance_contrast_f"] == "0"

    # Full spectral effects, compressed to the sector, retain the full second moment.
    k = additive(X, X)
    plus, minus = scale(F(1, 2), add(I, X)), scale(F(1, 2), add(I, scale(-1, X)))
    ep, em = kron(plus, plus), kron(minus, minus)
    e0 = add(I4, scale(-1, add(ep, em)))
    compress = lambda a: mul(mul(P, a), P)
    assert add(add(compress(ep), compress(em)), compress(e0)) == P
    assert add(scale(2, compress(ep)), scale(-2, compress(em))) == compress(k) == ZERO
    full_second = compress(mul(k, k))
    assert add(scale(4, compress(ep)), scale(4, compress(em))) == full_second
    assert full_second != mul(compress(k), compress(k))
    for c, probabilities in ((phases[0], [F(1, 2), 0, F(1, 2)]),
                              (Q(), [F(1, 4), F(1, 2), F(1, 4)])):
        assert [expect(state(F(1, 2), c), compress(e)) for e in (ep, e0, em)] == probabilities
    # P E_m P are positive: each is a compressed projector F, hence (FP)^* FP.
    for effect in (ep, em, e0):
        assert adjoint(effect) == effect and mul(effect, effect) == effect
        assert compress(effect) == mul(adjoint(mul(effect, P)), mul(effect, P))

    # Joint exchange stays within the same total-charge sector and changes the mean.
    exchange = matrix([[0, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 0]])
    charge = additive(Z, Z)
    assert mul(exchange, charge) == mul(charge, exchange)
    assert compress(exchange) == exchange
    rho, dephased = state(F(2, 5), Q(F(1, 5), F(1, 10))), state(F(2, 5), Q())
    exchange_gap = expect(rho, exchange) - expect(dephased, exchange)
    assert exchange_gap == F(2, 5)
    # Nonzero coherence gives a negative 2x2 principal minor of the partial transpose.
    c = Q(F(1, 5), F(1, 10))
    partial_transpose = [[rho[2*i+l][2*k+j] for k in range(2) for l in range(2)]
                         for i in range(2) for j in range(2)]
    assert partial_transpose[0][0] == partial_transpose[3][3] == Q()
    determinant = (partial_transpose[0][0] * partial_transpose[3][3]
                   - partial_transpose[0][3] * partial_transpose[3][0])
    assert determinant.im == 0
    ppt_minor = determinant.re
    assert ppt_minor == -c.norm_sq()
    assert ppt_minor == -F(1, 20)
    aligned = matrix([[0, c.conj()], [c, 0]])
    aligned_k = additive(aligned, X)
    aligned_gap = covariance(rho, aligned_k, aligned_k) - covariance(dephased, aligned_k, aligned_k)
    assert aligned_gap == 4 * c.norm_sq() == F(1, 5)

    # Conditional pulse coefficient is exactly zero before the compact profile arrives.
    # No matter coupling is inferred from this coefficient assignment.
    tf, tg = outgoing_transfer(F(1, 8)), outgoing_transfer(F(1, 4))
    assert tf != 0 and tg != 0
    transferred = check(F(2, 5), c, scale(tf, af), scale(tf, bf), scale(tg, ag), scale(tg, bg))
    assert F(transferred["connected_covariance_contrast"]) == -F(13, 5) * tf * tg
    assert F(transferred["variance_contrast_f"]) == 2 * tf**2
    assert outgoing_transfer(F(-9, 8)) == 0
    gains_before_arrival = (outgoing_transfer(F(-9, 8)),) * 4
    early = check(F(2, 5), c, scale(gains_before_arrival[0], af),
                  scale(gains_before_arrival[1], bf), scale(gains_before_arrival[2], ag),
                  scale(gains_before_arrival[3], bg))
    assert early["means"] == ["0", "0"]
    print(json.dumps({"phase_order": ["0", "pi", "+pi/2", "-pi/2"], "scans": scans,
                      "unequal_population_complex_distinct_smearing": fixture,
                      "zero_transfer": zero_transfer, "pre_arrival": early,
                      "conditional_TT_profile": {"nonzero_transfer_f": str(tf),
                                                 "nonzero_transfer_g": str(tg),
                                                 "covariance_scaling": "tf*tg",
                                                 "variance_scaling": "tf^2"},
                      "same_charge_joint_exchange_mean_gap": str(exchange_gap),
                      "partial_transpose_principal_minor": str(ppt_minor),
                      "phase_aligned_variance_contrast": str(aligned_gap),
                      "full_vs_compressed_second_moment": "distinct",
                      "compressed_spectral_POVM": "exactly checked"}, indent=2))


if __name__ == "__main__":
    main()
