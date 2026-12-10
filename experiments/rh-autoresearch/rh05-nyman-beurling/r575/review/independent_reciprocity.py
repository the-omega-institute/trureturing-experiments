"""Independent complete-source checks for integer reciprocity and joint cusps.

No producer code is imported. Rational values use the exact residue-sine
identity; weighted integrals use separate Bernoulli-cell antiderivatives
and explicit complete-frequency and infinite-integration-tail bounds.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from math import floor, ceil
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
COUNTS = Counter()
B = arb.pi() ** 2 / 36
C = (2 * arb.pi()).log() - arb.const_euler() - 1


def ck(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def outer(x):
    return [x.lower().str(60), x.upper().str(60)]


@cache
def phi(x):
    """Full rational Phi, obtained by pairing congruence-class zeta sums."""
    x = Q(x) % 1
    p, q = x.numerator, x.denominator
    out = arb(1) / (36 * q * q)
    for r in range(1, q):
        z = Q(p * r, q) % 1
        b = z * z - z + Q(1, 6)
        out += ball(b) / (2 * q * q * (arb.pi() * r / q).sin() ** 2)
    return arb.pi() ** 2 * out


def remainder(t):
    t = Q(t)
    return phi(t) - B - ball(t) * ball(t).log() - C * ball(t)


def integrals(v, kmax=48, endpoint=48):
    """Both full integrals I3,I4, using independent exact cell integration.

    A primitive of B2({nv})/n^2 is B3({nv})/(3n^3), bounded by
    1/(24n^3). Integration by parts gives a full weighted-tail bound
    1/(12n^3 V^k). Thus n>K costs 1/(24 K^2 V^k), and v>X
    with n<=K costs 5/(48 X^k), since zeta(3)<5/4.
    """
    v = Q(v)
    endpoint = Q(endpoint)
    out3, out4 = arb(0), arb(0)
    cells = 0
    for n in range(1, kmax + 1):
        for j in range(floor(n * v), ceil(n * endpoint)):
            lo = max(v, Q(j, n))
            hi = min(endpoint, Q(j + 1, n))
            if lo >= hi:
                continue
            il, ih = 1 / lo, 1 / hi
            aa, bb = Q(2 * j + 1, n), Q(6 * j * j + 6 * j + 1, 6 * n * n)
            out3 += ball(hi / lo).log() + ball(aa * (ih - il) - bb * (ih * ih - il * il) / 2)
            out4 += ball(il - ih + aa * (ih * ih - il * il) / 2 - bb * (ih ** 3 - il ** 3) / 3)
            cells += 1
    rad3 = Q(1, 24 * kmax * kmax) / v ** 3 + Q(5, 48) / endpoint ** 3
    rad4 = Q(1, 24 * kmax * kmax) / v ** 4 + Q(5, 48) / endpoint ** 4
    out3 += arb(0, ball(rad3).upper())
    out4 += arb(0, ball(rad4).upper())
    ck(rad3 > 0 and rad4 > 0, 'complete_positive_tail_bounds')
    return out3, out4, cells, (rad3, rad4)


def identity_controls():
    data = []
    cells = 0
    for t in (Q(1, 2), Q(2, 5), Q(1, 3), Q(3, 10), Q(1, 4), Q(5, 16)):
        i3, i4, count, radii = integrals(1 / t)
        rhs = -ball(t * t) / 2 + ball(t ** 3) * phi(1 / t) + 2 * ball(t) * i3 - 6 * i4
        lhs = remainder(t)
        ck((lhs - rhs).contains(0), 'complete_integer_reciprocity_enclosure')
        ck(abs(lhs + ball(t * t) / 2) < 4 * B * ball(t ** 3), 'cubic_complete_reciprocity_residual')
        cells += count
        data.append({'t': str(t), 'lhs_E': outer(lhs), 'rhs_E': outer(rhs),
                     'I3': outer(i3), 'I4': outer(i4), 'cell_count': count,
                     'tail_radii': list(map(str, radii))})
    return data, cells


def joint_controls():
    data = []
    # A fixed set of exact rational endpoints includes small gaps and unequal
    # scales, while the theorem itself follows from the written reciprocity.
    points = sorted({Q(a, d) for d in range(3, 26) for a in range(1, d // 2 + 1)})
    for t in points:
        for s in points:
            if s >= t:
                continue
            delta, h = t - s, t
            ratio = h * h / delta
            logplus = ball(ratio).log() if ratio > 1 else arb(0)
            radius = ball(delta * h) * (logplus + ball(Q(5, 2)) + 8 * B * ball(h))
            lhs = abs(remainder(t) - remainder(s))
            ck(lhs < radius, 'complete_joint_remainder_modulus')
            phase_gap = delta / (s * t)
            if phase_gap <= 1:
                phase_rad = ball(phase_gap) * (-ball(phase_gap).log() + ball(Q(3, 2)))
                ck(abs(phi(1 / s) - phi(1 / t)) < phase_rad, 'reciprocal_complete_phase_modulus')
            else:
                ck(abs(phi(1 / s) - phi(1 / t)) < 2 * B, 'reciprocal_phase_bounded_branch')
            if len(data) < 8:
                data.append({'s': str(s), 't': str(t), 'actual': outer(lhs),
                             'bound': outer(radius), 'phase_gap': str(phase_gap)})
    return data


def dense_cusp_controls():
    """Finite controls for a proven dense-cusp obstruction, not enumeration."""
    data = []
    r = Q(1, 3)
    last = None
    for m in (8, 16, 32, 64, 128, 256):
        eps = Q(1, 3 * m)
        # The symmetric second difference cancels all differentiable drift.
        ratio = (remainder(r + eps) + remainder(r - eps) - 2 * remainder(r)) / ball(eps)
        ck(ratio < 0, 'complete_rational_remainder_negative_cusp')
        if last is not None:
            ck(ratio < last, 'growing_symmetric_remainder_secants')
        last = ratio
        data.append({'center': str(r), 'epsilon': str(eps), 'symmetric_secant': outer(ratio)})
    return data


def main():
    ck(2 * B < ball(Q(3, 2)), 'global_source_bound_fits_modulus_constant')
    ids, cells = identity_controls()
    result = {
        'status': 'supporting_checks_passed_not_Lean_verified',
        'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'assertion_counts': dict(COUNTS),
        'independent_reciprocity': ids,
        'integration_cells': cells,
        'joint_modulus': joint_controls(),
        'dense_cusp_obstruction': dense_cusp_controls(),
        'statements': {
            'reciprocity': 'E(t)=-t^2/2+t^3*Phi(1/t)+2*t*I3(t)-6*I4(t)',
            'I_k': 'integral_(1/t)^infinity Phi(v)/v^k dv',
            'E': 'Phi(t)-Phi(0)-t*log(t)-(log(2*pi)-gamma-1)*t',
            'joint_bound': '|E(t)-E(s)| <= (t-s)*H*(log_+(H^2/(t-s))+5/2+8*(pi^2/36)*H), 0<s<t<=H',
            'non_Lipschitz': 'At every positive rational a/d, subtracting the C1 cusp-at-zero main term preserves the local -|epsilon|*log(1/|epsilon|)/d cusp of Phi; E is not Lipschitz on any open interval.',
        },
        'scope': 'No original fixed-T0 root exclusion, no universal theorem by finite enumeration, no producer code read.'
    }
    result['assertion_counts'] = dict(COUNTS)
    result['assertions_total'] = sum(COUNTS.values())
    (HERE / 'independent_reciprocity.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'assertions': result['assertions_total'], 'counts': dict(COUNTS), 'integration_cells': cells}))


if __name__ == '__main__':
    main()
