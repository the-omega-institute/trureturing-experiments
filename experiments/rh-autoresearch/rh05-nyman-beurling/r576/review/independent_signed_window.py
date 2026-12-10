"""Directed controls for the conditioned rational-cusp crossing window.

The input rational cusp supplier is assumed. Toy cusp fixtures test the
supplier-only inference, never the existence of original autocorrelation roots.
"""
from __future__ import annotations
import hashlib
import json
import itertools
import math
from fractions import Fraction
from pathlib import Path
from flint import arb, ctx

ctx.prec = 256
checks = 0
families: dict[str, int] = {}


def check(p: bool, family: str) -> None:
    global checks
    if not p:
        raise AssertionError((family, checks))
    checks += 1
    families[family] = families.get(family, 0) + 1


def A(x: int | Fraction) -> arb:
    z = Fraction(x)
    return arb(z.numerator) / z.denominator


C = (2 * arb.pi()).log() - arb.const_euler() - 1
E = arb(1).exp()
check(C > 0 and C < A(Fraction(1, 3)), "constants")
check(arb(4).log() > C + 1, "constants")
check(30 * arb(-31).exp() < A(Fraction(1, 10**11)), "constants")

# Fixed-total comparison, including s beyond the pointwise maximum of g.
for den in range(2, 151):
    tau = Fraction(1, den)
    for num in range(1, 51):
        t = tau * Fraction(num, 100)
        s = tau - t
        gt = A(t) * (-A(t).log() - C)
        gs = A(s) * (-A(s).log() - C)
        if t == s:
            check((gt - gs).contains(0), "fixed_total")
        else:
            check(gt < gs, "fixed_total")
        deriv = -(A(t * s)).log() - 2 * (C + 1)
        check(deriv > 0, "fixed_total")

# Direct entropy and bootstrap controls at both ordinary and cusp scales.
for q in (1, 2, 3, 5, 11, 31, 64):
    for extra in (0, 1, 7, 31, 101):
        b = arb(30 * q + 2 + extra)
        eps = 30 * q * (1 - b).exp()
        lower = (-b - 1 + eps).exp()
        upper_t = (-b + eps).exp()
        check(eps > 0 and eps < 1, "bootstrap")
        check(30 * q * (-b / 2).exp() < 1, "bootstrap")
        check(b - C - eps > 0, "bootstrap")
        for n in range(1, 129):
            t = A(Fraction(n, 256))
            value = t * (t.log() + b) - 30 * q * t * t
            check(value > -lower, "ordinary_scale_entropy")
        for xn in range(1, 193):
            x = A(Fraction(xn, 64))
            t = (-b).exp() * x
            value = t * (t.log() + b) - 30 * q * t * t
            check(value > -lower, "cusp_scale_entropy")
            if value < 0:
                check(t < (1 - b).exp(), "cusp_bootstrap")
                check(t < upper_t, "cusp_bootstrap")
        # The exact entropy minimizer, before the retained quadratic debit.
        t0 = (-b - 1).exp()
        check((t0 * (t0.log() + b) + (-b - 1).exp()).contains(0), "entropy_equality")
        # Factor out e^-b and use expm1 to resolve e^-2b corrections.
        check(arb(-1).exp() * eps.expm1() > 30*q*(-b-2).exp(),
              "quadratic_allowance")

# Exact-zero-remainder toy cusp crossing fixtures. Choose the allowed extremal
# smooth slope S'=Y-14, so the effective left coefficient is exactly b.
# Work in normalized coordinates t=e^-b*x, s=e^-b*v to avoid underflow.
fixtures = []
for q in (1, 2, 7, 31):
    for extra in (0, 7, 101):
        b_int = 30 * q + 2 + extra
        b = arb(b_int)
        eps = 30 * q * (1 - b).exp()
        scale = (-b).exp()
        K = 2 * (b - C)
        for x in (Fraction(1, 64), Fraction(1, 8), Fraction(1, 4),
                  Fraction(367879, 1000000), Fraction(1, 2),
                  Fraction(3, 4), Fraction(31, 32)):
            d = -A(x) * A(x).log()
            lo, hi = Fraction(0), x
            # Strict signs identify the unique right root of v*(K-log(v))=d.
            for _ in range(190):
                mid = (lo + hi) / 2
                val = A(mid) * (K - A(mid).log()) - d
                if val < 0:
                    lo = mid
                elif val > 0:
                    hi = mid
                else:
                    raise ArithmeticError("insufficient directed precision")
            check(A(lo) * (K - A(lo).log()) < d, "toy_bracket")
            check(A(hi) * (K - A(hi).log()) > d, "toy_bracket")
            # Include the exact rational endpoints robustly with a ball union.
            v = A(lo).union(A(hi))
            t, s = scale * A(x), scale * v
            Dq3 = -scale * d
            a0 = b + 14 * q - C
            check(Dq3 < 0, "toy_signed_window")
            check(t > s and t + s < A(Fraction(1, 2)), "toy_geometry")
            check((Dq3 - t * (a0 + t.log() + C) + 14*q*t).contains(0), "toy_left_tube")
            # Right expression has the corresponding exact smooth shift -14.
            right = Dq3 + s * (a0 - s.log() - C)
            check((right - 14*q*s).contains(0), "toy_right_tube")
            check(Dq3 > -(-b - 1 + eps).exp(), "toy_signed_window")
            check(t < (-b + eps).exp(), "toy_sharp_distance")
            right_bound = (-b - 1 + eps).exp() / (2 * (b - C - eps))
            check(s < right_bound, "toy_sharp_distance")
            gap_bound = (-b + eps).exp() * (1 + 1 / (2 * E * (b - C - eps)))
            check(t + s < gap_bound, "toy_sharp_distance")
            if x == Fraction(367879, 1000000):
                ratio = d * E
                check(ratio > A(Fraction(99999999999, 10**11)) and ratio < 1,
                      "toy_sharp_entropy")
            fixtures.append({"q": q, "b": b_int, "x": str(x),
                             "v_bracket": [str(lo), str(hi)],
                             "normalized_residual": str(-d)})


# Independent exact reconstruction of interior rational tail denominators.
for length in range(1, 6):
    for word in itertools.product((1, 2, 3), repeat=length):
        pprev, pcur, qprev, qcur = 1, 0, 0, 1
        for digit in word:
            pprev, pcur = pcur, digit*pcur+pprev
            qprev, qcur = qcur, digit*qcur+qprev
        qsep = 2*qcur+qprev
        for d in range(2, 14):
            for a in range(1, d):
                if math.gcd(a, d) != 1:
                    continue
                x = Fraction(a, d)
                for digit in reversed(word):
                    x = 1 / (digit+x)
                denominator = d*qcur+a*qprev
                numerator = d*pcur+a*pprev
                check(x == Fraction(numerator, denominator), "interior_tail")
                check(math.gcd(numerator, denominator) == 1, "interior_tail")
                check(x.denominator == denominator, "interior_tail")
                check(denominator >= qsep, "interior_denominator_floor")
        check(Fraction(2*pcur+pprev, 2*qcur+qprev).denominator == qsep,
              "interior_floor_attained")

# Moderate-denominator debit controls; Y is chosen at and above the branch edge.
for q in (1, 2, 7, 31, 100, 10000):
    for margin in (0, 1, 7, 100):
        Y = arb(q).log()+48+margin
        B = q*(Y-arb(q).log()-16)+C
        eps = 30*q*(1-B).exp()
        check(B >= 30*q+2, "moderate_branch")
        derivative = Y-arb(q).log()-17
        check((derivative-(31+margin)).contains(0) and derivative > 30,
              "moderate_derivative")
        check(eps < A(Fraction(1,1000)), "moderate_debit")
        check(B-C-eps > 30, "moderate_debit")
        debit = eps+(1+1/(2*E*(B-C-eps))).log()
        check(debit < A(Fraction(1,100)), "moderate_debit")


# Geometry obstruction: an arbitrary narrow interval need not contain any
# crossing rational with q²Delta<=1/2. This is not original root data.
for m in range(2, 32):
    for multiplier in (1000, 10**6, 10**12):
        delta = Fraction(1, multiplier*m*m)
        center = Fraction(1,m)
        y, z = center-3*delta, center-2*delta
        qfloor = 1/(3*m*delta)
        check(z-y == delta and 0<y<z<center, "geometry_obstruction")
        check(qfloor*qfloor*delta == Fraction(multiplier,9), "geometry_obstruction")
        check(qfloor*qfloor*delta > Fraction(1,2), "geometry_obstruction")
        inside = (y+z)/2
        check(inside.denominator>qfloor, "geometry_obstruction_fixture")
        check(inside.denominator**2*delta>Fraction(multiplier,9),
              "geometry_obstruction_fixture")

# Added data cross-check after the independent theorem audit: reconstruct
# original convergents directly from r560 digits and r573's saved extension.
# No r576 producer source or result is consumed.
base = Path(__file__).resolve().parents[2]
input_paths = [base/'r560/finite_wilton.json', base/'r573/original_root.json',
               base/'r558/joint_supplier.json']
data560, data573, data558 = [json.loads(p.read_text()) for p in input_paths]
old_digits = data560['original_band']['digits']
extra_digits = data573['common_cf_after_stage2765']
check(len(old_digits)==2765, "original_acquisition")
check(extra_digits==[34,17,2,7,1,3,3,1,16,2,1,1,1,276], "original_acquisition")
check(data560['original_band']['input_sha256']['r519/input.json']==data573['input_sha256'],
      "original_acquisition")
check(data573['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
      "original_acquisition")
digits=old_digits+extra_digits
check(len(digits)==2779==data573['common_cf_length'], "original_acquisition")
qp, qc=0,1
for digit in digits:
    check(isinstance(digit,int) and digit>0, "original_digits")
    qp,qc=qc,digit*qc+qp
qsep=2*qc+qp
check(qc>qp>0 and qsep>2*qc, "original_acquisition")
ctx.prec=14000
Cwide=(2*arb.pi()).log()-arb.const_euler()-1
Y=arb(data558['physical']['fresh_Y_ball_absolute_precision_retained'])
check(Y>arb('4.57975145938046174225e2631'), "original_acquisition")
B0=arb(qsep)*(Y-arb(qsep).log()-16)+Cwide
check(B0>arb('1.1437366808447520951894984168241328325e4064'),
      "original_acquisition")
check(B0<arb('1.1437366808447520951894984168241328327e4064'),
      "original_acquisition")
check(B0>32*arb(qsep)+Cwide, "original_acquisition")
acquisition={
    'kind':'data_cross_check_added_after_blind_theorem_audit',
    'input_sha256':{str(p.relative_to(base)):hashlib.sha256(p.read_bytes()).hexdigest()
                    for p in input_paths},
    'common_digits':len(digits),
    'qJ':str(qc), 'qJprev':str(qp), 'qsep':str(qsep),
    'log10_qJ':str(arb(qc).log()/arb(10).log()),
    'log10_qsep':str(arb(qsep).log()/arb(10).log()),
    'B0':B0.str(65),
    'B0_normalized_1e4064':(B0/arb('1e4064')).str(65),
    'original_center_acquired':False,
    'original_small_crossing_geometry_acquired':False,
}
ctx.prec=256

out = {
    "kind": "independent_directed_supporting_checks",
    "prec_bits": ctx.prec,
    "original_data_acquisition": acquisition,
    "acquisition_prec_bits": 14000,
    "geometry_obstruction": "For delta=1/(K m²), m>=2,K>=1000, every interior reduced p/q of (1/m-3delta,1/m-2delta) has q²delta>K/9>1/2.",
    "assertions": checks,
    "families": families,
    "toy_fixtures": len(fixtures),
    "C": str(C),
    "conclusion": "Proposed conditioned crossing window valid; sharper t, s and gap bounds supported.",
    "formal_status": "not Lean-compiled",
    "inherited_cusp_supplier": "assumed, not certified by these finite tests",
    "original_crossing_center": "not acquired",
    "original_root_exclusion": False,
    "toy_scope": "Exact-zero-remainder cusp suppliers with extremal allowed smooth slope; not the original autocorrelation.",
    "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "fixtures": fixtures,
}
Path(__file__).with_suffix(".json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps({k: out[k] for k in ("assertions", "families", "toy_fixtures", "conclusion")}, indent=2))
