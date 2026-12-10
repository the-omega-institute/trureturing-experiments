"""Independent exact and directed controls for the actual-center slope cone.

These are supporting computations for conditional written mathematics.  They
do not acquire an original root, its responsible rational center, its signed
regular coefficient, or the actual original center slope.
"""
from __future__ import annotations

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 512
HERE = Path(__file__).resolve().parent
REPOSITORY = Path(__file__).resolve().parents[5]
LANE = REPOSITORY / "experiments/rh-autoresearch/rh05-nyman-beurling"
ORIGINAL_SHA = "a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7"
COUNTS: dict[str, int] = {}


def check(value: bool, group: str) -> None:
    assert value, group
    COUNTS[group] = COUNTS.get(group, 0) + 1


def ball(value: Fraction | int) -> arb:
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def b2(value: Fraction) -> Fraction:
    value %= 1
    return value * value - value + Fraction(1, 6)


def literal_phi(value: Fraction) -> arb:
    """Entire rational source, pairing Hurwitz reflection residue classes."""
    value %= 1
    aa, bb = value.numerator, value.denominator
    pi = arb.pi()
    result = pi**2 / (36 * bb**2)
    for rr in range(1, (bb + 1) // 2):
        result += ball(b2(Fraction(aa * rr, bb))) * pi**2 / (
            bb**2 * (pi * rr / bb).sin()**2)
    if bb % 2 == 0:
        result += ball(b2(Fraction(aa, 2))) * pi**2 / (2 * bb**2)
    return result


original = LANE / "r519/input.json"
check(hashlib.sha256(original.read_bytes()).hexdigest() == ORIGINAL_SHA,
      "original_input_provenance")

# Independent algebra starts from the two zero expressions, rather than
# importing the producer's formulation or its test data.
s, t = sp.symbols("s t", positive=True)
d0, Js, Jt, Ps, Pt, p = sp.symbols("d0 Js Jt Ps Pt p", real=True)
d = t - s
Fs = d0 - s * sp.log(s) + Js - s**3 * Ps
Ft = d0 - t * sp.log(t) + Jt - t**3 * Pt
L = (t * sp.log(t) - s * sp.log(s)) / d
Z = s**2 + s*t + t**2
Dphi = s*t*(Ps - Pt)/d
cube_chord = Z*Pt - s**2/t*Dphi
check(sp.simplify(cube_chord - (t**3*Pt-s**3*Ps)/d) == 0,
      "symbolic_root_chord")
check(sp.simplify((Ft-Fs)/d - (-L+(Jt-Js)/d-cube_chord)) == 0,
      "symbolic_root_chord")
check(sp.simplify(t*Fs-s*Ft-d*(d0+s*t/d*sp.log(t/s)
      -(s*Jt-t*Js)/d-s*t/d*(s**2*Ps-t**2*Pt))) == 0,
      "symbolic_root_chord")
check(sp.simplify(L-(sp.log(t)+s/d*sp.log(t/s))) == 0,
      "symbolic_entropy")

# Matching the normalized complete rational cusp to either cylinder
# representation must remove alpha.  Both orientations are checked.
q, alpha, M, C, Tr, Kprime = sp.symbols(
    "q alpha M C Tr Kprime", real=True, nonzero=True)
for sigma in (-1, 1):
    Aprime = Tr + sigma*3*alpha*M/q
    cylinder_coefficient = sigma*q*Aprime + C - 3*alpha*M
    cusp_coefficient = sigma*q*Tr + C
    check(sp.expand(cylinder_coefficient-cusp_coefficient) == 0,
          "symbolic_slope_matching")
    cylinder_p = sigma*q*(Kprime-Aprime)-C+3*alpha*M
    check(sp.expand(cylinder_p-(sigma*q*(Kprime-Tr)-C)) == 0,
          "symbolic_slope_matching")

u = sp.symbols("u", positive=True)
omega = u*(550+521*sp.log(1/u))
integral_bound = u**2*(sp.Rational(1621, 4)
                      +sp.Rational(521, 2)*sp.log(1/u))
check(sp.simplify(sp.diff(integral_bound, u)-omega) == 0,
      "symbolic_integrated_modulus")
check(sp.limit(integral_bound, u, 0, dir="+") == 0,
      "symbolic_integrated_modulus")
check(sp.simplify(sp.diff(omega, u)-(29+521*sp.log(1/u))) == 0,
      "symbolic_integrated_modulus")

TT = Fraction(1, 2**16)
MM = arb.pi()**2/36
CC = (2*arb.pi()).log()-arb.const_euler()-1
check(0 < CC < ball(Fraction(1, 3)), "directed_universal_budget")
check(MM < ball(Fraction(7, 25)), "directed_universal_budget")
check(ball(Fraction(2, 3)) < arb(2).log() < ball(Fraction(7, 10)),
      "directed_universal_budget")
omega_T_upper = Fraction(550)+521*16*Fraction(7, 10)
omega_T_upper *= TT
full_budget_upper = omega_T_upper+3*Fraction(7, 25)*TT**2
check(full_budget_upper < Fraction(1, 10), "exact_universal_budget")
check(omega_T_upper < Fraction(99, 1000), "exact_universal_budget")
check(1/TT > Fraction(3, 2), "exact_universal_budget")
check(Fraction(9, 10)/TT > Fraction(3, 2), "exact_universal_budget")
check(16*Fraction(2, 3)-1-Fraction(1, 3) > 9,
      "exact_universal_budget")

# Stable entropy quotients include near-coincident endpoints.  The limit is
# log(t)+1, so replacing the quotient by log(t) loses an essential unit.
for scale in (1, 3, 17, 257):
    tr = TT / scale
    tb = ball(tr)
    for exponent in (1, 2, 4, 8, 16, 32, 64, 120):
        eps = Fraction(1, 2**exponent)
        sr = tr/(1+eps)
        sb = ball(sr)
        eb = ball(eps)
        direct = (tb*tb.log()-sb*sb.log())/ball(tr-sr)
        stable = tb.log()+eb.log1p()/eb
        check(direct.overlaps(stable), "directed_stable_entropy")
        check(tb.log() < stable < tb.log()+1,
              "directed_stable_entropy")
        check(1+sb.log() < stable < 1+tb.log(),
              "directed_stable_entropy")
        check(1-eb/2 < stable-tb.log() < 1,
              "directed_stable_entropy")

# Independently check the all-frequency rational source representation
# against a direct finite sum plus a rigorous absolute infinite-tail debit.
for den in range(1, 18):
    for num in range(den):
        x = Fraction(num, den)
        px = literal_phi(x)
        if x == 0:
            check(px.overlaps(MM), "literal_source_range")
        else:
            check(abs(px) < MM, "literal_source_range")
        check(px.overlaps(literal_phi(-x)), "literal_source_symmetry")
        partial = sum((b2(nn*x)/nn**2 for nn in range(1, 513)), Fraction())
        check(abs(px-ball(partial)) < ball(Fraction(1, 6*512)),
              "literal_source_full_tail")

# Synthetic two-root fixtures retain the same literal Phi at both phases.
# Their fitted affine J is solely an algebra control, never original K/T0.
fixtures = [(Fraction(1, a), Fraction(1, b))
            for a in range(3, 10) for b in range(2, a)]
fixtures += [(Fraction(1, 4), Fraction(1, 4)+Fraction(1, k))
             for k in (64, 128, 256)]
fixtures += [(Fraction(1, 4)-Fraction(1, k), Fraction(1, 4))
             for k in (64, 128, 256)]
for sr, tr in fixtures:
    sb, tb, db = ball(sr), ball(tr), ball(tr-sr)
    lb = tb.log()+ball(sr/(tr-sr))*ball((tr-sr)/sr).log1p()
    zb = sb**2+sb*tb+tb**2
    vb = ball((tr-sr)/(sr*tr))
    for ar in (Fraction(0), Fraction(1, 2), Fraction(1)):
        ps = literal_phi(1/sr-ar)
        pt = literal_phi(1/tr-ar)
        dd = (ps-pt)/vb
        cubic = (tb**3*pt-sb**3*ps)/db
        check(cubic.overlaps(zb*pt-sb**2/tb*dd), "literal_signed_chord")
        pp = lb+cubic
        center = sb*(sb.log()-pp)+sb**3*ps
        fs = center-sb*sb.log()+pp*sb-sb**3*ps
        ft = center-tb*tb.log()+pp*tb-tb**3*pt
        check(fs.contains(0) and ft.contains(0), "synthetic_two_root_algebra")
        psi = (1/vb).log()+ball(Fraction(3, 2)) if vb <= 1 else 2*MM/vb
        check(abs(dd) < psi, "literal_complete_modulus")
        envelope = (1/vb).log() if vb < 1 else arb(0)
        envelope += ball(Fraction(3, 2))
        check(abs(pp-lb) < MM*zb+sb**2/tb*envelope,
              "literal_slope_envelope")

# Exact directed endpoint cone arithmetic.  A>=32q is abstract; no actual
# responsible denominator or original phase is assigned these samples.
cone_cases = 0
for qi in (1, 2, 3, 17, 257):
    for excess in (0, 1, 19):
        aa = Fraction(32*qi+excess)
        check(aa-1 >= 31*qi, "exact_cone_coefficients")
        check(aa/2-1 >= 15*qi, "exact_cone_coefficients")
        for factor in (1, 2, 19, 257):
            tr = TT/factor
            tb = ball(tr)
            om = tb*(550+521*(1/tb).log())
            for ratio in (Fraction(1, 2), Fraction(9, 10),
                          1-Fraction(1, 2**120)):
                sr = tr*ratio
                sb = ball(sr)
                tau = tb/sb**2
                lb = tb.log()+ball(sr/(tr-sr))*ball((tr-sr)/sr).log1p()
                budget = om+MM*(sb**2+sb*tb+tb**2)
                check(budget < ball(Fraction(1, 10)), "directed_cones")
                plus_p = ball(aa)-CC
                check(plus_p-lb-budget > ball(aa), "directed_cones")
                plus_threshold = tau*(plus_p-lb-budget)-ball(Fraction(3, 2))
                check(plus_threshold > (ball(aa)-1)*tau,
                      "directed_cones")
                check((ball(aa)-1)*tau >= 31*qi/sb,
                      "directed_cones")
                minus_p = -ball(aa)-CC
                if tb >= (-ball(aa)/2).exp():
                    check(lb-minus_p > ball(aa)/2, "directed_cones")
                    minus_threshold = tau*(lb-minus_p-budget)-ball(Fraction(3, 2))
                    check(minus_threshold > (ball(aa)/2-1)*tau,
                          "directed_cones")
                    check((ball(aa)/2-1)*tau >= 15*qi/sb,
                          "directed_cones")
                else:
                    check(tb < (-ball(aa)/2).exp(), "directed_cones")
                cone_cases += 1

result = {
    "status": "supporting_checks_passed",
    "assertions": sum(COUNTS.values()),
    "counts": COUNTS,
    "cone_parameter_cases": cone_cases,
    "original_input_sha256": ORIGINAL_SHA,
    "program_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "symbolic_backend": "sympy "+sp.__version__,
    "directed_backend": "python-flint arb, 512 bits",
    "universal_budget_upper_exact": str(full_budget_upper),
    "claims_checked": [
        "p = sigma*q*(Kprime(r)-T_r)-C by cusp/cylinder matching",
        "signed complete reciprocal chord slope identity",
        "integrated Jprime modulus and stable entropy quotient",
        "positive orientation: d < s*t*exp(-31*q/s), under A>=32*q",
        "negative orientation: t<exp(-A/2) or d<s*t*exp(-15*q/s)",
    ],
    "boundaries": [
        "All-point original physical/source realization remains an uncompiled premise.",
        "Synthetic affine-J fixtures are algebra controls, not the original physical K or T0.",
        "No actual original root, responsible cusp, signed T_r or original p is acquired.",
        "No original-root exclusion, Lean/kernel, freeze or registration result is claimed.",
    ],
}
output = HERE / "center_slope_review.json"
output.write_text(json.dumps(result, indent=2)+"\n")
print(json.dumps({"status": result["status"], "assertions": result["assertions"],
                  "counts": COUNTS, "cone_parameter_cases": cone_cases}))
