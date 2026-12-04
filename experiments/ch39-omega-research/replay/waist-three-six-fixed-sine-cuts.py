"""Locate signed marked branches with the second or fifth sine fixed to zero."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz, fmpz_mat


ROOT = Path(__file__).resolve().parent
LOCAL = run_path(str(ROOT / "waist-three-six-joint-evaluation.py"))
MIXED = run_path(str(ROOT / "waist-three-six-mixed-letter-ramification.py"))
MODEL, WORDS, LIFTS = (LOCAL[name] for name in ("MODEL", "WITNESS", "LIFTS"))
TURN = LOCAL["TURN"]
IDENTITY = LOCAL["IDENTITY"]


def verify_joint(index, word, signs, prime):
    WORDS["target_data"].__globals__["PRIME"] = prime
    _, _, target_joint = LOCAL["signed_target"](index, prime)
    frame = IDENTITY
    joint = ((1, 0, 0, 0), (0, 0, 0, 0))
    for edge, sign in zip(word, signs, strict=True):
        axis = frame[2], frame[5], frame[8]
        factor = WORDS["joint_factor"](edge, axis, sign)
        joint = WORDS["joint_product"](factor, joint)
        frame = WORDS["multiply"](WORDS["multiply"](frame, WORDS["rotation"](edge)), TURN)
    assert joint == target_joint


def lift_with_fixed_sine(word, signs, target, prime, fixed, fixed_digit, precision):
    charts = tuple(-1 if c == prime-1 else 1 for c,_ in word)
    controls = [s*pow(1+chart*c,-1,prime)%prime for (c,s),chart in zip(word,charts,strict=True)]
    assert controls[fixed] == 0
    controls[fixed] = fixed_digit

    def residual(parameters, modulus):
        frame, phase, reset = LOCAL["READINGS"](parameters,signs,target,modulus,charts)
        return (*(frame[i] for i in (7,2,3)),phase[1],reset)

    columns = LOCAL["derivative"](residual, controls, prime, prime)
    moving = [i for i in range(6) if i != fixed]
    jacobian = fmpz_mat(list(map(list,zip(*(columns[i] for i in moving),strict=True))))
    determinant = int(jacobian.det()) % prime
    if not determinant:
        return None
    inverse = jacobian.inv()
    modular_inverse = [[LOCAL["REDUCE"](inverse[i,j],prime) for j in range(5)] for i in range(5)]
    power = prime
    for _ in range(1,precision):
        defects = residual(controls,power*prime)
        assert all(x%power == 0 for x in defects)
        digits = LOCAL["solve"](modular_inverse,[-x//power for x in defects],prime)
        for i,digit in zip(moving,digits,strict=True):
            controls[i] += power*digit
        power *= prime
    assert LOCAL["READINGS"](controls,signs,target,power,charts) == (IDENTITY,(1,0),0)
    return controls,charts,power,determinant


def outer_pair(result):
    controls,charts,modulus,_ = result
    assert charts[0] == charts[5] == 1
    return controls[0], -controls[5] % modulus


def projected_value(poly, result):
    controls, charts, modulus, _ = result
    pairs = [(controls[i], 1) if charts[i] == 1 else (1, controls[i]) for i in (0, 5, 1)]
    (an, ad), (bn, bd), (cn, cd) = pairs
    return LIFTS["evaluate_mod"](poly, (an, -bn, cn), modulus, (ad, bd, cd))


def verify_shifted(result, signs, target, labels, reset, phase, factors, chosen, leading):
    controls, charts, modulus, _ = result
    word = tuple(((chart*c) % modulus, s) for chart, (c, s) in
                 zip(charts, (LOCAL["CIRCLE"](x, modulus) for x in controls), strict=True))
    assert LIFTS["label"](target[0], word, signs, modulus) == labels
    assert controls[1] or charts[1] == 1
    assert projected_value(reset, result) == projected_value(phase, result) == 0
    assert [f for f in factors if projected_value(f, result) == 0] == [chosen]
    assert all(projected_value(coef, result) for coef in leading)


def verify():
    ctx.prec = 160
    for index, middle, center in MODEL["EXISTENCE"]["BOXES"]:
        ring, reset, phase_forms, sine_forms = MODEL["equations"](index)
        values = [arb(MODEL["flint_rational"](Fraction(x))) for x in center]
        box = (values[0]+arb(0,arb("1e-10")), values[1]+arb(0,arb("1e-10")), values[2])
        sine = [MODEL["evaluate"](form,box) for form in sine_forms]
        assert all(not x.contains(0) for x in (*box,*sine))
        labels = (*(1 if x>0 else -1 for x in box), middle, *(1 if x>0 else -1 for x in sine))
        phase = phase_forms(labels)
        projected=MODEL["projected_factors"](reset,phase,ring)
        factors=[f for f,_ in projected]
        chosen,=[f for f in factors if MODEL["evaluate"](f,box).contains(0)]
        target=LIFTS["fixed_target"](MODEL,index)
        leading = []
        for equation in (reset, phase):
            degree = equation.degrees()[2]
            leading.append(ring.from_dict({
                (a, b, 0): v for (a, b, c),v in equation.to_dict().items() if c == degree
            }))
        for fixed in (1, 4):
            prime, word, signs, determinant = WITNESSES[index, middle, fixed+1]
            assert fmpz(prime).is_prime() and prime % 4 == 3
            assert [j for j, (_, s) in enumerate(word) if not s] == [fixed]
            assert all(c for c, _ in word)
            verify_joint(index, word, signs, prime)
            shifted = lift_with_fixed_sine(word, signs, target, prime, fixed, prime, 14)
            cut = lift_with_fixed_sine(word, signs, target, prime, fixed, 0, 14)
            assert shifted[3] == cut[3] == determinant
            verify_shifted(shifted, signs, target, labels, reset, phase, factors, chosen, leading)
            assert outer_pair(shifted) != outer_pair(cut)
            assert projected_value(chosen, cut) == 0
            derivatives = tuple(chosen.derivative(i) for i in (0, 1))
            assert any(projected_value(f, cut) for f in derivatives)
            a, b = outer_pair(cut)
            assert a % prime not in (0, 1, prime-1) and b % prime not in (0, 1, prime-1)
            assert all(MIXED["value"](graph,a,b) % prime for graph in MIXED["GRAPHS"])
            print(f"Target {index}, middle {middle:+d}, sine {fixed+1}: "
                  f"smooth marked cut at prime {prime}, minor {determinant}.", flush=True)


WITNESSES = {
    (4, -1, 2): (31, ((24, 13), (1, 0), (10, 26), (5, 21), (7, 13), (11, 29)), (1, 1, 1, 1, -1, 1), 13),
    (4, -1, 5): (31, ((11, 29), (5, 21), (24, 13), (21, 5), (1, 0), (24, 13)), (1, 1, 1, 1, -1, 1), 23),
    (4, 1, 2): (31, ((7, 18), (30, 0), (10, 5), (26, 21), (24, 18), (11, 29)), (1, -1, -1, -1, -1, 1), 12),
    (4, 1, 5): (31, ((20, 2), (26, 21), (24, 18), (10, 5), (30, 0), (24, 13)), (1, -1, -1, -1, -1, 1), 16),
    (6, -1, 2): (19, ((17, 15), (1, 0), (7, 3), (2, 4), (16, 7), (7, 16)), (-1, 1, -1, 1, 1, 1), 18),
    (6, -1, 5): (19, ((7, 3), (2, 4), (3, 7), (12, 3), (1, 0), (17, 4)), (-1, 1, -1, 1, 1, 1), 15),
    (6, 1, 2): (19, ((17, 15), (1, 0), (7, 3), (2, 4), (16, 7), (7, 16)), (-1, 1, 1, -1, 1, -1), 4),
    (6, 1, 5): (19, ((12, 16), (17, 4), (3, 12), (12, 16), (18, 0), (2, 15)), (-1, 1, 1, -1, 1, -1), 14),
}


if __name__ == '__main__':
    verify()
