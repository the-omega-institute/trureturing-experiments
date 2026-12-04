"""Locate full 227-adic six-edge lifts on the selected outer factors."""

from fractions import Fraction
from itertools import combinations
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz_mat


PRIME = 227
TURN = (1, 0, 0, 0, 0, -1, 0, 1, 0)
IDENTITY = (1, 0, 0, 0, 1, 0, 0, 0, 1)

# Target, middle sign, exceptional edge, circle word, and phase signs.
WITNESSES = (
    (4, -1, 1, ((0, 1), (3, 30), (37, 158), (71, 33), (134, 81), (50, 15)), (1, 1, 1, 1, -1, 1)),
    (4, -1, 2, ((3, 197), (0, 226), (46, 90), (25, 114), (85, 128), (162, 166)), (1, 1, 1, 1, -1, 1)),
    (4, -1, 3, ((3, 30), (45, 84), (0, 1), (110, 188), (31, 42), (90, 181)), (1, 1, 1, 1, -1, 1)),
    (4, -1, 4, ((122, 107), (186, 131), (223, 62), (0, 226), (3, 30), (17, 47)), (1, 1, 1, 1, -1, 1)),
    (4, -1, 5, ((167, 184), (37, 158), (223, 62), (3, 30), (0, 226), (79, 195)), (1, 1, 1, 1, -1, 1)),
    (4, -1, 6, ((134, 146), (44, 154), (112, 214), (3, 30), (96, 186), (0, 226)), (1, 1, 1, 1, -1, 1)),
    (4, 1, 1, ((0, 226), (3, 30), (52, 34), (32, 148), (65, 61), (186, 131)), (1, -1, -1, -1, -1, 1)),
    (4, 1, 2, ((3, 30), (0, 226), (186, 131), (45, 143), (66, 56), (82, 119)), (1, -1, -1, -1, -1, 1)),
    (4, 1, 3, ((3, 30), (31, 185), (0, 1), (81, 93), (177, 15), (84, 182)), (1, -1, -1, -1, -1, 1)),
    (4, 1, 4, ((104, 9), (142, 128), (115, 13), (0, 1), (3, 30), (32, 79)), (1, -1, -1, -1, -1, 1)),
    (4, 1, 5, ((105, 120), (41, 131), (165, 4), (3, 30), (0, 1), (47, 210)), (1, -1, -1, -1, -1, 1)),
    (4, 1, 6, ((62, 4), (45, 143), (183, 73), (3, 30), (52, 34), (0, 226)), (1, -1, -1, -1, -1, 1)),
    (6, -1, 1, ((0, 1), (3, 30), (110, 188), (37, 158), (138, 5), (33, 156)), (-1, 1, -1, 1, 1, 1)),
    (6, -1, 2, ((3, 197), (0, 1), (183, 154), (195, 148), (90, 46), (39, 117)), (-1, 1, -1, 1, 1, 1)),
    (6, -1, 3, ((3, 30), (4, 165), (0, 1), (181, 90), (54, 221), (138, 5)), (-1, 1, -1, 1, 1, 1)),
    (6, -1, 4, ((49, 209), (175, 193), (159, 12), (0, 1), (3, 30), (60, 43)), (-1, 1, -1, 1, 1, 1)),
    (6, -1, 5, ((171, 161), (31, 185), (112, 13), (3, 30), (0, 226), (156, 194)), (-1, 1, -1, 1, 1, 1)),
    (6, -1, 6, ((161, 56), (181, 137), (62, 223), (3, 30), (49, 209), (0, 1)), (-1, 1, -1, 1, 1, 1)),
    (6, 1, 1, ((0, 1), (3, 30), (184, 60), (62, 4), (182, 84), (210, 180)), (-1, 1, 1, -1, 1, -1)),
    (6, 1, 2, ((3, 30), (0, 226), (120, 122), (90, 181), (34, 52), (158, 37)), (-1, 1, 1, -1, 1, -1)),
    (6, 1, 3, ((3, 30), (165, 4), (0, 226), (112, 13), (167, 184), (196, 42)), (-1, 1, 1, -1, 1, -1)),
    (6, 1, 4, ((117, 39), (71, 33), (214, 112), (0, 1), (4, 165), (119, 145)), (-1, 1, 1, -1, 1, -1)),
    (6, 1, 5, ((45, 143), (54, 6), (137, 46), (4, 62), (0, 226), (99, 85)), (-1, 1, 1, -1, 1, -1)),
    (6, 1, 6, ((210, 47), (183, 73), (115, 13), (3, 197), (89, 222), (0, 1)), (-1, 1, 1, -1, 1, -1)),
)


def reduce(value, modulus):
    return int(value.numerator)*pow(int(value.denominator), -1, modulus) % modulus


def multiply(left, right, modulus):
    return tuple(sum(left[row+k]*right[3*k+col] for k in range(3)) % modulus
                 for row in (0, 3, 6) for col in range(3))


def phase_product(left, right, modulus):
    a, b = left
    c, d = right
    return (a*c-b*d) % modulus, (a*d+b*c) % modulus


def circle(value, modulus):
    inverse = pow(1+value*value, -1, modulus)
    return (1-value*value)*inverse % modulus, 2*value*inverse % modulus


def label(frames, word, signs, modulus=PRIME):
    frames = tuple(tuple(reduce(value, modulus) for value in axis) for axis in frames)
    (ca, sa), (cc, sc), (c3, s3), (c4, s4), (c5, s5), (cb, sb) = word
    sb = -sb
    first = [ca*x+sa*y for x,y,_ in frames]
    d, p, n = [(-sc*y-cc*axis[2]) % modulus for y,axis in zip(first, frames, strict=True)]
    ell, m = (-cb*p-sb*d) % modulus, (cb*d-sb*p) % modulus
    vd, vp, _ = [(cc*y-sc*axis[2]) % modulus for y,axis in zip(first, frames, strict=True)]
    g = (cb*vp+sb*vd) % modulus
    nd, np, _ = [(sa*x-ca*y) % modulus for x,y,_ in frames]
    t = (-cb*np-sb*nd) % modulus
    q = signs[3]*s4 % modulus
    if (not q or ell != c4 or q*q % modulus != (m*m+n*n) % modulus
            or not any((c3*q % modulus, c5*q % modulus))
            or not s3*q % modulus or not s5*q % modulus):
        return None
    middle = next((s for s in (-1, 1) if (s*g-c3*q) % modulus == (s*m-c5*q) % modulus == 0), None)
    left_sine = next((s for s in (-1, 1) if (s*t-signs[2]*s3*q) % modulus == 0), None)
    right_sine = next((s for s in (-1, 1) if (s*n-signs[4]*s5*q) % modulus == 0), None)
    return signs[0], -signs[5], signs[1], middle, left_sine, right_sine


def fixed_target(model, index):
    source, path, edges, incoming, outgoing, normal, _ = model["GEOMETRY"](index)
    dot, cross = source["dot"], source["cross"]
    w = cross(path[0], incoming)
    coordinate_basis = path[0], w, incoming
    frames = tuple(tuple(dot(x, y) for x in coordinate_basis)
                   for y in (path[-1], outgoing, normal))
    initial = path[0], w, tuple(-value for value in incoming)
    last_tangent = tuple(-value for value in outgoing)
    final = path[-1], last_tangent, cross(path[-1], last_tangent)
    inv_frame = tuple(dot(x, y) for x in final for y in initial)
    phase = tuple(Fraction(str(value)) for value in model["PHASE"](edges))
    return frames, inv_frame, phase, prod(edges)


def readings(controls, signs, target, modulus, charts=(1,)*6):
    _, inverse, phase, reset = target
    inverse = tuple(reduce(x, modulus) for x in inverse)
    phase = reduce(phase[0], modulus), -reduce(phase[1], modulus)
    rotations = tuple(((chart*c) % modulus, s)
                      for chart, (c, s) in zip(charts, (circle(x, modulus) for x in controls), strict=True))
    frame, word_phase = IDENTITY, (1, 0)
    for i, ((c,s), phase_sign) in enumerate(zip(rotations, signs, strict=True)):
        frame = multiply(frame, (c, -s, 0, s, c, 0, 0, 0, 1), modulus)
        if i < 5:
            frame = multiply(frame, TURN, modulus)
        word_phase = phase_product(word_phase, (c, phase_sign*s), modulus)
    return (multiply(frame, inverse, modulus), phase_product(word_phase, phase, modulus),
            (prod(c for c, _ in rotations)-reduce(reset, modulus)) % modulus)


def residual(controls, signs, target, modulus):
    frame, phase, reset = readings(controls, signs, target, modulus)
    return (*(frame[i] for i in (7, 2, 3)), phase[1], reset)


def lift_word(word, signs, target, precision):
    controls = [s*pow(1+c, -1, PRIME) % PRIME for c,s in word]
    assert readings(controls, signs, target, PRIME) == (IDENTITY, (1, 0), 0)
    modulus = PRIME**2
    base = residual(controls, signs, target, modulus)
    assert all(x % PRIME == 0 for x in base)
    difference = []
    for i in range(6):
        trial = controls[:]
        trial[i] += PRIME
        change = residual(trial, signs, target, modulus)
        difference.append([(x-y)//PRIME % PRIME for x,y in zip(change, base, strict=True)])
    selected = None
    for indices in combinations(range(6), 5):
        columns = [difference[i] for i in indices]
        matrix = fmpz_mat(list(map(list, zip(*columns, strict=True))))
        det = int(matrix.det())
        if det % PRIME:
            selected = indices, matrix, det
            break
    assert selected
    indices, matrix, det = selected
    adjugate = matrix.inv() * det
    inverse_det = pow(det, -1, PRIME)
    power = PRIME
    for _ in range(1, precision):
        defect = residual(controls, signs, target, power*PRIME)
        assert all(x % power == 0 for x in defect)
        vector = fmpz_mat([[-x//power] for x in defect])
        # The exact adjugate has integer entries.
        correction = fmpz_mat([[int(adjugate[i,j]) for j in range(5)] for i in range(5)]) * vector
        for i, index in enumerate(indices):
            controls[index] += power*(int(correction[i,0])*inverse_det % PRIME)
        power *= PRIME
    assert readings(controls, signs, target, power) == (IDENTITY, (1, 0), 0)
    return controls, power


def evaluate_mod(polynomial, coordinates, modulus, denominators=(1, 1, 1)):
    terms = polynomial.to_dict()
    common = lcm(*(int(coefficient.denominator) for coefficient in terms.values()))
    integers = {powers: int(coefficient*common) for powers, coefficient in terms.items()}
    content = gcd(*integers.values())
    degrees = polynomial.degrees()
    return sum((coefficient//content)*prod(pow(x, d, modulus)*pow(y, degree-d, modulus)
                                          for x, y, d, degree in zip(coordinates, denominators, powers,
                                                                     degrees, strict=True))
               for powers, coefficient in integers.items()) % modulus


def locate(factors, controls, modulus):
    a, b = controls[0], -controls[5]
    return [factor for factor in factors if evaluate_mod(factor, (a, b, 0), modulus) == 0]


def verify():
    root = Path(__file__).resolve().parent
    model = run_path(str(root / "waist-three-six-outer-projection.py"))
    witness_model = run_path(str(root / "waist-three-six-prime227-witnesses.py"))
    ctx.prec = 160
    for index, middle_sign, center in model["EXISTENCE"]["BOXES"]:
        target = fixed_target(model, index)
        _, _, target_joint = witness_model["target_data"](model["GEOMETRY"], index)
        ring, reset, phase, forms = model["equations"](index)
        values = tuple(model["flint_rational"](Fraction(x)) for x in center)
        box = tuple(arb(x)+arb(0, arb("1e-10")) for x in values[:2]) + (arb(values[2]),)
        sign_values = tuple(model["evaluate"](form, box) for form in forms)
        assert all(not x.contains(0) for x in box + sign_values)
        labels = (*(1 if x > 0 else -1 for x in box), middle_sign,
                  *(1 if x > 0 else -1 for x in sign_values))
        phase_equation = phase(labels)
        projected = model["projected_factors"](reset, phase_equation, ring)
        physical, = [factor for factor, multiplicity in projected
                     if model["evaluate"](factor, box).contains(0)]
        assert physical.degrees() == (20, 20, 0) and (physical, 1) in projected
        derivatives = tuple(physical.derivative(j) for j in (0, 1))
        leading_coefficients = []
        for equation in (reset, phase_equation):
            degree = equation.degrees()[2]
            leading_coefficients.append(ring.from_dict({
                (a, b, 0): value for (a, b, c), value in equation.to_dict().items()
                if c == degree
            }))
        positions = set()
        for target_index, branch, edge, word, phases in WITNESSES:
            if (target_index, branch) != (index, middle_sign):
                continue
            assert edge not in positions
            assert [j for j, (cosine, _) in enumerate(word, 1) if cosine == 0] == [edge]
            assert witness_model["verify_frame_phase"](word, phases, edge-1, target_joint)
            assert label(target[0], word, phases) == labels
            controls, modulus = lift_word(word, phases, target, 10)
            a, b, c = controls[0], -controls[5], controls[1]
            assert a*a % modulus != 1 and b*b % modulus != 1
            assert all(x*x % PRIME != PRIME-1 for x in (a, b, c))
            assert evaluate_mod(reset, (a, b, c), modulus) == 0
            assert evaluate_mod(phase_equation, (a, b, c), modulus) == 0
            candidates = locate([factor for factor, _ in projected], controls, modulus)
            assert candidates == [physical], (index, middle_sign, edge)
            assert any(evaluate_mod(f, (a, b, 0), modulus) for f in derivatives)
            assert all(evaluate_mod(f, (a, b, 0), modulus) for f in leading_coefficients)
            valuations = [circle(control, PRIME**2)[0] for control in controls]
            assert valuations[edge-1] and valuations[edge-1] % PRIME == 0
            positions.add(edge)
        assert positions == set(range(1, 7))
        print(f"Target {index}, middle {middle_sign:+d}: all six signed singletons "
              f"lift to smooth points on the selected factor. All competing factors "
              f"excluded modulo {PRIME}^10.",
              flush=True)


if __name__ == "__main__":
    verify()
