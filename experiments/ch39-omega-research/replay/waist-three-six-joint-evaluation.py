"""Find same-component local evaluations at 7 and 11 for the six cosine symbols."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz_mat


ROOT = Path(__file__).resolve().parent
LIFTS = run_path(str(ROOT / "waist-three-six-projective-letter-lifts.py"))
WITNESS = run_path(str(ROOT / "waist-three-six-prime227-witnesses.py"))
MODEL = run_path(str(ROOT / "waist-three-six-outer-projection.py"))
IDENTITY = LIFTS["IDENTITY"]
TURN = LIFTS["TURN"]
READINGS = LIFTS["readings"]
REDUCE = LIFTS["reduce"]
CIRCLE = LIFTS["circle"]


def signed_target(index, prime):
    geometry, path, cosines, incoming, _, _, _ = MODEL["GEOMETRY"](index)
    origin = path[0]
    dot, cross = geometry["dot"], geometry["cross"]
    initial = origin, cross(origin, incoming), tuple(-x for x in incoming)
    _, inverse, phase, _ = LIFTS["fixed_target"](MODEL, index)
    frame = WITNESS["transpose"](tuple(REDUCE(x, prime) for x in inverse))
    phase = tuple(REDUCE(x, prime) for x in phase)
    joint = ((1, 0, 0, 0), (0, 0, 0, 0))
    for start, end, cosine in zip(path[:-1], path[1:], cosines, strict=True):
        square = 1-cosine*cosine
        sine = Fraction(isqrt(square.numerator), isqrt(square.denominator))
        assert sine*sine == square
        normal = tuple(REDUCE(dot(cross(start, end), col)/sine, prime) for col in initial)
        edge = REDUCE(cosine, prime), REDUCE(sine, prime)
        joint = WITNESS["joint_product"](WITNESS["joint_factor"](edge, normal, 1), joint)
    return frame, phase, joint


def half_words(circle, turn_after_last, max_nonunit):
    multiply = WITNESS["multiply"]
    half_frame = WITNESS["half_frame"]
    joint_product = WITNESS["joint_product"]
    joint_factor = WITNESS["joint_factor"]
    rotation = WITNESS["rotation"]
    table = defaultdict(lambda: defaultdict(list))
    for word in product(circle, repeat=3):
        count = sum(c == 0 for c, _ in word)
        if count > max_nonunit:
            continue
        frame = half_frame(word)
        if turn_after_last:
            frame = multiply(frame, TURN)
        axes = []
        prefix = IDENTITY
        for edge in word:
            axes.append(tuple(prefix[i] for i in (2, 5, 8)))
            prefix = multiply(multiply(prefix, rotation(edge)), TURN)
        for phase, signs in WITNESS["phase_options"](word):
            joint = ((1, 0, 0, 0), (0, 0, 0, 0))
            for edge, axis, sign in zip(word, axes, signs, strict=True):
                joint = joint_product(joint_factor(edge, axis, sign), joint)
            table[frame][phase].append((word, signs, joint, count))
    return table


def residue_words(index, prime, max_nonunit):
    # Reuse the odd-prime formulas from the 227 replay.
    WITNESS["target_data"].__globals__["PRIME"] = prime
    circle = tuple(sorted({CIRCLE(value, prime) for value in range(prime)} | {(prime-1, 0)}))
    left = half_words(circle, True, max_nonunit)
    right = half_words(circle, False, max_nonunit)
    tail, phase, joint = signed_target(index, prime)
    for left_frame, left_phases in left.items():
        need_frame = WITNESS["multiply"](WITNESS["transpose"](left_frame), tail)
        right_phases = right.get(need_frame, {})
        for (real, imag), prefixes in left_phases.items():
            need_phase = WITNESS["phase_product"]((real, -imag), phase)
            for prefix, suffix in product(prefixes, right_phases.get(need_phase, ())):
                left_word, left_signs, left_joint, left_count = prefix
                right_word, right_signs, right_joint, right_count = suffix
                count = left_count + right_count
                if count not in (1, max_nonunit):
                    continue
                def transform(quaternion):
                    scalar, *vector = quaternion
                    result = tuple(sum(left_frame[3*i+k]*vector[k] for k in range(3)) % prime
                                   for i in range(3))
                    return (scalar, *result)
                moved_right = tuple(map(transform, right_joint))
                if WITNESS["joint_product"](moved_right, left_joint) == joint:
                    yield left_word + right_word, left_signs + right_signs


def frame_phase(controls, signs, target, modulus, charts):
    frame, phase, _ = READINGS(controls, signs, target, modulus, charts)
    return *(frame[i] for i in (7, 2, 3)), phase[1]


def derivative(func, base, prime, step):
    modulus = prime*step
    before = func(base, modulus)
    columns = []
    for i in range(6):
        trial = list(base)
        trial[i] += step
        after = func(trial, modulus)
        assert all((x-y) % step == 0 for x, y in zip(after, before, strict=True))
        columns.append(tuple((x-y)//step % prime for x, y in zip(after, before, strict=True)))
    return columns


def unit_minor(columns, size, prime):
    for indices in combinations(range(6), size):
        rows = list(map(list, zip(*(columns[i] for i in indices), strict=True)))
        matrix = fmpz_mat(rows)
        determinant = int(matrix.det())
        if determinant % prime:
            inverse = matrix.inv()
            modular_inverse = [[REDUCE(inverse[i,j], prime) for j in range(size)] for i in range(size)]
            return indices, modular_inverse
    return None


def solve(inverse, right, prime):
    return tuple(sum(a*b for a,b in zip(row,right,strict=True)) % prime for row in inverse)


def lift_scaled(word, signs, target, prime, precision):
    charts = tuple(-1 if c == prime-1 else 1 for c, _ in word)
    raw = [s*pow(1+chart*c,-1,prime) % prime for (c,s),chart in zip(word,charts,strict=True)]
    assert READINGS(raw, signs, target, prime, charts) == (IDENTITY, (1, 0), 0)
    zero_count = sum(c == 0 for c, _ in word)

    def frame_only(controls, modulus):
        return frame_phase(controls, signs, target, modulus, charts)

    def residual(controls, modulus):
        defect = READINGS(controls, signs, target, modulus * prime**zero_count, charts)[2]
        assert defect % prime**zero_count == 0
        return (*frame_only(controls, modulus), defect//prime**zero_count)

    # On a fixed Cayley residue ball, the scaled reset is analytic and integral.
    # Choose the first Cayley digits to satisfy both it and the frame equations.
    columns = derivative(frame_only, raw, prime, prime)
    minor = unit_minor(columns, 4, prime)
    if minor is None:
        return
    fixed, inverse = minor
    free = sorted(set(range(6))-set(fixed))
    base_frame = frame_only(raw, prime**2)
    for free_digits in product(range(prime), repeat=2):
        right = [(-x//prime - sum(columns[i][j]*digit for i,digit in zip(free,free_digits,strict=True))) % prime
                 for j,x in enumerate(base_frame)]
        first_digits = [0]*6
        for i,digit in zip(free,free_digits,strict=True):
            first_digits[i] = digit
        for i,digit in zip(fixed,solve(inverse,right,prime),strict=True):
            first_digits[i] = digit
        base = [value+prime*digit for value,digit in zip(raw,first_digits,strict=True)]
        if residual(base,prime)[4]:
            continue

        # Coordinates x=(t-raw)/p. Frame residuals also have a common factor p.
        def in_scaled_coordinates(coordinates, modulus):
            controls = [t+prime*x for t,x in zip(raw,coordinates,strict=True)]
            values = residual(controls, modulus*prime)
            assert all(y % prime == 0 for y in values[:4])
            return (*(y//prime for y in values[:4]), values[4]%modulus)

        minor = unit_minor(derivative(in_scaled_coordinates, first_digits, prime, prime), 5, prime)
        if minor is None:
            continue
        moving, inverse5 = minor
        coordinates = first_digits[:]
        modulus = prime
        for _ in range(precision-1):
            defect = in_scaled_coordinates(coordinates, modulus*prime)
            assert all(x % modulus == 0 for x in defect)
            correction = solve(inverse5, [-x//modulus for x in defect], prime)
            for j,digit in zip(moving,correction,strict=True):
                coordinates[j] += modulus*digit
            modulus *= prime
        controls = [t+prime*x for t,x in zip(raw,coordinates,strict=True)]
        assert READINGS(controls, signs, target, modulus, charts) == (IDENTITY, (1, 0), 0)
        yield controls, modulus, charts


def valuation_support(word, prime):
    support = []
    for index, (cosine, _) in enumerate(word, 1):
        assert cosine
        valuation = 0
        while cosine % prime == 0:
            cosine //= prime
            valuation += 1
        if valuation % 2:
            support.append(index)
    return tuple(support)


def find():
    singletons = {(j,) for j in range(1, 7)}
    triples = {(1, 2, 3), (4, 5, 6)}
    odd_vectors = {mask for mask in range(64) if mask.bit_count() % 2 == 1}

    def mask(support):
        return sum(1 << (j-1) for j in support)

    ctx.prec = 160
    for index, middle, center in MODEL["EXISTENCE"]["BOXES"]:
        ring, reset, phase, forms = MODEL["equations"](index)
        values = tuple(MODEL["flint_rational"](Fraction(x)) for x in center)
        box = tuple(arb(x)+arb(0, arb("1e-10")) for x in values[:2]) + (arb(values[2]),)
        sign_values = tuple(MODEL["evaluate"](equation, box) for equation in forms)
        assert all(not x.contains(0) for x in box + sign_values)
        labels = (*(1 if x>0 else -1 for x in box), middle, *(1 if x>0 else -1 for x in sign_values))
        eqn = phase(labels)
        projected = MODEL["projected_factors"](reset, eqn, ring)
        factors = [factor for factor,_ in projected]
        physical, = [f for f in factors if MODEL["evaluate"](f,box).contains(0)]
        assert (physical, 1) in projected and physical.degrees() == (20, 20, 0)
        derivatives = tuple(physical.derivative(j) for j in (0,1))
        leading_coefficients = []
        for equation in (reset, eqn):
            degree = equation.degrees()[2]
            leading_coefficients.append(ring.from_dict({
                (a, b, 0): value for (a, b, c), value in equation.to_dict().items()
                if c == degree
            }))
        target = LIFTS["fixed_target"](MODEL, index)
        local = {227: set(map(mask, singletons))}
        for prime, max_nonunit in ((7,3),(11,1)):
            assert target[3].numerator % prime**max_nonunit == 0
            assert target[3].numerator % prime**(max_nonunit+1) != 0
            required = singletons | triples if prime == 7 else singletons - {(6,)}
            realized = {}
            for word, signs in residue_words(index, prime, max_nonunit):
                if all(s for _, s in word) and LIFTS["label"](target[0], word, signs, prime) != labels:
                    continue
                support = tuple(j for j,(c,s) in enumerate(word,1) if c==0)
                if support not in required or support in realized:
                    continue
                for controls,modulus,charts in lift_scaled(word, signs, target, prime, 16):
                    lifted_word = tuple(((chart*c) % modulus, s) for chart,(c,s) in
                                        zip(charts, (CIRCLE(x,modulus) for x in controls), strict=True))
                    if LIFTS["label"](target[0], lifted_word, signs, modulus) != labels:
                        continue
                    pairs = tuple((controls[i], 1) if charts[i] == 1 else (1, controls[i]) for i in (0,5,1))
                    (an,ad),(bn,bd),(cn,cd) = pairs
                    numerator, denominator = (an,-bn,cn), (ad,bd,cd)
                    if not all(d % modulus for d in denominator):
                        continue
                    if (an*an-ad*ad) % modulus == 0 or (bn*bn-bd*bd) % modulus == 0:
                        continue
                    def value(polynomial):
                        return LIFTS["evaluate_mod"](polynomial, numerator, modulus, denominator)
                    assert value(reset) == value(eqn) == 0
                    if [f for f in factors if value(f) == 0] != [physical]:
                        continue
                    if not any(value(f) for f in derivatives):
                        continue
                    if not all(value(f) for f in leading_coefficients):
                        continue
                    assert valuation_support(lifted_word,prime) == support
                    realized[support] = word, signs, controls, charts
                    break
                if realized.keys() == required:
                    break
            assert realized.keys() == required, (index, middle, prime, realized.keys())
            local[prime] = set(map(mask, realized))
            print(index,middle,prime,len(realized),sorted(realized),flush=True)
        assert {x ^ y ^ z for x,y,z in product(local[7],local[11],local[227])} == odd_vectors
        print(f"Target {index}, middle {middle:+d}: all 32 odd evaluation vectors "
              "are realized by the sum at 7, 11 and 227.", flush=True)


if __name__ == "__main__":
    find()
