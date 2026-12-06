"""Certify two-read collision-centre registration, then optimal four-read recovery."""

from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
import json

from flint import arb, ctx


ctx.prec = 120
PI = arb.pi()
DIAGONAL = PI/4
RHO = arb(".132")
CHI = 1-2*arb(-2).exp()
FIRST = (10, 1, 4)
COEFFICIENT = arb("2")
ANGLE_MIN = DIAGONAL-RHO
DERIVATIVE_FLOOR = arb(".001")
TABLE = Path(__file__).with_name("native-seam-hopf-numeric-four-read-table.json")


def directions():
    for j in range(3):
        for sign in (-1, 1):
            a = tuple(sign if k == j else 0 for k in range(3))
            yield a, None, a
    for i, j in permutations(range(3), 2):
        for sa, sb in product((-1, 1), repeat=2):
            a = tuple(sa if k == i else 0 for k in range(3))
            b = tuple(sb if k == j else 0 for k in range(3))
            yield a, b, tuple(x+y for x, y in zip(a, b))


SPECS = tuple(directions())


def reference_values(reference):
    norm = arb(sum(value**2 for value in reference)).sqrt()
    return tuple(arb(value)/norm for value in reference)


def dot(reference, vector):
    return sum(a*b for a, b in zip(reference, vector))


def first_intervals():
    """Obtain monotone inverses on the complete enlarged angular interval."""
    reference = reference_values(FIRST)
    result = []
    for a, b, _ in SPECS:
        p = dot(reference, a)
        if b is None:
            result.append((p, None, None, None))
            continue
        q = dot(reference, b)
        amplitude = (p*p+q*q).sqrt()
        phase = arb.atan2(q, p)
        first = -p*ANGLE_MIN.sin()+q*ANGLE_MIN.cos()
        last = -p*DIAGONAL.sin()+q*DIAGONAL.cos()
        if first > 0 and last > 0:
            direction = -1
            if phase < ANGLE_MIN:
                phase += 2*PI
            assert 0 < phase-DIAGONAL < phase-ANGLE_MIN < PI
        else:
            assert first < 0 and last < 0
            direction = 1
            if phase > DIAGONAL:
                phase -= 2*PI
            assert 0 < ANGLE_MIN-phase < DIAGONAL-phase < PI
        result.append((p, q, amplitude, (phase, direction)))
    return result


FIRST_DATA = first_intervals()


def candidates(epsilon_low, epsilon_high, report_low, report_high):
    # Enlarging the angle interval according to the lower buffer endpoint
    # and the error using the upper endpoint covers the whole rectangle.
    lower = (ANGLE_MIN+2*epsilon_low).lower()
    upper = (DIAGONAL-2*epsilon_low).upper()
    error = COEFFICIENT*epsilon_high
    numeric_low, numeric_high = report_low-error, report_high+error
    records = []
    for index, (p, q, amplitude, inverse) in enumerate(FIRST_DATA):
        if q is None:
            if not p > -CHI or not (p < numeric_low or p > numeric_high):
                records.append((index, lower, upper))
            continue
        phase, sign = inverse
        end_values = (p*lower.cos()+q*lower.sin(), p*upper.cos()+q*upper.sin())
        value_low = min(v.lower() for v in end_values)
        value_high = max(v.upper() for v in end_values)

        def phi(value):
            ratio = (value/amplitude).max(arb(-1)).min(arb(1))
            return phase+sign*ratio.acos()

        for left, right in ((numeric_low.lower(), numeric_high.upper()), (arb(-1), (-CHI).upper())):
            left, right = max(left, value_low), min(right, value_high)
            if left > right:
                continue
            angles = (phi(left), phi(right))
            angular_left = max(lower, min(v.lower() for v in angles))
            angular_right = min(upper, max(v.upper() for v in angles))
            if angular_left <= angular_right:
                records.append((index, angular_left, angular_right))
    return records


def verify_reference(reference, records, epsilon_high):
    normalized = reference_values(reference)
    data = []
    margin = arb(1)
    for index, lower, upper in records:
        a, b, center = SPECS[index]
        p = dot(normalized, a)
        if b is None:
            lo, hi = p.lower(), p.upper()
            derivative_center = derivative_left = derivative_right = None
        else:
            q = dot(normalized, b)
            derivative_left = -p*lower.sin()+q*lower.cos()
            derivative_right = -p*upper.sin()+q*upper.cos()
            if not ((derivative_left > DERIVATIVE_FLOOR and derivative_right > DERIVATIVE_FLOOR)
                    or (derivative_left < -DERIVATIVE_FLOOR and derivative_right < -DERIVATIVE_FLOOR)):
                return None
            values = (p*lower.cos()+q*lower.sin(), p*upper.cos()+q*upper.sin())
            lo, hi = min(v.lower() for v in values), max(v.upper() for v in values)
            derivative_center = (-p+q)/arb(2).sqrt()
        if not lo > -CHI:
            return None
        margin = min(margin, (lo+CHI).lower())
        data.append((index, center, lo, hi, derivative_center, derivative_left, derivative_right))

    error = COEFFICIENT*epsilon_high
    for first, second in combinations(data, 2):
        i, center, lo, hi, dc, dl, dr = first
        j, other_center, other_lo, other_hi, oc, ol, oright = second
        if center == other_center and i != j:
            continue
        if i == j:
            if dl is not None and not ((dl > DERIVATIVE_FLOOR and ol > DERIVATIVE_FLOOR)
                                       or (dl < -DERIVATIVE_FLOOR and ol < -DERIVATIVE_FLOOR)):
                return None
            continue
        ordinary_gap = max(lo-other_hi, other_lo-hi)-2*error
        if ordinary_gap > 0:
            margin = min(margin, ordinary_gap.lower())
            continue
        if center != other_center or dc is None or oc is None:
            return None
        return None
    return margin


def prove_table(rows):
    lower, upper = Fraction(".376"), Fraction(".377")

    def cubic(value):
        return 2*value**3+value**2+2*value-1

    assert cubic(lower) < 0 < cubic(upper)
    for _ in range(80):
        midpoint = (lower+upper)/2
        if cubic(midpoint) < 0:
            lower = midpoint
        else:
            upper = midpoint
    root = arb(str(lower)).union(arb(str(upper)))
    radius = PI/8-root.atan()
    assert 0 < radius < arb(".033") and 4*radius < RHO
    # Any valid first report lies in [-1-eta,1+eta]. Reports farther
    # out may be clipped to the extreme bins, retaining all invalid cases.
    assert COEFFICIENT*arb(".033") < arb(".1")
    # Planar input: after a tangent read of the labelled side, one
    # common acute gate leads to the four nominal projections. The
    # drift plus numeric error is at most 2*radius+2*radius per reading.
    nominal_gap = ((PI/8).cos()-(PI/8).sin())/2
    assert nominal_gap > 8*radius
    assert (PI/8).sin() > 8*radius
    assert arb(".5")+2*radius < CHI

    # Axial input: a single post-gate numeric read identifies one of
    # the four diagonal centres, then a tangent read identifies its side.
    gamma = (arb(1)/3).atan()
    transverse = arb(".72")
    assert transverse < CHI
    assert 0 < gamma-RHO < gamma+RHO < PI/4
    same_sign_gap = transverse*((gamma+RHO).cos()-(gamma+RHO).sin())
    differing_sign_gap = 2*transverse*(gamma-RHO).sin()
    assert min(same_sign_gap,differing_sign_gap) > 2*(2*radius).sin()
    assert RHO.sin() < CHI
    print("Planar nominal minimum gap:", nominal_gap)
    print("Planar numeric worst-case net gap:", nominal_gap-8*radius)
    print("Axial distinct-centre gap lower bound:", min(same_sign_gap,differing_sign_gap))
    assert all(0 <= e0 < e1 <= 3300 and -11000 <= y0 < y1 <= 11000
               and len(reference) == 3 and any(reference)
               for e0, e1, y0, y1, reference in rows)
    # Integer grid units are 10^-5 in epsilon and 10^-4 in reports.
    def check_rect(e0, e1, y0, y1, reference):
        records = candidates(arb(e0)/100000, arb(e1)/100000,
                             arb(y0)/10000, arb(y1)/10000)
        margin = verify_reference(reference, records, arb(e1)/100000)
        assert margin is not None and margin > 0, (e0, e1, y0, y1, reference)
        return margin

    worst = arb(1)
    boundaries = sorted({0, 3300, *(row[0] for row in rows), *(row[1] for row in rows)})
    for e0, e1 in zip(boundaries, boundaries[1:]):
        coverage = sorted((y0, y1) for a, b, y0, y1, _ in rows if a <= e0 and e1 <= b)
        assert coverage and coverage[0][0] == -11000
        end = coverage[0][1]
        for left, right in coverage[1:]:
            assert left <= end
            end = max(end, right)
        assert end == 11000
    for e0, e1, y0, y1, reference in rows:
        worst = min(worst, check_rect(e0, e1, y0, y1, reference))
    print(f"Verified {len(rows)} rectangles at coefficient {COEFFICIENT}.")
    print("Minimum certified ordinary clearance or diagonal coefficient slack:", worst)



if __name__ == "__main__":
    prove_table(json.loads(TABLE.read_text()))
