"""Certify a two-read pre-gate decoder in the Gaussian intercept metric."""

from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
import json
import sys

from flint import arb, ctx


ctx.prec = 120
PI = arb.pi()
DIAGONAL = PI/4
RHO = arb(".132")
CHI = 1-2*arb(-2).exp()
FIRST = (10, 1, 4)
COEFFICIENT = arb(".33")
ANGLE_MIN = DIAGONAL-RHO
DERIVATIVE_FLOOR = arb(".001")
SINE_FACTOR = 2-8*arb(".033")**2/6
TABLE = Path(__file__).with_name("native-seam-hopf-log-pointwise-table.json")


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
    h_low = (report_low-error).max(arb(0))
    h_high = (report_high+error).min(arb(1))
    if h_low > h_high:
        numeric_low, numeric_high = arb(2), arb(-2)
    else:
        numeric_low = (2*(-2*h_high).exp()-1).lower()
        numeric_high = (2*(-2*h_low).exp()-1).upper()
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
        data.append((index, center, lo, hi, derivative_center, derivative_left, derivative_right, dot(normalized, center)/arb(2).sqrt()))

    error = COEFFICIENT*epsilon_high
    for first, second in combinations(data, 2):
        i, center, lo, hi, dc, dl, dr, diagonal_value = first
        j, other_center, other_lo, other_hi, oc, ol, oright, _ = second
        if i == j:
            if dl is not None and not ((dl > DERIVATIVE_FLOOR and ol > DERIVATIVE_FLOOR)
                                       or (dl < -DERIVATIVE_FLOOR and ol < -DERIVATIVE_FLOOR)):
                return None
            continue
        ordinary_gap = max(((1+lo)/(1+other_hi)).log(), ((1+other_lo)/(1+hi)).log())/2-2*error
        if ordinary_gap > 0:
            margin = min(margin, ordinary_gap.lower())
            continue
        if center != other_center or dc is None or oc is None:
            return None
        # Monotonic continuation to the common diagonal certifies the gap
        # for all epsilon in this cell, even the cells adjacent to zero.
        if not ((dc > 0 and dl > 0 and oc < 0 and ol < 0)
                or (dc < 0 and dl < 0 and oc > 0 and ol > 0)):
            return None
        diagonal_margin = abs(dc)*SINE_FACTOR/(2*(1+diagonal_value.max(diagonal_value*arb(".066").cos())))-COEFFICIENT
        if not diagonal_margin > 0:
            return None
        margin = min(margin, diagonal_margin.lower())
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
    rho = 4*radius
    # Bound the positive root uniformly by the angle .665. The two rational
    # gap ratios cross by that angle, even when the second is extended past
    # its zero to an algebraic expression.
    t = arb(".665").tan()
    mmax = (rho/2).upper()
    for k in range(2048):
        m = (mmax*k/2048).union(mmax*(k+1)/2048)
        M = rho-m
        c, s = M.cos(), M.sin()
        P = c+CHI*m.cos()
        Q, R = s+CHI*m.sin(), s-CHI*m.sin()
        lhs = (P+t*Q)*(c+CHI*s+(s+CHI*c)*t)
        rhs = (P+t*R)*((1+CHI)*c+(1-CHI)*s*t)
        assert lhs > rhs, (k,lhs-rhs)
    # atanh(x) <= x/(1-x^2), sin(m)<=m.
    factor = CHI*t/(rho.cos()+CHI*mmax.cos()+t*(rho/2).sin())
    upper_coefficient = factor/(1-(factor*mmax)**2)
    assert upper_coefficient < COEFFICIENT
    print("Uniform axial log coefficient upper bound", upper_coefficient)
    # Any valid first report lies in [-eta,1+eta]. Reports farther
    # out may be clipped to the extreme bins, retaining all invalid cases.
    assert COEFFICIENT*arb(".033") < arb(".1")
    # The existing planar-output frame remains valid and separates all
    # four candidates at the larger pre-gate error coefficient.
    assert ((PI/8).cos()-(PI/8).sin())/2 > 2*(2+4*COEFFICIENT)*radius
    assert (PI/8).sin() > 2*(2+4*COEFFICIENT)*radius
    assert arb(".5")+2*radius < CHI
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


def search_table():
    import numpy as np

    integers = np.array([r for r in product(range(-6, 7), repeat=3) if any(r)], dtype=int)
    t, p = np.meshgrid(np.linspace(0, np.pi, 46), np.linspace(0, 2*np.pi, 91)[:-1])
    sphere = np.column_stack((np.cos(t).ravel(), (np.sin(t)*np.cos(p)).ravel(),
                              (np.sin(t)*np.sin(p)).ravel()))
    integers = np.unique(np.concatenate([integers, np.round(10000*sphere).astype(int)]), axis=0)
    references = integers/np.linalg.norm(integers, axis=1)[:, None]
    coefficients = [(references @ a, None if b is None else references @ b)
                    for a, b, _ in SPECS]

    def best_reference(records, epsilon_high):
        if not records:
            return (1, 0, 0)
        numerical = []
        scores = np.ones(len(references))
        for index, left, right in records:
            a, b = coefficients[index]
            l, h = float(left), float(right)
            if b is None:
                lo = hi = a
                dc = dl = dr = None
            else:
                dl = -a*np.sin(l)+b*np.cos(l)
                dr = -a*np.sin(h)+b*np.cos(h)
                val0, val1 = a*np.cos(l)+b*np.sin(l), a*np.cos(h)+b*np.sin(h)
                lo, hi = np.minimum(val0, val1), np.maximum(val0, val1)
                dc = (b-a)/np.sqrt(2)
                slope_score = np.minimum(np.abs(dl), np.abs(dr))
                scores = np.where(dl*dr > 0, np.minimum(scores, slope_score-.001), -1.)
            scores = np.minimum(scores, lo+float(CHI))
            numerical.append((index, lo, hi, dc, dl, dr, references @ np.asarray(SPECS[index][2])/np.sqrt(2)))
        error = float(COEFFICIENT)*epsilon_high
        for one, two in combinations(numerical, 2):
            i, lo, hi, dc, dl, dr, diag = one
            j, olo, ohi, oc, ol, oright, _ = two
            if i == j:
                if dl is not None:
                    scores = np.where(dl*ol > 0, scores, -1.)
                continue
            ordinary = np.maximum(np.log(np.maximum(1+lo, 1e-12)/np.maximum(1+ohi,1e-12)),np.log(np.maximum(1+olo, 1e-12)/np.maximum(1+hi,1e-12)))/2-2*error
            if SPECS[i][2] == SPECS[j][2] and dc is not None and oc is not None:
                diagonal = np.where((dc*dl > 0)&(oc*ol > 0)&(dc*oc < 0),
                                    abs(dc)*float(SINE_FACTOR)/(2*np.maximum(1+np.maximum(diag,diag*np.cos(.066)),1e-12))-float(COEFFICIENT), -1.)
                ordinary = np.maximum(ordinary, diagonal)
            scores = np.minimum(scores, ordinary)
        for index in np.argsort(-scores)[:16]:
            reference = tuple(map(int, integers[index]))
            if verify_reference(reference, records, arb(str(epsilon_high))) is not None:
                return reference
        return None

    table = []

    def cover(e0, e1, y0, y1):
        records = candidates(arb(e0)/100000, arb(e1)/100000, arb(y0)/10000, arb(y1)/10000)
        reference = best_reference(records, e1/100000)
        if reference is not None:
            table.append((e0, e1, y0, y1, reference))
            return
        # Refine whichever axis has the larger initial angular uncertainty.
        assert e1-e0 > 1 or y1-y0 > 1, (e0, e1, y0, y1)
        if e1-e0 > 1 and (e1-e0)/100000 >= (y1-y0)/10000/6:
            m = (e0+e1)//2
            cover(e0, m, y0, y1)
            cover(m, e1, y0, y1)
        else:
            m = (y0+y1)//2
            cover(e0, e1, y0, m)
            cover(e0, e1, m, y1)

    for e0 in range(0, 3300, 100):
        for y0 in range(-11000, 11000, 100):
            cover(e0, e0+100, y0, y0+100)
    TABLE.write_text(json.dumps(table, separators=(",", ":")))
    prove_table(table)


if __name__ == "__main__":
    if "--search" in sys.argv:
        search_table()
    else:
        prove_table(json.loads(TABLE.read_text()))
