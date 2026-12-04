"""Exclude reset and length equality in the remaining middle-sign octant."""

from fractions import Fraction as Q
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def ball(value):
    rational = Q(value)
    return arb(rational.numerator)/rational.denominator


def interval(left, right):
    return ball(left).union(ball(right))


def unit_cosine(value):
    lower, upper = max(arb(0), value.lower()), min(arb(1), value.upper())
    if lower > upper:
        return None
    return lower.union(upper)


def circle(value):
    square = value**2
    return (1-square)/(1+square), 2*value/(1+square)


def coordinates():
    here = Path(__file__).resolve().parent
    exact = run_path(str(here / "waist-independent-return.py"))
    geometry = run_path(str(here / "waist-four-four-direct-scan.py"))["geometry"]
    clock_direction = run_path(str(here / "waist-four-five-fixed-four.py"))["clock_direction"]
    dot, cross = exact["dot"], exact["cross"]
    order, mounting = Q(3, 14), -1
    start, end, (incoming, target_incoming) = geometry(order, mounting, exact["core"])
    target, cosines = exact["return_path"](start, end, target_incoming, Q(615, 748), -1, Q(4, 5))
    transported = exact["transport"](target, incoming)
    clock = clock_direction(start, end, target_incoming, order, mounting, exact["core"])
    angular = cross(start, incoming)
    terminal = cross(end, transported)
    assert 0 < dot(clock, start) < Q(4, 3)*dot(clock, angular)
    assert 0 < dot(clock, end) < Q(4, 3)*dot(clock, transported)
    assert min(-dot(start, terminal), dot(angular, terminal), -dot(incoming, terminal)) > Q(1, 4)
    frame = start, angular, incoming
    local = [tuple(ball(dot(axis, vector)) for axis in frame) for vector in (end, transported, terminal)]
    return local, ball(prod(cosines)), sum(ball(value).acos() for value in cosines)


def exclude(box, frames, target_reset, target_length):
    a, b, c = (interval(*axis) for axis in box)
    ca, sa = circle(a)
    cb, sb = circle(b)
    cc, sc = circle(c)
    first_projections = [ca*x-sa*y for x, y, _ in frames]
    normal_projections = [-sc*first-cc*vector[2]
                          for first, vector in zip(first_projections, frames)]
    d, p, n = normal_projections
    middle_cosine = -cb*p-sb*d
    m = cb*d-sb*p
    if middle_cosine <= 0 or m <= 0:
        return True
    square = m**2+n**2
    lower, upper = max(ball(Q(1, 16)), square.lower()), min(arb(1), square.upper())
    if lower > upper:
        return True
    normalization = lower.union(upper).sqrt()
    if not normalization > 0:
        return False
    second_d, second_p = (
        cc*first-sc*vector[2] for first, vector in zip(first_projections[:2], frames[:2])
    )
    third_cosine = (cb*second_p+sb*second_d)/normalization
    if third_cosine <= 0:
        return True
    cosines = [unit_cosine(value) for value in (
        ca, cc, third_cosine, middle_cosine, m/normalization, cb
    )]
    if any(value is None for value in cosines):
        return True
    if not prod(cosines).overlaps(target_reset):
        return True
    shortest = sum(min(arb(1), value.upper()).acos() for value in cosines)
    longest = sum(max(arb(0), value.lower()).acos() for value in cosines)
    return shortest > target_length or longest < target_length


if __name__ == "__main__":
    ctx.prec = 96
    frames, target_reset, target_length = coordinates()
    zero, half, one = Q(0), Q(1, 2), Q(1)
    remaining = [((zero, half), (zero, half), (zero, one))]
    subdivisions = 0
    while remaining:
        box = remaining.pop()
        if exclude(box, frames, target_reset, target_length):
            continue
        axis = max(range(3), key=lambda index: box[index][1]-box[index][0])
        left, right = box[axis]
        assert right-left > Q(1, 2**18), box
        middle = (left+right)/2
        for subinterval in ((left, middle), (middle, right)):
            remaining.append((*box[:axis], subinterval, *box[axis+1:]))
        subdivisions += 1
    print(f"Excluded the entire remaining octant by reset and length after {subdivisions} subdivisions.")
