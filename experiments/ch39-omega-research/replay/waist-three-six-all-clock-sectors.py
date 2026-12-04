"""Enclose all real control sectors of fixed reflected waist targets."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
OCTANT = run_path(str(HERE / "waist-three-six-octant-exclusion.py"))
ball, unit_cosine = (
    OCTANT[name] for name in ("ball", "unit_cosine")
)


@lru_cache(maxsize=65536)
def signed_circle(lower, upper):
    assert lower*upper >= 0
    assert -1 <= lower <= upper <= 1
    def cos(t):
        return (1-t*t)/(1+t*t)
    def sin(t):
        return 2*t/(1+t*t)
    return (ball(cos(lower)).union(ball(cos(upper))),
            ball(sin(lower)).union(ball(sin(upper))),
            2*ball(min(abs(lower), abs(upper))).atan().lower().union(
                ball(max(abs(lower), abs(upper))).atan().upper()))


def target_geometry(target_index):
    model = run_path(str(HERE / "waist-independent-return.py"))
    geometry = run_path(str(HERE / "waist-four-four-direct-scan.py"))["geometry"]
    clock_direction = run_path(str(HERE / "waist-four-five-fixed-four.py"))["clock_direction"]
    cases = run_path(str(HERE / "waist-three-five-fixed-scan.py"))["CASES"]
    dot, cross = model["dot"], model["cross"]
    order, mounting, angle, orientation, last = cases[target_index//2]
    start, end, (three, one) = geometry(order, mounting, model["core"])
    if target_index % 2 == 0:
        departure, incoming = one, three
    else:
        departure, incoming = three, one
        angle, orientation, last = Q(35, 86), 1, Q(2784, 3145)
    path, cosines = model["return_path"](start, end, departure, angle, orientation, last)
    assert prod(cosines) > Q(1, 8)
    transported = model["transport"](path, incoming)
    terminal = cross(end, transported)
    clock = clock_direction(start, end, one, order, mounting, model["core"])
    assert dot(clock, clock) == 1
    assert all(dot(clock, vertex) > 0 for vertex in path)
    return model, path, cosines, incoming, transported, terminal, clock


def clock_coordinates(target_index):
    model, path, cosines, incoming, transported, terminal, clock = target_geometry(target_index)
    start, end = path[0], path[-1]
    dot, cross = model["dot"], model["cross"]
    frame = start, cross(start, incoming), incoming
    local = tuple(ball(dot(clock, axis)) for axis in frame)
    vectors = end, transported, terminal
    frames = [tuple(ball(dot(axis, vector)) for axis in frame) for vector in vectors]
    projections = [ball(dot(clock, vector)) for vector in vectors]
    bounds = (
        clock_bounds(dot(clock, start), dot(clock, frame[1])),
        clock_bounds(dot(clock, end), -dot(clock, transported)),
        (-Q(1), Q(1)),
    )
    reset = ball(prod(cosines))
    length = sum(ball(cosine).acos() for cosine in cosines)
    return (frames, reset, length, local, projections), bounds


def clock_bounds(reference, tangent):
    if 0 < reference < Q(4, 3)*tangent:
        return -Q(1, 2), Q(1)
    if 0 < reference < -Q(4, 3)*tangent:
        return -Q(1), Q(1, 2)
    return -Q(1), Q(1)


def exclude(box, sign, data):
    frames, reset, length, clock, (clock_d, clock_p, clock_h) = data
    ca, sa, angle_a = signed_circle(*box[0])
    cb, sb, angle_b = signed_circle(*box[1])
    cc, sc, angle_c = signed_circle(*box[2])
    outer_length = angle_a+angle_b+angle_c
    first_clock = ca*clock[0]+sa*clock[1]
    vertex_clock = cc*first_clock-sc*clock[2]
    last_clock = cb*clock_d-sb*clock_p
    if first_clock <= 0 or vertex_clock <= 0 or last_clock <= 0:
        return True

    first_projections = [ca*x+sa*y for x, y, _ in frames]
    d, p, n = [-sc*first-cc*vector[2] for first, vector in zip(first_projections, frames)]
    middle = -cb*p-sb*d
    m = cb*d-sb*p
    if middle <= 0 or sign*m <= 0 or middle > 1:
        return True
    v_d, v_p, v_h = [cc*first-sc*vector[2]
                     for first, vector in zip(first_projections, frames)]
    third_numerator = sign*(cb*v_p+sb*v_d)
    if third_numerator <= 0:
        return True

    # The third and fifth tangents share the line perpendicular to U and L.
    # Eliminating their lengths via the fixed reset avoids division by q.
    outer_reset = ca*cc*cb
    if outer_reset < reset or outer_length > length:
        return True
    cosine_product = None
    if outer_reset > 0:
        middle_reset = reset/outer_reset
        lower = max(middle.lower(), middle_reset.lower())
        upper = min(middle.upper(), arb(1))
        if lower > upper:
            return True
        bounded_middle = lower.union(upper)
        if bounded_middle > 0:
            cos_product = middle_reset/bounded_middle
            sine_product = abs(cb*v_d-sb*v_p-middle_reset)
            if cos_product+sine_product > 1:
                return True
            total_cosine = cos_product-sine_product
            low_cosine = max(arb(-1), total_cosine.lower())
            high_cosine = min(arb(1), total_cosine.upper())
            if low_cosine > high_cosine:
                return True
            shortest = outer_length+upper.acos()+high_cosine.acos()
            longest = outer_length+lower.acos()+low_cosine.acos()
            if shortest > length or longest < length:
                return True
            cosine_product = cos_product

    square = m**2+n**2
    orthogonal_square = 1-middle**2
    if not square.overlaps(orthogonal_square):
        return True
    lower = max(arb(0), square.lower(), orthogonal_square.lower())
    upper = min(arb(1), square.upper(), orthogonal_square.upper())
    if lower > upper:
        return True
    square = lower.union(upper)
    if not (outer_reset*middle*third_numerator*sign*m-reset*square).contains(0):
        return True
    q = lower.sqrt().union(upper.sqrt())
    if len(box) == 4:
        M, N, _ = signed_circle(*box[3])
        if not (q*M).overlaps(sign*m) or not (q*N).overlaps(sign*n):
            return True
    elif not q > 0:
        return None
    else:
        M, N = sign*m/q, sign*n/q

    # These two recovery formulas have regular limits at q=0.
    fifth_clock = M*last_clock+N*clock_h
    third_clock = middle*fifth_clock+sign*q*(cb*clock_p+sb*clock_d)
    if fifth_clock <= 0 or third_clock <= 0:
        return True
    dot_w = cb*v_d-sb*v_p
    dot_f = M*dot_w+N*v_h
    third = third_numerator/q if len(box) == 3 else middle*dot_f+q*third_numerator
    if cosine_product is not None:
        if not (M*third).overlaps(cosine_product):
            return True
        if M < cosine_product or third < cosine_product:
            return True
    cosines = [unit_cosine(value) for value in (third, middle, M)]
    if any(value is None for value in cosines) or not (outer_reset*prod(cosines)).overlaps(reset):
        return True
    sines = [unit_cosine(value) for value in (abs(N*dot_w-M*v_h), q, abs(N))]
    if any(value is None for value in sines):
        return True
    shortest = outer_length+sum(max(min(arb(1), cosine.upper()).acos().lower(),
                                    max(arb(0), sine.lower()).asin().lower())
                                for cosine, sine in zip(cosines, sines))
    longest = outer_length+sum(min(max(arb(0), cosine.lower()).acos().upper(),
                                   min(arb(1), sine.upper()).asin().upper())
                               for cosine, sine in zip(cosines, sines))
    return shortest > length or longest < length


def replay(target_index, projective, sector):
    data, bounds = clock_coordinates(target_index)
    zero, one = Q(0), Q(1)
    cases = [sector] if sector else product((-1, 1), repeat=4)
    failures = 0
    for a, b, c, sign in cases:
        initial = tuple((low, zero) if s < 0 else (zero, high)
                        for (low, high), s in zip(bounds, (a, b, c)))
        remaining = [list(initial)]
        subdivisions = 0
        unresolved = None
        while remaining:
            box = remaining.pop()
            excluded = exclude(box, sign, data)
            if excluded:
                continue
            axis = max(range(len(box)), key=lambda index: box[index][1]-box[index][0])
            left, right = box[axis]
            if projective and excluded is None and right-left <= Q(1, 128):
                remaining.extend(([*box, (-one, zero)], [*box, (zero, one)]))
                continue
            limit = Q(1, 2**18) if projective else Q(1, 256)
            if right-left <= limit:
                unresolved = box
                break
            middle = (left+right)/2
            for subinterval in ((left, middle), (middle, right)):
                remaining.append((*box[:axis], subinterval, *box[axis+1:]))
            subdivisions += 1
        if unresolved:
            print(target_index, (a, b, c, sign), "first unresolved interval", unresolved, flush=True)
            failures += 1
        else:
            print(target_index, (a, b, c, sign), subdivisions,
                  "subdivisions and 0 unresolved intervals", flush=True)
    return failures


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=int, choices=range(8))
    parser.add_argument("--regular", action="store_true")
    parser.add_argument("sector", type=int, nargs="*")
    args = parser.parse_args()
    if args.sector and (len(args.sector) != 4 or any(abs(s) != 1 for s in args.sector)):
        parser.error("a sector requires four signs")
    ctx.prec = 96
    targets = (0, 1, 2, 3, 5, 7) if args.target is None else (args.target,)
    failures = sum(replay(target, not args.regular, args.sector) for target in targets)
    if not args.regular:
        assert failures == 0, f"{failures} sectors contain unresolved intervals"
