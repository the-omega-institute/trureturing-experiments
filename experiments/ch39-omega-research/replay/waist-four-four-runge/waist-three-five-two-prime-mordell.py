"""Check the 19/59 Mordell–Weil compatibility obstruction for 3+5."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

from flint import fmpz


HERE = Path(__file__).resolve().parent
SCREEN = run_path(str(HERE / "waist-three-five-joint-target-residues.py"))
CURVE_ARITHMETIC = run_path(str(HERE / "waist-equal-length-closure.py"))
reduced_add = CURVE_ARITHMETIC["reduced_add"]
circle_residues = run_path(str(HERE / "waist-four-four-real-ratio-sieve.py"))["circle_residues"]
ORDER, MOUNTING = Q(3, 14), 1
BASE, NORMAL = 1025, 336
B, C = BASE**2, BASE**2 - NORMAL**2
CURVE = (-B-C, B*C, 0)


def residue(value, prime):
    return value.numerator * pow(value.denominator, -1, prime) % prime


def reduce_point(point, prime):
    if point is None or point[0].denominator % prime == 0:
        return None
    return tuple(residue(value, prime) for value in point)


def modular_points(prime):
    roots = {}
    for y in range(prime):
        roots.setdefault(y*y % prime, []).append(y)
    return [None, *((x, y) for x in range(prime)
                    for y in roots.get(x*(x-B)*(x-C) % prime, ()))]


def multiples(point, prime):
    values = [None]
    while (next_point := reduced_add(values[-1], point, CURVE, prime)) is not None:
        values.append(next_point)
    return values


def good_prime(prime):
    return bool(B*C*(B-C) % prime) and prime > 2


def ensure_saturation(p, seed, torsion):
    for prime in range(3, 2500, 2):
        if not good_prime(prime) or not fmpz(prime).is_prime():
            continue
        points = modular_points(prime)
        if len(points) % p:
            continue
        local_torsion = [reduce_point(point, prime) for point in torsion]
        local_seed = reduce_point(seed, prime)
        scaled = set()
        for point in points:
            value = None
            for _ in range(p):
                value = reduced_add(value, point, CURVE, prime)
            scaled.add(value)
        if all(reduced_add(local_seed, point, CURVE, prime) not in scaled
               for point in local_torsion):
            return prime
    raise ValueError(f"No saturation witness found for {p}")


def screen_target_halves(prime, h, w, seed, seed_mark, target_signs):
    screened = SCREEN["screen"](ORDER, MOUNTING, 1, prime, target_signs=target_signs)
    h, w = residue(h, prime), residue(w, prime)
    seed_x, seed_y = reduce_point(seed, prime)
    seed_roots = tuple(residue(value, prime) for value in seed_mark)
    doubles = {}
    for point in modular_points(prime):
        double = reduced_add(point, point, CURVE, prime)
        doubles.setdefault(double, []).append(point)
    halves = set()
    for index, (cosine, sine) in enumerate(circle_residues(prime)):
        k, ell = (cosine*h+sine*w) % prime, (-sine*h+cosine*w) % prime
        for last in range(prime):
            if (BASE**2*(last*last+ell*ell)-B) % prime:
                continue
            if last and not screened.get((index, last), False):
                continue
            x, y = B*ell**2 % prime, BASE**3*ell*last*k % prime
            difference = reduced_add((x, y), (seed_x, -seed_y % prime), CURVE, prime)
            marked_roots = BASE*ell % prime, BASE*last % prime, BASE*k % prime
            if 0 in seed_roots:
                halves.update(doubles.get(difference, ()))
                continue
            if difference is None:
                # At the pole of the secant slope, opposite root signs
                # cancel exactly in the coordinate x_half - e.
                signs = tuple(value*pow(base_value, -1, prime) % prime
                              for value, base_value in zip(marked_roots, seed_roots))
                assert all(sign in (1, prime-1) for sign in signs)
                positive = [e for e, sign in zip((0, B, C), signs) if sign == 1]
                assert len(positive) in (1, 3)
                half = None if len(positive) == 3 else (positive[0] % prime, 0)
                assert half in doubles.get(None, ())
                halves.add(half)
                continue
            if x == seed_x:
                # The secant reduces to the tangent at -seed.
                slope = ((3*x*x-2*(B+C)*x+B*C)*pow(y-seed_y, -1, prime)) % prime
            else:
                slope = (y+seed_y)*pow(x-seed_x, -1, prime) % prime
            first, second, third = marked_roots
            roots = tuple((slope*value - sign*other_product)*pow(base_value, -1, prime) % prime
                          for value, other_product, sign, base_value in zip(
                              marked_roots, (second*third, first*third, first*second),
                              (1, -1, -1), seed_roots
                          ))
            a, b, c = roots
            diff_x, diff_y = difference
            assert a*b*c % prime == -diff_y % prime
            assert all(root**2 % prime == (diff_x-e) % prime
                       for root, e in zip(roots, (0, B, C)))
            cross_sum = a*b+b*c+c*a
            half = (diff_x+cross_sum) % prime, (-diff_y-(a+b+c)*cross_sum) % prime
            assert half in doubles.get(difference, ())
            halves.add(half)
    return halves




def exact_marked_halves(prime, h, w, seed, seed_marks):
    h, w = residue(h, prime), residue(w, prime)
    x0, y0 = reduce_point(seed, prime)
    seed_roots = tuple(residue(value, prime) for value in seed_marks)
    roots = 0, B, C
    result = {}
    for index, (cosine, sine) in enumerate(circle_residues(prime)):
        k, ell = (cosine*h+sine*w)%prime, (-sine*h+cosine*w)%prime
        for last in range(prime):
            if (last*last+ell*ell-1)%prime:
                continue
            assert last
            a, b, c = BASE*ell%prime, BASE*last%prime, BASE*k%prime
            x, y = a*a%prime, a*b*c%prime
            difference = reduced_add((x,y), (x0,-y0%prime), CURVE, prime)
            if (x,y) == (x0,y0):
                positive = [root for mark,seed_mark,root in zip((a,b,c),seed_roots,roots,strict=True)
                            if mark == seed_mark]
                assert len(positive) in (1,3)
                half = None if len(positive) == 3 else (positive[0]%prime,0)
            else:
                if x == x0:
                    assert y == -y0%prime
                    slope = (3*x*x-2*(B+C)*x+B*C)*pow(2*y,-1,prime)%prime
                else:
                    slope = (y+y0)*pow(x-x0,-1,prime)%prime
                r1,r2,r3 = (value*pow(seed_mark,-1,prime)%prime for value,seed_mark in zip(
                    (slope*a-b*c,slope*b+a*c,slope*c+a*b),seed_roots,strict=True))
                dx,dy = difference
                cross_sum = r1*r2+r2*r3+r3*r1
                half = (dx+cross_sum)%prime, (-dy-(r1+r2+r3)*cross_sum)%prime
            assert reduced_add(half,half,CURVE,prime) == difference
            result[(index,last)] = half
    assert len(result) == len(set(result.values())) == len(modular_points(prime))
    return result


def excluded_59_labels(h,w,seed,marks,powers,shifts,allowed):
    compatible = set()
    for exponent in range(len(powers[59])):
        for left_shift,right_shift in zip(shifts[19],shifts[59],strict=True):
            point_19 = reduced_add(powers[19][exponent%len(powers[19])],left_shift,CURVE,19)
            if point_19 in allowed:
                point_59 = reduced_add(powers[59][exponent],right_shift,CURVE,59)
                compatible.add(point_59)
    marks_59 = exact_marked_halves(59,h,w,seed,marks)
    return {label for label,half in marks_59.items() if half not in compatible}


def main():
    exact = SCREEN["EXACT"]
    start, end, (_, incoming) = SCREEN["GEOMETRY"](ORDER, MOUNTING, exact["core"])
    dot, cross = SCREEN["DOT"], SCREEN["CROSS"]
    h, w = dot(start, end), dot(cross(start, incoming), end)
    assert (h, w, dot(end, incoming)) == (Q(748, 1025), Q(3, 5), Q(336, 1025))
    control, radius = Q(-8, 25), Q(84, 205)
    cosine, sine = exact["cosine_sine"](control)
    k, ell = cosine*h+sine*w, -sine*h+cosine*w
    seed = B*ell**2, BASE**3*ell*radius*k
    marks = BASE*ell, BASE*radius, BASE*k
    assert seed == (874225, 98960400) and marks == (935, 420, 252)
    assert (residue(control, 59), residue(radius, 59)) == (28, 3)
    path, _ = exact["return_path"](start, end, incoming, -control, -1, radius)
    clock = run_path(str(HERE / "waist-four-five-fixed-four.py"))["clock_direction"](
        start, end, incoming, ORDER, MOUNTING, exact["core"])
    assert dot(clock, clock) == 1 and all(0 < dot(clock, vertex) < 1 for vertex in path)
    assert all(dot(clock, cross(left, right)) for left, right in zip(path[:-1], path[1:], strict=True))

    rational_add = run_path(str(HERE / "waist-pinned-genus-one.py"))["add_rational"]
    order_two = Q(0), Q(0)
    order_four = Q(BASE*(BASE+NORMAL)), Q(NORMAL*BASE*(BASE+NORMAL))
    double = rational_add(order_four, order_four, CURVE)
    assert double == (B, 0)
    multiples_four = order_four, double, (order_four[0], -order_four[1])
    torsion = (None, *multiples_four, order_two,
               *(rational_add(order_two, point, CURVE) for point in multiples_four))
    assert len(set(torsion)) == 8 and seed not in torsion
    for prime, expected in ((11,16),(19,16),(23,24),(59,48)):
        assert good_prime(prime) and len(modular_points(prime)) == expected
    assert ensure_saturation(2, seed, torsion) == 19
    assert ensure_saturation(3, seed, torsion) == 23

    target_signs = ((-1,1,1),(1,1,1),(1,1,-1))
    allowed = {(0,0),(2,13),(3,0),(7,4),(7,15),(11,5),(16,2),(18,7)}
    for signs in target_signs:
        assert screen_target_halves(19,h,w,seed,marks,signs) == allowed
        assert SCREEN["screen"](ORDER,MOUNTING,1,59,target_class=(28,3),target_signs=signs) == {
            (28,3): True}
    powers = {prime: multiples(reduce_point(seed,prime),prime) for prime in (19,59)}
    shifts = {prime: [reduce_point(point,prime) for point in torsion] for prime in (19,59)}
    assert len(powers[59]) == 24 and len(powers[19]) == 8
    kernel = [(n,j) for n in range(24) for j in range(len(torsion))
              if reduced_add(powers[59][n],shifts[59][j],CURVE,59) is None]
    assert kernel == [(0,0),(6,3),(12,2),(18,1)]
    image = [reduced_add(powers[19][n%8],shifts[19][j],CURVE,19) for n,j in kernel]
    assert image == [None,(1,0),None,(1,0)] and not (set(image)&allowed)
    excluded = excluded_59_labels(h,w,seed,marks,powers,shifts,allowed)
    required = {
        0:11, 2:15, 6:14, 23:17, 24:5, 27:5, 28:3, 29:15, 40:3, 41:17, 49:14, 59:11
    }
    assert excluded == {(control,signed_r) for control,r in required.items()
                        for signed_r in (r,59-r)}
    for signs in target_signs:
        local = SCREEN["screen"](ORDER,MOUNTING,1,59,target_signs=signs)
        assert all(local[label] for label in excluded)
    print(f"Excluded {len(excluded)} of the 48 target classes through rational compatibility.")
    print("Each excluded class passes the standalone 59 reply test for every physical sign triple.")
    print("Target (28,3) at 59 has a local reply residue for every physical sign triple.")
    print("Its globally compatible marked halves reduce at 19 only to O and (1,0).")
    print("Neither reduction survives the local necessary match at 19.")


if __name__ == "__main__":
    main()
