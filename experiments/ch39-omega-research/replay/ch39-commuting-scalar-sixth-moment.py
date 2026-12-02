"""Exact certificate for one multidegree of the 19-site sixth spectral moment."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd, isqrt


RADIUS_SQUARED = 867
POLE = (17, 17, 17)
OUTER = (1, 5, 29)
INNER = (13, 13, 23)
ORDERED_WORD = (724, 804, 296, 224, 504, 296)
PROTOTYPE_WORD = (724, 804, 296, 504, 224, 296)
PUBLISHED_LOOP = (0, 7, 2, 9, 12, 13)
ORBIT_COUNTS = Counter({OUTER: 2, INNER: 1, (7, 17, 23): 2, (11, 11, 25): 1})
RAY_R = (9782883, 851122)
RAY_S = (12459, 374)
RADICAND = 155646309
R_SCALE = 793
MEAN_NUMERATOR = 9815251
FLAVOR_BAND = Fraction("0.98880716"), Fraction("0.98883777")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def primitive(real, imag):
    common = gcd(real, imag)
    return real // common, imag // common


def edge_ray(left, right):
    det = sum(POLE[i] * (left[(i + 1) % 3] * right[(i + 2) % 3]
                         - left[(i + 2) % 3] * right[(i + 1) % 3]) for i in range(3))
    real = 51 * (RADIUS_SQUARED + dot(POLE, left) + dot(left, right) + dot(right, POLE))
    return primitive(real, -det)


def multiply(left, right):
    a, b = left
    c, d = right
    return primitive(a*c - 3*b*d, a*d + b*c)


def shell_graph():
    # Match the published ordering, which fixes the positive clock orientation.
    outer = sorted(set(permutations(OUTER)))
    inner = sorted(set(permutations(INNER)))
    points = {point for point in product(range(30), repeat=3)
              if dot(point, point) == RADIUS_SQUARED}
    sites = outer + inner + sorted(points.difference(outer, inner))
    require(len(sites) == 19, "shell size")
    edges = defaultdict(list)
    graph_size = 0
    for i, j in combinations(range(len(sites)), 2):
        color = 2 * (RADIUS_SQUARED - dot(sites[i], sites[j]))
        graph_size += color <= 804
        if color in ORDERED_WORD or color == 32:
            real, imag = edge_ray(sites[i], sites[j])
            edges[i, color].append((j, 1, (real, imag)))
            edges[j, color].append((i, -1, (real, -imag)))
    require(graph_size == 135, "published edge cutoff")
    return sites, edges


def closed_walks(edges, word, path, ray=(1, 0), clock=(0, 0)):
    if not word:
        if path[-1] == path[0]:
            yield path[:-1], ray, clock
        return
    color, *rest = word
    a, b = clock
    for target, direction, edge in edges.get((path[-1], color), ()):
        next_clock = a + direction * (color == 724), b + direction * (color == 804)
        yield from closed_walks(edges, rest, (*path, target), multiply(ray, edge), next_clock)


def certify_walks(sites, edges, words):
    counts = Counter()
    per_word = Counter()
    ordered = defaultdict(Counter)
    published_orbit = {
        tuple(sites.index(tuple(sites[i][axis] for axis in order)) for i in PUBLISHED_LOOP)
        for order in permutations(range(3))
    }
    published = Counter()
    for word in sorted(words):
        for start in range(len(sites)):
            for vertices, (real, imag), clock in closed_walks(edges, word, (start,)):
                require(len(set(vertices)) == 6, "simple six-cycle")
                require(Counter(tuple(sorted(sites[i])) for i in vertices) == ORBIT_COUNTS,
                        "common vertex orbit multiset")
                counts[clock, real, imag] += 1
                per_word[word] += 1
                if word in (ORDERED_WORD, PROTOTYPE_WORD):
                    ordered[word][clock, real, imag] += 1
                if word == ORDERED_WORD and vertices in published_orbit:
                    published[clock, real, imag] += 1

    expected = Counter({(clock, real, sign*imag): count
                        for clock in ((1, -1), (-1, 1))
                        for (real, imag), count in ((RAY_R, 36), (RAY_S, 18))
                        for sign in (-1, 1)})
    require(counts == expected, "phase and clock counts")
    require(Counter(per_word.values()) == {6: 12, 12: 12}, "orders with closed walks")
    positive_r = Counter({((1, -1), RAY_R[0], sign*RAY_R[1]): 3 for sign in (-1, 1)})
    positive_s = Counter({((1, -1), RAY_S[0], sign*RAY_S[1]): 3 for sign in (-1, 1)})
    require(len(published_orbit) == 6 and published == positive_r, "published ordered orbit")
    require(ordered[ORDERED_WORD] == positive_r + positive_s, "all paths of the published color order")
    require(ordered[PROTOTYPE_WORD] == positive_r, "prototype color order")
    print(f"color orders={len(words)}, nonempty={len(per_word)}, rooted directed walks={counts.total()}")
    for (clock, real, imag), count in sorted(counts.items()):
        print(f"clock={clock}, phase ray=({real}, {imag}), count={count}")
    print("published loop orbit: 6 R walks; its full color order: 6 R and 6 S walks")
    print("prototype color order: 6 R walks; all specified walks use clock (1, -1)")
    print("vertex orbit counts:", sorted(ORBIT_COUNTS.items()))


def certify_determinant(sites, edges, words):
    # A 2-cycle uses a color twice, so it must take both copies of color 296.
    residual = Counter(ORDERED_WORD) - Counter((296, 296))
    require(all(count == 1 for count in residual.values()), "remaining colors after a 2-cycle")
    triangles = {word[:3] for word in words}
    quadrilaterals = set(permutations(residual))
    for candidates in (triangles, quadrilaterals):
        for word in sorted(candidates):
            for start in range(len(sites)):
                require(next(closed_walks(edges, word, (start,)), None) is None,
                        "short cycle compatible with a disconnected cover")
    print("determinant covers (2+4, 3+3, 2+2+2): 0, 0, 0")


def cosine_bounds(turns):
    # The cosine is decreasing over these positive arguments below one radian.
    lo = 2 * Fraction("3.14159265") * turns
    hi = 2 * Fraction("3.14159266") * turns
    require(0 < lo < hi < 1, "Taylor argument")
    lower = 1 - hi**2/2 + hi**4/24 - hi**6/720
    upper = 1 - lo**2/2 + lo**4/24
    return lower, upper


def decimal_box(a, b, radicand, places):
    """Enclose positive a/(b sqrt(radicand)) using integer square roots."""
    scale = 10**places
    square_num, square_den = (a * scale)**2, b*b*radicand
    lower = isqrt(square_num // square_den)
    upper = lower + 1
    require(lower**2 * square_den < square_num < upper**2 * square_den, "strict decimal box")
    print(f"  ({lower // scale}.{lower % scale:0{places}d}, "
          f"{upper // scale}.{upper % scale:0{places}d})")
    return Fraction(lower, scale), Fraction(upper, scale)


def certify_amplitude(sites, edges):
    for (real, imag), scale in ((RAY_R, R_SCALE), (RAY_S, 1)):
        require(real**2 + 3*imag**2 == scale**2 * RADICAND, "phase norm")
    require(2*RAY_R[0] + R_SCALE*RAY_S[0] == 3*MEAN_NUMERATOR, "weighted numerator")
    print("R = 9782883/(793 sqrt(155646309))")
    r_low, r_high = decimal_box(RAY_R[0], R_SCALE, RADICAND, 14)
    print("S = 12459/sqrt(155646309)")
    decimal_box(RAY_S[0], 1, RADICAND, 14)
    print("(2R+S)/3 = 9815251/(793 sqrt(155646309))")
    mean_low, _ = decimal_box(MEAN_NUMERATOR, R_SCALE, RADICAND, 14)

    band_lo, band_hi = FLAVOR_BAND
    faces = Counter((clock, ray) for start in range(len(sites))
                    for _, ray, clock in closed_walks(edges, (724, 804, 32), (start,)))
    require(faces == {((1, -1), (816, -23)): 3, ((1, -1), (816, 23)): 3},
            "native face amplitude is real")
    require(Fraction(816**2, 816**2 + 3*23**2) == Fraction(221952, 222481),
            "squared native face amplitude")
    arc_lo = Fraction("0.02380213024")
    arc_hi = Fraction("0.02383476954")
    require(band_lo < cosine_bounds(arc_hi)[0] and cosine_bounds(arc_lo)[1] < band_hi,
            "outer necessary amplitude interval from the published flavor arc")
    require(band_lo < r_low < r_high < band_hi, "ordered amplitude in the necessary band")
    require(mean_low - band_hi > Fraction("0.00326990"), "strict unordered amplitude gap")
    near_zero_cosine = 1 - (2 * Fraction("3.14159266") * Fraction("1e-7"))**2 / 2
    require(mean_low * near_zero_cosine > band_hi, "uniform readout separation on |d| <= 1e-7")
    print("necessary band (0.98880716, 0.98883777), amplitude gap > 0.00326990")
    print("uniform separation on |d| <= 1e-7 turns")


def main():
    sites, edges = shell_graph()
    words = set(permutations(ORDERED_WORD))
    require(len(words) == 360, "commuting monomial color orders")
    certify_walks(sites, edges, words)
    certify_determinant(sites, edges, words)
    certify_amplitude(sites, edges)


if __name__ == "__main__":
    main()
