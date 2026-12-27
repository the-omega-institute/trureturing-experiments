"""Check program for strip-row-fault-window.md (standard library only)."""
from fractions import Fraction as F

from exact_tools import a_interval, binary_word, check, finish, floor_a, mul, sub

a = a_interval()


def dist_to_integer(k):
    """Enclosure of the distance from k*a to the nearest integer (k > 0)."""
    x = mul(k, a)
    low = x[0].__floor__()
    f = sub(x, low)
    return f if f[1] < F(1, 2) else sub(1, f)


def ceil_ratio(d):
    """ceil(a / d) for an interval d."""
    low, high = a[0] / d[1], a[1] / d[0]
    r = -((-low).__floor__())
    assert r == -((-high).__floor__())
    return r


first = {}
r_of = {}
for p in range(1, 496):
    d = dist_to_integer(p)
    assert p == 1 or d[1] < a[0] or d[0] > a[1]
    if p == 1 or d[0] > a[1]:   # for p = 1 the distance is a itself
        d = dist_to_integer(2 * p)
    r_of[p] = 1 if d[0] > a[1] else ceil_ratio(d)
    first[p] = 2 * p * r_of[p]
top = sorted(((n, p) for p, n in first.items()), reverse=True)[:3]
check("largest values of 2 p r_p, with p", top, [(242048, 248), (62352, 433), (25160, 370)])

# direct sliding count: at most r_p letters M among 2 r_p consecutive terms of a residue class
ok = True
for p in range(1, 496):
    L = 2 * r_of[p]
    terms = 3 * L + 400
    bits = [floor_a(j * p + 1) - floor_a(j * p) for j in range(terms + L)]
    count = sum(bits[:L])
    ok &= count <= r_of[p]
    for j in range(terms):
        count += bits[j + L] - bits[j]
        ok &= count <= r_of[p]
check("sliding counts along 3 r-windows of every class, p = 1..495", ok)
check("496a - 63 = a^4", mul(mul(a, a), mul(a, a))[0] <= sub(mul(496, a), 63)[1]
      and sub(mul(496, a), 63)[0] <= mul(mul(a, a), mul(a, a))[1] and (496 * 4 - 63) == 1921
      and (1921, 496) == (31 * 31 + 64 * 15, 2 * 31 * 8))


# --- the witness of length 242047 ---
def half_floor(i):
    # floor(i a + 1/2) = floor((floor(2 i a) + 1) / 2)
    return (floor_a(2 * i) + 1) // 2


N = 242047
word = "".join(str(half_floor(i + 1) - half_floor(i)) for i in range(N))
check("letters M in the witness", word.count("1"), 30744)


def fit(w, p):
    classes = [w[j::p] for j in range(p)]
    cost = sum(min(c.count("1"), c.count("0")) for c in classes)
    return cost, [(j, c.count("1"), len(c)) for j, c in enumerate(classes) if 2 * c.count("1") > len(c)]


check("p = 248: changes needed, classes with majority M", fit(word, 248), (30743, [(247, 488, 975)]))
language = binary_word(7)
check("the witness occurs in the seventh iterate of S, at", language.find(word), 226675)
check("floor(242047 a), floor(242048 a)", (floor_a(242047), floor_a(242048)), (30744, 30744))
finish()
