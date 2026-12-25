"""Two added labels and the exact Haar sixth moment (Appendix A, native Haar moments).

Labels are unit quaternions.  The eight original labels are (1 +-i +-j +-k)/2.  An address (a, b)
ends on the ray of a * conj(b).  A law p on addresses realises the Haar sixth moment when, for
each of the 84 exponent tuples m with |m| = 6,
    sum_{a,b} p(a, b) * prod_j (a conj b)_j^{m_j} = H_m .
A label is stored as an integer vector q; the unit quaternion is q / sqrt(N(q)).  Degree-six
monomials of the unit vector equal q^m / N(q)^3, so every computation below is exact.  The label
is a rational unit quaternion exactly when N(q) is a perfect square.

Part 1.  g = (1 + i)/sqrt 2 and h = (1 + j)/sqrt 2 (norms 2, not rational): the 100 addresses end
on 24 rays, and the symmetric law that gives every ray mass 1/24 satisfies all 84 equations.
Part 2.  Controls for the solvability test of Part 3: the eight original labels alone fail, the
four rational labels of the appendix pass.
Part 3.  For every pair of rational unit quaternions with common denominator at most D, the
target vector is not in the span of the moment vectors of the rays reached by the ten labels.
This excludes every real, possibly signed and non-symmetric, address law for such a pair.

Run with Python and python-flint 0.9.0:
    python two-label-sixth-moment-certificate.py [D [processes]]
Defaults D = 16 and one process (about 25 minutes; D = 10 takes about two minutes)."""
import sys
from fractions import Fraction
from itertools import permutations, product
from math import factorial, gcd, isqrt
from multiprocessing import Pool

from flint import fmpz_mat

MONO = [m for m in product(range(7), repeat=4) if sum(m) == 6]


def haar(m):
    if any(e % 2 for e in m):
        return Fraction(0)
    num = 1
    den = 4**3 * factorial(4)
    for e in m:
        num *= factorial(e)
        den *= factorial(e // 2)
    return Fraction(num, den)


HAAR = [haar(m) for m in MONO]
SCALE = 1
for value in HAAR:
    SCALE = SCALE * value.denominator // gcd(SCALE, value.denominator)
TARGET = [int(value * SCALE) for value in HAAR]


def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def norm(x):
    return sum(c * c for c in x)


def ray(q):
    """Primitive integer vector on the line of q, first non-zero coordinate positive."""
    g = 0
    for c in q:
        g = gcd(g, abs(c))
    q = tuple(c // g for c in q)
    for c in q:
        if c:
            return q if c > 0 else tuple(-x for x in q)
    raise ValueError("zero quaternion")


def monomials(q):
    out = []
    for m in MONO:
        t = 1
        for c, e in zip(q, m):
            t *= c**e
        out.append(t)
    return out


def unit_monomials(q):
    n3 = norm(q) ** 3
    return [Fraction(t, n3) for t in monomials(q)]


UNITS = [(1, a, b, c) for a, b, c in product((1, -1), repeat=3)]  # twice the original labels
BASE = sorted({ray(qmul(u, conj(v))) for u in UNITS for v in UNITS})
BASE_COLUMNS = [monomials(r) for r in BASE]


def reached_rays(new):
    rays = set(BASE)
    for x in new:
        for u in UNITS:
            rays.add(ray(qmul(x, conj(u))))
            rays.add(ray(qmul(u, conj(x))))
        for y in new:
            rays.add(ray(qmul(x, conj(y))))
    return rays


def solvable(new):
    """Is the Haar vector in the span of the moment vectors of the reached rays?"""
    extra = sorted(reached_rays(new) - set(BASE))
    cols = BASE_COLUMNS + [monomials(r) for r in extra]
    plain = fmpz_mat([[c[i] for c in cols] for i in range(len(MONO))])
    augmented = fmpz_mat([[c[i] for c in cols] + [TARGET[i]] for i in range(len(MONO))])
    return plain.rank() == augmented.rank()


def octahedral_pair():
    g, h = (1, 1, 0, 0), (1, 0, 1, 0)
    labels = UNITS + [g, h]
    ends = {(i, j): ray(qmul(a, conj(b))) for i, a in enumerate(labels) for j, b in enumerate(labels)}
    rays = sorted(set(ends.values()))
    closed = all(ray(qmul(a, b)) in set(rays) for a in rays for b in rays)
    fibre = {}
    for address, r in ends.items():
        fibre.setdefault(r, []).append(address)
    law = {address: Fraction(1, len(rays)) / len(fibre[r]) for r in rays for address in fibre[r]}
    symmetric = all(law[(i, j)] == law[(j, i)] for i, j in law)
    total = [Fraction(0)] * len(MONO)
    for (i, j), weight in law.items():
        values = unit_monomials(qmul(labels[i], conj(labels[j])))
        total = [t + weight * v for t, v in zip(total, values)]
    wrong = sum(t != v for t, v in zip(total, HAAR))
    print("Part 1: labels (1+i)/sqrt2, (1+j)/sqrt2, norms %d and %d" % (norm(g), norm(h)))
    print("  addresses %d, rays %d, rays closed under multiplication: %s" % (len(ends), len(rays), closed))
    print("  law symmetric: %s, total mass %s, equations %d, mismatches %d"
          % (symmetric, sum(law.values()), len(MONO), wrong))
    return closed and symmetric and wrong == 0 and len(rays) == 24


def candidates(dmax):
    """Rays of the rational unit quaternions with common denominator at most dmax."""
    out = set()
    for n in range(1, dmax + 1):
        span = range(-n, n + 1)
        for a in span:
            for b in span:
                for c in span:
                    rest = n * n - a * a - b * b - c * c
                    if rest >= 0 and isqrt(rest) ** 2 == rest:
                        d = isqrt(rest)
                        out.add(ray((a, b, c, d)))
                        out.add(ray((a, b, c, -d)))
    return sorted(out)


CUBE_ROTATIONS = []
for perm in permutations(range(3)):
    parity = sum(1 for i in range(3) for j in range(i) if perm[j] > perm[i]) % 2
    for signs in product((1, -1), repeat=3):
        if (parity + sum(1 for s in signs if s < 0)) % 2 == 0:
            CUBE_ROTATIONS.append((perm, signs))


def orbit_representative(q):
    """Smallest conjugate of q under the 24 rotations of the cube; they permute the original labels."""
    return min(ray((q[0],) + tuple(signs[i] * q[1 + perm[i]] for i in range(3)))
               for perm, signs in CUBE_ROTATIONS)


def sweep_row(args):
    g, others = args
    return [(g, h) for h in others if solvable((g, h))], len(others)


def main(argv):
    dmax = int(argv[0]) if argv else 16
    processes = int(argv[1]) if len(argv) > 1 else 1
    ok = octahedral_pair()

    units_only = solvable(())
    four = [(4, 3, 0, 0), (1, 7, 1, 7), (4, -3, 0, 0), (7, 1, 7, 1)]
    four_labels = solvable(four)
    print("Part 2: original labels alone solvable: %s; four labels of the appendix solvable: %s"
          % (units_only, four_labels))
    ok = ok and not units_only and four_labels

    cands = candidates(dmax)
    assert all(isqrt(norm(q)) ** 2 == norm(q) for q in cands)
    reps = sorted({orbit_representative(q) for q in cands})
    tested = 0
    found = []
    with Pool(processes) as pool:
        for hits, count in pool.imap_unordered(sweep_row, [(g, cands) for g in reps], chunksize=1):
            tested += count
            found += hits
    print("Part 3: denominators <= %d: %d rays, %d orbit representatives, %d pairs tested, %d solvable"
          % (dmax, len(cands), len(reps), tested, len(found)))
    for pair in sorted(found)[:20]:
        print("  solvable:", pair)
    print("RESULT:", "as stated" if ok and not found else "NOT as stated")


if __name__ == "__main__":
    main(sys.argv[1:])
