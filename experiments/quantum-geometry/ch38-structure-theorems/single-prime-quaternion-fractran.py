"""Finite replay for single-prime-quaternion-fractran.md: halting times of quaternion FRACTRAN.

The machine holds a nonzero Hurwitz quaternion.  A program is a list q_1, ..., q_m of rational
quaternions.  One step replaces the state x by x*q_i for the least i such that x*q_i is again a
Hurwitz quaternion.  The machine halts if there is no such i.

Every run below uses this definition literally, in exact integer arithmetic.  A Hurwitz quaternion x
is stored as the integer vector 2x, whose entries all have the same parity.  A rule q is stored as
an integer vector and a positive denominator.

  Part 1  the Hurwitz order, the choice of pi, integrality of y * pi^s * conj(pi)^t
  Part 2  Theorem 1: halting after exactly u + n(n+1)/2 steps
  Part 3  Theorem 2: two rules with step counts of any polynomial degree
  Part 4  Theorem 3: FRACTRAN with two primes, and maps X -> A*floor(X/d) + b
  Part 5  Theorem 4: the prime 2
  Part 6  Theorem 5: the tree and the counter
  Part 7  Proposition 6: pushdown automata
  Part 8  the examples of section 38.14 of the book

"Sample" marks pseudo-random cases from a fixed generator.  Standard library only, no input.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/single-prime-quaternion-fractran.py
"""

import itertools
import sys
from math import isqrt

FAILURES = 0
CHECKS = 0


def check(label, got, expected):
    global FAILURES, CHECKS
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Generator:
    """64-bit linear congruential generator, so that samples do not depend on the Python version."""

    def __init__(self, seed):
        self.state = seed

    def below(self, n):
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) % 2 ** 64
        return (self.state >> 33) % n

    def between(self, low, high):
        return low + self.below(high - low + 1)

    def choice(self, items):
        return items[self.below(len(items))]


# ---------------------------------------------------------------------------
# Quaternions, integrality, the machine
# ---------------------------------------------------------------------------

def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def norm(x):
    return sum(t * t for t in x)


def scale(x, s):
    return tuple(s * t for t in x)


def power(x, n):
    result = (1, 0, 0, 0)
    for _ in range(n):
        result = mul(result, x)
    return result


ONE, I, J, K = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
# The units of the Hurwitz order, stored as 2x.
UNITS = [scale(e, 2 * s) for e in (ONE, I, J, K) for s in (1, -1)] + list(itertools.product((1, -1), repeat=4))
LIPSCHITZ_UNITS = UNITS[:8]


def hurwitz(z, den):
    """Is z/den a Hurwitz quaternion: all coordinates integers, or all halves of odd integers?"""
    if any(2 * t % den for t in z):
        return False
    return len({2 * t // den % 2 for t in z}) == 1


def lipschitz(z, den):
    """Are all coordinates of z/den integers?"""
    return all(t % den == 0 for t in z)


def step(state, program, integral=hurwitz):
    """state is 2x; returns 2*(x*q) and the index of the rule q that fires, or None."""
    for index, (q, den) in enumerate(program):
        product = mul(state, q)
        if integral(product, 2 * den):
            return tuple(t // den for t in product), index
    return None


def run(state, program, cap, integral=hurwitz):
    """Number of steps before halting, or None if more than cap steps are made."""
    count = 0
    while True:
        after = step(state, program, integral)
        if after is None:
            return count
        count += 1
        if count > cap:
            return None
        state = after[0]


def valuation(n, p):
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


# ---------------------------------------------------------------------------
# The element pi and the rules on the states y * pi^u * conj(pi)^w
# ---------------------------------------------------------------------------

class Split:
    """pi = a0 + a1 i + a2 j with norm p^r, p not dividing a0, and nu in {i, j, k} orthogonal to a1 i + a2 j."""

    def __init__(self, p, r, pi, nu=K):
        self.p, self.r, self.pi, self.nu = p, r, pi, nu

    def rule(self, a, b, reflect=False):
        """pi^a conj(pi)^b, or nu pi^a conj(pi)^b, as (integer vector, denominator)."""
        m = min(a, b, 0)
        q = mul(power(self.pi, a - m), power(conj(self.pi), b - m))
        return (mul(self.nu, q) if reflect else q), self.p ** (-m * self.r)

    def state(self, u, w, y=scale(ONE, 2)):
        """2 * y * pi^u * conj(pi)^w, where y is given as 2y."""
        return mul(y, mul(power(self.pi, u), power(conj(self.pi), w)))

    def quadratic(self):
        return [self.rule(-1, 1), self.rule(-1, 0, True)]

    def steep(self, a):
        return [self.rule(-2, a), self.rule(a - 1, -1, True)]

    def slope(self, d, a, rho0, b):
        """The program of Theorem 3(b) for g(X) = a*floor(X/d) + b[X mod d], halting below rho0."""
        return [self.rule(-d, a)] + [self.rule(b[rho], -rho, True) for rho in range(d - 1, rho0 - 1, -1)]


def split_element(p):
    """The construction in the proof of Lemma 2."""
    if p % 4 == 1:
        for a in range(1, p):
            b = isqrt(p - a * a)
            if a * a + b * b == p:
                return Split(p, 1, (a, b, 0, 0))
    root = isqrt(p)
    for b in itertools.product(range(root + 1), repeat=4):
        if norm(b) == p:
            x = mul(mul(b, I), conj(b))[1:]
            first = next(t for t in range(3) if x[t])
            rest = [x[t] for t in range(3) if t != first]
            return Split(p, 2, (x[first], rest[0], rest[1], 0))
    raise ValueError(p)


def triangular(u, w):
    n = u + w
    return u + n * (n + 1) // 2


PRIMES = [p for p in range(3, 200) if all(p % d for d in range(2, isqrt(p) + 1))]
FIVE_J = Split(5, 1, (1, 2, 0, 0), J)
FIVE_K = Split(5, 1, (1, 2, 0, 0), K)
THREE = Split(3, 1, (1, 1, 1, 0), K)
SEVEN = Split(7, 2, (3, 6, 2, 0), K)
ELEVEN = Split(11, 1, (3, 1, 1, 0), K)
THIRTEEN = Split(13, 1, (2, 3, 0, 0), J)
NINE = Split(3, 2, (1, 2, 2, 0), K)
NAMED = [FIVE_J, FIVE_K, THREE, SEVEN, ELEVEN, THIRTEEN, NINE]


def left_factors(p, count, rng, half=True):
    """Hurwitz quaternions y (as 2y) with norm prime to p."""
    found = []
    while len(found) < count:
        y = tuple(rng.between(-4, 4) for _ in range(4))
        y = tuple(2 * t + 1 for t in y) if half and rng.below(2) else scale(y, 2)
        if norm(y) // 4 % p:
            found.append(y)
    return found


# ---------------------------------------------------------------------------
# Part 1: integrality
# ---------------------------------------------------------------------------
OMEGA = (1, 1, 1, 1)                                   # 2 * omega
BASIS = [OMEGA, scale(I, 2), scale(J, 2), scale(K, 2)]
check("(L1) the products of two elements of the basis omega, i, j, k are Hurwitz quaternions",
      all(hurwitz(mul(x, y), 4) for x in BASIS for y in BASIS), True)
box = [z for z in itertools.product(range(-3, 4), repeat=4) if len({t % 2 for t in z}) == 1]
check("(L1) the Hurwitz quaternions of norm 1 are the 24 units, closed under multiplication",
      (sorted(z for z in box if norm(z) == 4) == sorted(UNITS),
       {tuple(t // 2 for t in mul(x, y)) for x in UNITS for y in UNITS} == set(UNITS)), (True, True))
check("(L1) half-integral elements with |coordinates| < 2 have odd norm",
      {norm(z) // 4 % 2 for z in box if z[0] % 2}, {1})

grid = list(itertools.product(range(3), repeat=4))
check("(L2) b i conj(b) = (b0^2+b1^2-b2^2-b3^2) i + 2(b1b2+b0b3) j + 2(b1b3-b0b2) k as polynomials (3^4 grid, degree <= 2)",
      all(mul(mul(b, I), conj(b)) == (0, b[0] ** 2 + b[1] ** 2 - b[2] ** 2 - b[3] ** 2,
                                      2 * (b[1] * b[2] + b[0] * b[3]), 2 * (b[1] * b[3] - b[0] * b[2]))
          for b in grid), True)
recipe = [split_element(p) for p in PRIMES]
check("(L2) the construction gives a0^2+a1^2+a2^2 = p^r with p not dividing a0 and (a1,a2) != 0 for all %d odd p < 200"
      % len(PRIMES),
      all(norm(s.pi) == s.p ** s.r and s.pi[0] % s.p and (s.pi[1] or s.pi[2]) and s.pi[3] == 0 for s in recipe), True)
check("(L3) z nu = nu conj(z) for z = pi^n, n <= 6, in the seven named cases and at all p < 200",
      all(mul(power(s.pi, n), s.nu) == mul(s.nu, conj(power(s.pi, n))) for s in NAMED + recipe for n in range(7)), True)
check("(L4) p does not divide the trace of pi^n for n <= 30, in the same cases",
      all(2 * power(s.pi, n)[0] % s.p for s in NAMED + recipe for n in range(31)), True)

rng = Generator(38141)
wrong = cases = 0
for s in NAMED:
    for a in range(-5, 6):
        for b in range(-5, 6):
            q, den = s.rule(a, b)
            for y in UNITS + left_factors(s.p, 6, rng):
                cases += 1
                wrong += hurwitz(mul(y, q), 2 * den) != (a >= 0 and b >= 0)
check("(L4) y pi^s conj(pi)^t is integral exactly when s,t >= 0: |s|,|t| <= 5, all units and sampled y, %d cases" % cases,
      wrong, 0)
wrong = cases = 0
for s in NAMED:
    for a in range(-5, 6):
        for b in range(-5, 6):
            q, den = s.rule(a, b)
            for y in LIPSCHITZ_UNITS + left_factors(s.p, 6, rng, half=False):
                cases += 1
                wrong += lipschitz(mul(y, q), 2 * den) != (a >= 0 and b >= 0)
check("(L4) the same with integer coordinates instead of Hurwitz integrality, %d cases" % cases, wrong, 0)


# ---------------------------------------------------------------------------
# Part 2: quadratic halting times (Theorem 1)
# ---------------------------------------------------------------------------
check("(T1) p = 5: the rules are ((-3-4i)/5, (j+2k)/5) for nu = j and ((-3-4i)/5, (-2j+k)/5) for nu = k",
      (FIVE_J.quadratic(), FIVE_K.quadratic()),
      ([((-3, -4, 0, 0), 5), ((0, 0, 1, 2), 5)], [((-3, -4, 0, 0), 5), ((0, 0, -2, 1), 5)]))
check("(T1) p = 3, pi = 1+i+j: the rules are ((-1-2i-2j)/3, (i-j+k)/3)",
      THREE.quadratic(), [((-1, -2, -2, 0), 3), ((0, 1, -1, 1), 3)])
check("(T1) the rules have norms 1 and p^-r in all cases",
      all((norm(q1) == d1 ** 2, norm(q2) * s.p ** s.r == d2 ** 2) == (True, True)
          for s in NAMED + recipe for (q1, d1), (q2, d2) in [s.quadratic()]), True)


def quadratic_errors(s, bound, factors, integral=hurwitz):
    program, errors, total = s.quadratic(), 0, 0
    for u in range(bound + 1):
        for w in range(bound + 1 - u):
            for y in factors:
                state = s.state(u, w, y)
                expected = triangular(u, w)
                total += 1
                errors += (run(state, program, expected + 5, integral) != expected
                           or valuation(norm(state), s.p) != s.r * (u + w))
    return errors, total


for s, name in ((FIVE_J, "p = 5, nu = j"), (FIVE_K, "p = 5, nu = k"), (THREE, "p = 3")):
    errors, total = quadratic_errors(s, 12, UNITS)
    check("(T1) %s: u + n(n+1)/2 steps from eps pi^u conj(pi)^w, all 24 units, n = u+w <= 12, %d states" % (name, total),
          errors, 0)
for s, name in ((SEVEN, "p = 7, pi = 3+6i+2j, r = 2"), (ELEVEN, "p = 11, pi = 3+i+j"),
                (THIRTEEN, "p = 13, pi = 2+3i, nu = j"), (NINE, "p = 3, pi = 1+2i+2j, r = 2")):
    errors, total = quadratic_errors(s, 6, UNITS)
    check("(T1) %s: the same, n <= 6, %d states" % (name, total), errors, 0)
errors = total = 0
for s in recipe:
    e, t = quadratic_errors(s, 4, UNITS[:2] + UNITS[8:10] + left_factors(s.p, 2, rng))
    errors, total = errors + e, total + t
check("(T1) all %d odd primes below 200 with the pi of Lemma 2, n <= 4, units and sampled left factors, %d states"
      % (len(PRIMES), total), errors, 0)
errors = total = 0
for s in NAMED:
    e, t = quadratic_errors(s, 6, left_factors(s.p, 20, rng))
    errors, total = errors + e, total + t
check("(T1) sampled left factors y with p not dividing N(y), n <= 6, %d states" % total, errors, 0)
errors = total = 0
for s in NAMED:
    e, t = quadratic_errors(s, 6, LIPSCHITZ_UNITS, lipschitz)
    errors, total = errors + e, total + t
check("(T1) the same counts when integral means integer coordinates, n <= 6, %d states" % total, errors, 0)
check("(T1) p = 5: X(X+3)/2 steps from (1+2i)^X, X <= 60",
      [run(FIVE_J.state(x, 0), FIVE_J.quadratic(), 10 ** 4) for x in range(61)], [x * (x + 3) // 2 for x in range(61)])
bad = Split(5, 2, (0, 3, 4, 0), K)
check("(T1) p must not divide a0: for pi = 3i+4j the first rule is -1 and the machine makes 1000 steps from pi^3",
      (bad.rule(-1, 1), run(bad.state(3, 0), bad.quadratic(), 1000)), (((-25, 0, 0, 0), 25), None))


# ---------------------------------------------------------------------------
# Part 3: no common degree (Theorem 2)
# ---------------------------------------------------------------------------


def steep_count(a, n):
    return sum(a ** j * 2 ** (n - 1 - j) for j in range(n)) + (a ** n - 1) // 2


for a, top in ((3, 6), (5, 4), (7, 3), (9, 2)):
    got = [run(s.state(2 ** n - 1, 0, y), s.steep(a), 10 ** 6)
           for s in (FIVE_J, THREE, SEVEN) for y in (UNITS[0], UNITS[9]) for n in range(1, top + 1)]
    check("(T2) A = %d at p = 5, 3, 7: exact count from pi^(2^n-1), n <= %d, longest run %d steps" % (a, top, max(got)),
          got, [steep_count(a, n) for _ in range(6) for n in range(1, top + 1)])
check("(T2) A = 3: the count is (3^(n+1) - 2^(n+1) - 1)/2 for n <= 40",
      all(2 * steep_count(3, n) == 3 ** (n + 1) - 2 ** (n + 1) - 1 for n in range(41)), True)
check("(T2) both rules have norm p^(r(A-2)) for A = 3, 5, 7, 9",
      all(norm(q) == den ** 2 * s.p ** (s.r * (a - 2)) for s in NAMED for a in (3, 5, 7, 9) for q, den in s.steep(a)), True)
check("(T2) from pi^X with X even the machine halts after X/2 steps, A = 3, X <= 40",
      [run(FIVE_J.state(x, 0), FIVE_J.steep(3), 100) for x in range(0, 41, 2)], list(range(21)))


# ---------------------------------------------------------------------------
# Part 4: what one odd prime can simulate (Theorem 3)
# ---------------------------------------------------------------------------


def fractran_two(u, w, moves, cap):
    """FRACTRAN from 2^u 3^w with the fractions 2^a 3^b: steps before halting (None after cap steps)."""
    count = 0
    while count <= cap:
        for a, b in moves:
            if u + a >= 0 and w + b >= 0:
                u, w = u + a, w + b
                break
        else:
            return count
        count += 1
    return None


errors = total = halting = 0
for _ in range(150):
    s = rng.choice(NAMED)
    moves = [(rng.between(-3, 3), rng.between(-3, 3)) for _ in range(rng.between(1, 4))]
    program = [s.rule(a, b) for a, b in moves]
    for u, w in itertools.product((0, 1, 2, 4, 7), repeat=2):
        expected = fractran_two(u, w, moves, 60)
        total += 1
        halting += expected is not None
        errors += run(s.state(u, w, rng.choice(UNITS)), program, 60) != expected
check("(T3a) sample of 150 FRACTRAN programs in the primes 2 and 3 against the rules pi^a conj(pi)^b: %d runs, %d halt"
      % (total, halting), errors, 0)


def slope_orbit(x, d, a, rho0, b, cap):
    """Steps predicted by Theorem 3(b), or None if they exceed cap."""
    count = 0
    while count <= cap:
        count += x // d
        if x % d < rho0:
            return count if count <= cap else None
        count, x = count + 1, a * (x // d) + b[x % d]
    return None


errors = total = halting = 0
for _ in range(120):
    s = rng.choice(NAMED)
    d, a = rng.between(1, 4), rng.between(0, 5)
    rho0 = rng.between(0, d)
    b = {rho: rng.between(0, 5) for rho in range(rho0, d)}
    program = s.slope(d, a, rho0, b)
    for x in range(16):
        expected = slope_orbit(x, d, a, rho0, b, 200)
        total += 1
        halting += expected is not None
        errors += run(s.state(x, 0, rng.choice(UNITS)), program, 200) != expected
check("(T3b) sample of 120 maps A*floor(X/d) + b, d <= 4, A, b <= 5, X < 16: %d runs, %d halt within 200 steps"
      % (total, halting), errors, 0)

third = FIVE_J.slope(3, 4, 1, {1: 1, 2: 2})
check("(T3b) the program for floor(4X/3) at p = 5 is ((29-278i)/125, (-7j+24k)/25, (-3j-4k)/5)",
      third, [((29, -278, 0, 0), 125), ((0, 0, -7, 24), 25), ((0, 0, -3, -4), 5)])
check("(T3b) 4*floor(X/3) + (X mod 3) = floor(4X/3) for X < 3000",
      all(4 * (x // 3) + x % 3 == 4 * x // 3 for x in range(3000)), True)
got = [run(FIVE_J.state(x, 0), third, 10 ** 5) for x in range(3, 31)]
check("(T3b) it halts from (1+2i)^X with the predicted count for 3 <= X <= 30, longest run %d steps" % max(got),
      got, [slope_orbit(x, 3, 4, 1, {1: 1, 2: 2}, 10 ** 6) for x in range(3, 31)])


def after(state, program, count):
    for _ in range(count):
        state = step(state, program)[0]
    return state


check("(T3b) from (1+2i)^X with X = 1, 2 it returns to its starting state after 4 steps",
      [after(FIVE_J.state(x, 0), third, 4) == FIVE_J.state(x, 0) for x in (1, 2)], [True, True])
longest = (0, 0)
for start in range(3, 100001):
    x, rounds = start, 0
    while x % 3:
        x, rounds = 4 * x // 3, rounds + 1
    if rounds > longest[0]:
        longest = (rounds, start)
check("(T3b) the orbit of X under floor(4X/3) meets a multiple of 3 for 3 <= X <= 100000; the longest wait is 27 rounds, "
      "first at X = 38755", longest, (27, 38755))


# ---------------------------------------------------------------------------
# Part 5: the prime 2 (Theorem 4)
# ---------------------------------------------------------------------------
classes = [tuple(sum(c * x[t] for c, x in zip(e, BASIS)) for t in range(4)) for e in itertools.product((0, 1), repeat=4)]
check("(L6) y(1-i)/2 is integral for the classes y mod 2H with even norm, and there are 4 of these among 16",
      (len([y for y in classes if norm(y) // 4 % 2 == 0]),
       all(hurwitz(mul(y, (1, -1, 0, 0)), 4) for y in classes if norm(y) // 4 % 2 == 0)), (4, True))
check("(L6) z/D is integral exactly when its norm is an integer: |z_t| <= 5, D = 1, 2, 4, 8",
      sum(hurwitz(z, den) != (norm(z) % den ** 2 == 0)
          for z in itertools.product(range(-5, 6), repeat=4) for den in (1, 2, 4, 8)), 0)


def rule_two(e, left, right):
    """left * (1+i)^e * right for units given as 2x."""
    base = power((1, 1, 0, 0), e) if e >= 0 else power((1, -1, 0, 0), -e)
    return mul(mul(left, base), right), 4 * 2 ** max(0, -e)


def counter_run(h, exponents, cap):
    count = 0
    while count <= cap:
        e = next((e for e in exponents if h + e >= 0), None)
        if e is None:
            return count
        h, count = h + e, count + 1
    return None


errors = [0, 0, 0]
total = halting = 0
for _ in range(300):
    exponents = [rng.between(-4, rng.choice((-1, 3))) for _ in range(rng.between(1, 4))]
    program = [rule_two(e, rng.choice(UNITS), rng.choice(UNITS)) for e in exponents]
    for h in range(13):
        y = left_factors(2, 1, rng)[0]
        got = run(mul(y, power((1, 1, 0, 0), h)), program, 40)
        total += 1
        halting += got is not None
        errors[0] += (got is not None) != (max(exponents) < 0)
        errors[1] += got is not None and got * min(-e for e in exponents) > h
        errors[2] += got != counter_run(h, exponents, 40)
check("(T4) sample of 300 programs, h <= 12, %d runs, %d halt: halting exactly when all exponents are negative, "
      "within h/min|e| steps, as the counter map predicts" % (total, halting), errors, [0, 0, 0])
check("(T4) the program ((1+i)^-1) makes exactly h steps, h <= 30",
      [run(scale(power((1, 1, 0, 0), h), 2), [((1, -1, 0, 0), 2)], 100) for h in range(31)], list(range(31)))


# ---------------------------------------------------------------------------
# Part 6: the tree and the counter (Theorem 5)
# ---------------------------------------------------------------------------
small = list(itertools.product(range(-2, 3), repeat=2))
check("(T5) det phi(x) - N(x) = -(alpha^2+beta^2+1)(x2^2+x3^2) as polynomials (5^2 * 3^4 grid, degree <= 2)",
      all((x[0] + al * x[2] + be * x[3]) * (x[0] - al * x[2] - be * x[3])
          - (x[1] + be * x[2] - al * x[3]) * (-x[1] + be * x[2] - al * x[3]) - norm(x)
          == -(al * al + be * be + 1) * (x[2] ** 2 + x[3] ** 2) for al, be in small for x in grid), True)

DEPTH = 40


class Tree:
    """Vertices [Z_p^2 phi(x)] of the tree, computed from matrices modulo p^DEPTH."""

    def __init__(self, p):
        self.p, self.mod = p, p ** DEPTH
        be, al = next((b, a) for b in range(p) for a in range(1, p) if (a * a + b * b + 1) % p == 0)
        for _ in range(8):                              # Newton iteration for alpha^2 = -1 - beta^2
            al = (al - (al * al + be * be + 1) * pow(2 * al, -1, self.mod)) % self.mod
        self.al, self.be = al, be

    def matrix(self, z):
        """phi(z) modulo p^DEPTH for an integer vector z."""
        al, be = self.al, self.be
        return ((z[0] + al * z[2] + be * z[3]) % self.mod, (z[1] + be * z[2] - al * z[3]) % self.mod,
                (-z[1] + be * z[2] - al * z[3]) % self.mod, (z[0] - al * z[2] - be * z[3]) % self.mod)

    def smallest_valuation(self, z):
        return min(valuation(m, self.p) if m else DEPTH for m in self.matrix(z))

    def vertex(self, z):
        """(n, chart, t): the distance n from o and the line of the lattice modulo p^n."""
        p = self.p
        m = self.matrix(z)
        content = min(valuation(t, p) if t else DEPTH for t in m)
        a, b, c, d = (t // p ** content for t in m)
        n = valuation((a * d - b * c) % p ** (DEPTH - content), p)
        x, y = (a, b) if a % p or b % p else (c, d)
        if n == 0:
            return 0, 0, 0
        if x % p:
            return n, 1, y * pow(x, -1, p ** n) % p ** n
        return n, 2, x * pow(y, -1, p ** n) % p ** n

    def prefix(self, v, k):
        """The first k edges of the path from o to v (all of it if k is larger)."""
        k = min(k, v[0])
        return (k, v[1], v[2] % self.p ** k) if k else (0, 0, 0)

    def shared(self, v, a):
        k = 0
        while k < min(v[0], a[0]) and self.prefix(v, k + 1) == self.prefix(a, k + 1):
            k += 1
        return k


def content(z, den, p):
    """The largest c such that p^-c * z/den is a Hurwitz quaternion, by the definition."""
    def integral(c):
        return hurwitz(scale(z, p ** max(0, -c)), den * p ** max(0, c))
    c = 0
    while not integral(c):
        c -= 1
    while integral(c + 1):
        c += 1
    return c


def norm_exponent(q, p):
    """v_p(N(z/den))."""
    return valuation(norm(q[0]), p) - 2 * valuation(q[1], p)


def primes_above(p):
    """All Hurwitz quaternions of norm p, as 2x."""
    r = isqrt(4 * p)
    return [z for z in itertools.product(range(-r, r + 1), repeat=4)
            if norm(z) == 4 * p and len({t % 2 for t in z}) == 1]


def word(letters, length, rng):
    """Product of sampled letters, as (z, denominator) with x = z/denominator."""
    z, den = ONE, 1
    for _ in range(length):
        z, den = mul(z, rng.choice(letters)), den * 2
    return z, den


rng = Generator(38142)
for p in (3, 5, 7, 13):
    tree, letters = Tree(p), primes_above(p)
    errors, total, deepest = [0, 0, 0, 0, 0], 0, 0
    for sample in range(500):
        tail, tail_den = word(letters, rng.between(0, 5), rng)
        head, head_den = word(letters, rng.between(0, 5), rng)
        y = left_factors(p, 1, rng)[0]
        psi, psi_den = mul(mul(y, head), tail), 2 * head_den * tail_den
        other, other_den = word(letters, rng.between(0, 3), rng)
        if sample % 2:                                  # rules that undo the last letters of psi
            q, q_den = mul(conj(tail), other), tail_den * other_den * p ** rng.between(0, 4)
        else:
            q, q_den = other, other_den * p ** rng.between(0, 3)
        q = mul(q, rng.choice(UNITS))
        q_den *= 2
        product, product_den = mul(psi, q), psi_den * q_den
        cp, cq, cpq = content(psi, psi_den, p), content(q, q_den, p), content(product, product_den, p)
        v, a = tree.vertex(psi), tree.vertex(conj(q))
        k = tree.shared(v, a)
        total += 1
        deepest = max(deepest, k)
        errors[0] += tree.smallest_valuation(psi) != cp
        errors[1] += (v[0] != norm_exponent((psi, psi_den), p) - 2 * cp
                      or a[0] != norm_exponent((q, q_den), p) - 2 * cq)
        errors[2] += cpq != cp + cq + k
        errors[3] += hurwitz(product, product_den) != (cp >= -cq - k)
        errors[4] += tree.vertex(product)[0] != v[0] + a[0] - 2 * k
    check("(T5) p = %d, sample of %d pairs, up to %d shared edges: (1) content and matrix entries, (2) distance, "
          "(4) content of a product, (5) firing condition, distance after a step" % (p, total, deepest), errors, [0] * 5)

for p, count in ((3, 60), (5, 40)):
    tree, letters = Tree(p), primes_above(p)
    conflicts = forced = seen = repeated = 0
    for _ in range(count):
        program = []
        for _ in range(rng.between(1, 3)):
            q, den = word(letters, rng.between(0, 2), rng)
            program.append((mul(q, rng.choice(UNITS)), 2 * den * p ** rng.between(0, 2)))
        contents = [content(q, den, p) for q, den in program]
        big_m = max(0, max(-c for c in contents))
        big_r = max(norm_exponent(q, p) - 2 * c for q, c in zip(program, contents))
        table = {}
        for _ in range(150):
            z, den = word(letters, rng.between(0, 4), rng)
            z = scale(mul(left_factors(p, 1, rng)[0], z), p ** rng.below(4))
            z = tuple(t // den for t in z)              # 2x for a Hurwitz quaternion x
            c, v = content(z, 2, p), tree.vertex(z)
            fired = step(z, program)
            fired = None if fired is None else fired[1]
            key = (min(c, big_m), tree.prefix(v, big_r))
            repeated += key in table
            conflicts += table.setdefault(key, fired) != fired
            forced += c >= max(0, -contents[0]) and fired != 0
            seen += 1
    check("(T5) p = %d, %d sampled programs, %d states: the fired rule is a function of min(c,M) and the first R edges "
          "(%d repeated keys), and rule 1 fires if c >= max(0,-c(q1))" % (p, count, seen, repeated), (conflicts, forced), (0, 0))

steep = FIVE_J.steep(3)
check("(T5) M is defined by contents, not by norms: for the A = 3 program at p = 5 the exponents are 1, 1, the contents "
      "-2, -1, and the machine halts at 1",
      ([norm_exponent(q, 5) for q in steep], [content(q, den, 5) for q, den in steep], run(FIVE_J.state(0, 0), steep, 5)),
      ([1, 1], [-2, -1], 0))
errors = 0
for s in NAMED:
    tree = Tree(s.p)
    for u, w in itertools.product(range(5), repeat=2):
        z = s.state(u, w)
        errors += (content(z, 2, s.p), tree.vertex(z)[0]) != (s.r * min(u, w), s.r * abs(u - w))
check("(T5) pi^u conj(pi)^w has content r min(u,w) and distance r|u-w|, u, w <= 4, seven cases", errors, 0)
peaks = []
for x in range(1, 21):
    z, highest = FIVE_J.state(x, 0), 0
    for _ in range(x):
        z = step(z, FIVE_J.quadratic())[0]
        highest = max(highest, content(z, 2, 5))
    peaks.append((highest, content(z, 2, 5), Tree(5).vertex(z)[0]))
check("(T5) p = 5: in the first X steps from pi^X the counter rises to floor(X/2) and returns to 0 at distance X, X <= 20",
      peaks, [(x // 2, 0, x) for x in range(1, 21)])


# ---------------------------------------------------------------------------
# Part 7: pushdown automata (Proposition 6)
# ---------------------------------------------------------------------------


def symbol_runs(delta, keys):
    """For each (state, symbol) the outcome of the run on a one-symbol stack: (halted, end state, steps),
    or None if it is infinite.  Least fixed point, hence exact."""
    outcome = {}
    changed = True
    while changed:
        changed = False
        for key in keys:
            if key in outcome:
                continue
            if key not in delta:
                outcome[key] = (True, key[0], 0)
                changed = True
                continue
            state, pushed = delta[key]
            total, halted = 1, False
            for symbol in reversed(pushed):
                part = outcome.get((state, symbol))
                if part is None:
                    break
                halted, state, total = part[0], part[1], total + part[2]
                if halted:
                    break
            else:
                outcome[key] = (False, state, total)
                changed = True
                continue
            if halted:
                outcome[key] = (True, state, total)
                changed = True
    return outcome


def pushdown_run(delta, state, stack, cap):
    stack, count = list(stack), 0
    while stack and (state, stack[-1]) in delta:
        state, pushed = delta[state, stack.pop()]
        stack.extend(pushed)
        count += 1
        if count > cap:
            return None
    return count


def pushdown_check(automata, states, symbols, height):
    keys = [(s, g) for s in range(states) for g in range(symbols)]
    late = wrong = equal = runs = 0
    for delta in automata:
        outcome = symbol_runs(delta, keys)
        bound = max([t for _, _, t in outcome.values()], default=0)
        for n in range(1, height + 1):
            for stack in itertools.product(range(symbols), repeat=n):
                for start in range(states):
                    runs += 1
                    state, finite = start, True
                    for symbol in reversed(stack):      # what the one-symbol runs predict
                        part = outcome.get((state, symbol))
                        if part is None:
                            finite = False
                            break
                        state = part[1]
                        if part[0]:
                            break
                    got = pushdown_run(delta, start, stack, n * bound)
                    late += finite and got is None
                    wrong += got is not None and not finite
                    equal += got is not None and got == n * bound > 0
    return runs, equal, (late, wrong)


def all_automata(states, symbols):
    keys = [(s, g) for s in range(states) for g in range(symbols)]
    words = [w for n in range(3) for w in itertools.product(range(symbols), repeat=n)]
    moves = [None] + [(s, w) for s in range(states) for w in words]
    for choice in itertools.product(moves, repeat=len(keys)):
        yield {k: m for k, m in zip(keys, choice) if m is not None}


def sampled_automata(count, states, symbols):
    for _ in range(count):
        yield {(s, g): (rng.below(states), tuple(rng.below(symbols) for _ in range(rng.choice((0, 0, 1, 1, 2, 3)))))
               for s in range(states) for g in range(symbols) if rng.below(8)}


for states, symbols, height in ((1, 1, 6), (2, 1, 6), (1, 2, 5), (3, 1, 5)):
    runs, equal, errors = pushdown_check(all_automata(states, symbols), states, symbols, height)
    check("(P6) all automata with |S| = %d, |Gamma| = %d, words of length <= 2, stacks up to %d: %d runs, each halts within "
          "n D* steps or never, %d with equality" % (states, symbols, height, runs, equal), errors, (0, 0))
runs, equal, errors = pushdown_check(sampled_automata(400, 3, 2), 3, 2, 5)
check("(P6) sample of 400 automata with 3 states, 2 symbols, words of length <= 3, stacks up to 5: %d runs, "
      "%d with equality" % (runs, equal), errors, (0, 0))


# ---------------------------------------------------------------------------
# Part 8: the examples of section 38.14
# ---------------------------------------------------------------------------
table = [((1, 0, -2, 0), 5), ((1, -2, 0, 0), 5)]
xy, yx = mul((1, 2, 0, 0), (1, 0, 2, 0)), mul((1, 0, 2, 0), (1, 2, 0, 0))
check("(38.14) the book's table ((1-2j)/5, (1-2i)/5) halts after 2 steps from (1,2,2,4) and from (1,2,2,-4)",
      (xy, yx, run(scale(xy, 2), table, 10), run(scale(yx, 2), table, 10)), ((1, 2, 2, 4), (1, 2, 2, -4), 2, 2))
errors = total = 0
for z in itertools.product(range(-5, 6), repeat=4):
    if any(z):
        total += 1
        got = run(scale(z, 2), table, 20)
        errors += got is None or got > valuation(norm(z), 5)
check("(38.14) this table halts within v_5(N) steps from all %d nonzero integer vectors with |coordinates| <= 5" % total,
      errors, 0)
conway = [(scale(ONE, a), b) for a, b in ((455, 33), (11, 13), (1, 11), (3, 7), (11, 2), (1, 3))]
state, count = scale(ONE, 2 * 36), 0
while step(state, conway):
    state, count = step(state, conway)[0], count + 1
check("(38.14) central fractions are FRACTRAN: Conway's multiplier goes from 36 to 625 in 18 steps",
      (state, count), (scale(ONE, 2 * 625), 18))

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
