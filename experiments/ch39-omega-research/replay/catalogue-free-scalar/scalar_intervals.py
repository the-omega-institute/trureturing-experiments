"""Exact rational scalar intervals from the accepted value-only PAPER.

The arithmetic U value needs no RH. Identifying ``trace`` with the complete
critical-line spectral trace uses the standing RH and source-identity inputs.
This research prototype is not a native analytic certificate or a zero catalogue.
Only Fraction arithmetic, finite integer searches, and isqrt are evaluated.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt


def _rational(value: Fraction | int, name: str) -> Fraction:
    """Accept exact rational objects or integers, without approximate conversion."""
    if isinstance(value, Fraction):
        return value
    if type(value) is int:
        return Fraction(value)
    raise ValueError(name + " must be a Fraction or an integer")


def _positive_integer(value: int, name: str) -> int:
    if type(value) is not int or value < 1:
        raise ValueError(name + " must be a positive integer")
    return value


@dataclass(frozen=True)
class Interval:
    """Closed, ordered, exact rational endpoints."""

    lo: Fraction
    hi: Fraction

    def __post_init__(self) -> None:
        lo = _rational(self.lo, "lower endpoint")
        hi = _rational(self.hi, "upper endpoint")
        if lo > hi:
            raise ValueError("interval endpoints must be ordered")
        object.__setattr__(self, "lo", lo)
        object.__setattr__(self, "hi", hi)

    @property
    def width(self) -> Fraction:
        return self.hi - self.lo

    def divide_positive(self, other: Interval) -> Interval:
        """Divide using all four corners, including arbitrary numerator signs."""
        if not isinstance(other, Interval) or other.lo <= 0:
            raise ValueError("divisor interval must be strictly positive")
        corners = (
            self.lo / other.lo,
            self.lo / other.hi,
            self.hi / other.lo,
            self.hi / other.hi,
        )
        return Interval(min(corners), max(corners))


@dataclass(frozen=True)
class EvaluationResult:
    """Last sound stage; convergence records the caller's requested width test."""

    u: Interval
    trace: Interval
    correction: Interval
    sqrt: Interval
    stage: int
    converged: bool


def _unit_log_bounds(value: Fraction, terms: int) -> Interval:
    """PAPER basic positive series for an exact value in [1, 2]."""
    terms = _positive_integer(terms, "terms")
    if not Fraction(1) <= value <= Fraction(2):
        raise ValueError("basic logarithm input must be in [1, 2]")
    z = (value - 1) / (value + 1)
    z_squared = z * z
    power = z
    partial = Fraction(0)
    for j in range(terms):
        partial += 2 * power / (2 * j + 1)
        power *= z_squared
    # The first omitted power is z**(2*terms+1), already held in power.
    tail = 2 * power / ((2 * terms + 1) * (1 - z_squared))
    return Interval(partial, partial + tail)


def log_bounds(value: Fraction, terms: int) -> Interval:
    """Enclose log(value) for any positive exact rational, with signed reduction."""
    value = _rational(value, "value")
    terms = _positive_integer(terms, "terms")
    if value <= 0:
        raise ValueError("logarithm input must be positive")
    if value == 1:
        return Interval(Fraction(0), Fraction(0))

    reduced = value
    exponent = 0
    while reduced < 1:
        reduced *= 2
        exponent -= 1
    while reduced >= 2:
        reduced /= 2
        exponent += 1

    two = _unit_log_bounds(Fraction(2), terms)
    unit = _unit_log_bounds(reduced, terms)
    if exponent >= 0:
        return Interval(exponent * two.lo + unit.lo,
                        exponent * two.hi + unit.hi)
    return Interval(exponent * two.hi + unit.lo,
                    exponent * two.lo + unit.hi)


def pi_bounds(index: int) -> Interval:
    """Variable even-Leibniz lower bound plus its explicit rational remainder."""
    index = _positive_integer(index, "index")
    lower = Fraction(0)
    for j in range(2 * index):
        term = Fraction(4, 2 * j + 1)
        lower += term if j % 2 == 0 else -term
    return Interval(lower, lower + Fraction(4, 4 * index + 1))


def sqrt_bounds(value: Fraction, grid: int) -> Interval:
    """Closed lower/strict upper grid bracket, also for rational squares."""
    value = _rational(value, "value")
    grid = _positive_integer(grid, "grid")
    if value <= 0:
        raise ValueError("square-root input must be positive")
    scaled_floor = (value.numerator * grid * grid) // value.denominator
    root = isqrt(scaled_floor)
    result = Interval(Fraction(root, grid), Fraction(root + 1, grid))
    if not result.lo * result.lo <= value < result.hi * result.hi:
        raise ValueError("square-root bracket invariant failed")
    return result


def prime_power_weights(x: Fraction) -> list[tuple[int, int, Fraction]]:
    """Return ordered (n, prime p, X/n-1) rows for prime powers n<=floor(X)."""
    x = _rational(x, "x")
    if x <= 0:
        raise ValueError("prime-power cutoff must be positive")
    cutoff = x.numerator // x.denominator
    rows = []
    for n in range(2, cutoff + 1):
        prime = 2
        while prime * prime <= n and n % prime != 0:
            prime += 1
        if prime * prime > n:
            prime = n
        residual = n
        while residual % prime == 0:
            residual //= prime
        if residual == 1:
            weight = x / n - 1
            if weight < 0:
                raise ValueError("prime-power weight invariant failed")
            rows.append((n, prime, weight))
    return rows


def _trivial_bounds(x: Fraction, terms: int) -> Interval:
    """The complete trivial correction, including its positive geometric tail."""
    terms = _positive_integer(terms, "terms")
    if x <= 1:
        raise ValueError("trivial-series input must exceed one")
    q = Fraction(1) / (x * x)
    power = q
    partial = Fraction(0)
    for j in range(1, terms + 1):
        partial += power / (2 * j * (2 * j + 1))
        power *= q
    tail = power / ((1 - q) * 2 * (terms + 1) * (2 * terms + 3))
    return Interval(partial, partial + tail)


def _stage_intervals(
    x: Fraction,
    weights: list[tuple[int, int, Fraction]],
    stage: int,
) -> tuple[Interval, Interval, Interval, Interval]:
    """Literal PAPER equations (11)-(15), with r=2**stage everywhere."""
    r = 1 << stage
    two = _unit_log_bounds(Fraction(2), r)
    harmonic = sum((Fraction(1, j) for j in range(1, r + 1)), Fraction(0))
    gamma = Interval(
        harmonic - stage * two.hi - Fraction(1, 2 * r),
        harmonic - stage * two.lo - Fraction(1, 2 * (r + 1)),
    )
    logs = {p: log_bounds(Fraction(p), r) for p in sorted({p for _, p, _ in weights})}
    log_x = log_bounds(x, r)
    prime_lower = sum((weight * logs[p].lo for _, p, weight in weights), Fraction(0))
    prime_upper = sum((weight * logs[p].hi for _, p, weight in weights), Fraction(0))
    u = Interval(
        prime_lower - x * log_x.hi + x * (1 + gamma.lo),
        prime_upper - x * log_x.lo + x * (1 + gamma.hi),
    )

    pi = pi_bounds(r)
    reduced_lower = _unit_log_bounds(pi.lo / 2, r)
    reduced_upper = _unit_log_bounds(pi.hi / 2, r)
    log_two_pi = Interval(
        2 * two.lo + reduced_lower.lo,
        2 * two.hi + reduced_upper.hi,
    )
    trivial = _trivial_bounds(x, r)
    correction = Interval(log_two_pi.lo - trivial.hi,
                          log_two_pi.hi - trivial.lo)
    numerator = Interval(u.lo - correction.hi, u.hi - correction.lo)
    root = sqrt_bounds(x, r)
    trace = numerator.divide_positive(root)
    return u, trace, correction, root


def evaluate(
    x: Fraction,
    epsilon: Fraction,
    *,
    max_stage: int,
    max_floor: int,
) -> EvaluationResult:
    """Return bounded U/trace intervals using explicit caller admission limits.

    A floor-cap violation raises ValueError before prime-power preprocessing,
    when there is no computed interval to return. A stage-cap exhaustion returns
    the last sound intervals with converged=False. That resource outcome is not
    a failure of the uncapped PAPER termination theorem. No stage nesting is used.
    """
    x = _rational(x, "x")
    epsilon = _rational(epsilon, "epsilon")
    max_stage = _positive_integer(max_stage, "max_stage")
    max_floor = _positive_integer(max_floor, "max_floor")
    if x <= 1:
        raise ValueError("x must exceed one")
    if epsilon <= 0:
        raise ValueError("epsilon must be positive")
    if x.numerator // x.denominator > max_floor:
        raise ValueError("floor(x) exceeds the caller's preprocessing cap")

    weights = prime_power_weights(x)
    last = None
    for stage in range(1, max_stage + 1):
        u, trace, correction, root = _stage_intervals(x, weights, stage)
        converged = max(u.width, trace.width) <= epsilon
        last = EvaluationResult(u, trace, correction, root, stage, converged)
        if converged:
            return last
    if last is None:
        raise ValueError("no admitted stage was evaluated")
    return last
