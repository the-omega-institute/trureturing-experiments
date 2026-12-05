"""Bounded exact-rational Euler--Maclaurin point certificates.

The enclosure proof uses the public PAPER/source contracts in README.md.
No RH, nonzero-value test, zero catalogue, interval runtime or native theorem
is used. Limits govern owned exact values and explicit arithmetic, not all
CPython scratch allocations or host process resources.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path


_CATEGORIES = ("orderCandidates", "bernoulliSummands", "emSummands",
               "logSummands", "tailCandidates", "taylorTerms")
_ALGORITHM = "em-strip-firstpass-p-dyadiclog-degree-v1"


class _Stop(Exception):
    def __init__(self, reason):
        super().__init__(reason)
        self.reason = reason


def _bits(value):
    return max(1, value.bit_length())


def _exact(value, name):
    if isinstance(value, Q):
        return value
    if type(value) is int:
        # Conversion with denominator one does not grow the supplied integer.
        return Q(value)
    raise ValueError(name + " must be a Fraction or a non-bool integer")


def _validate_domain(real, imag, delta):
    if delta.numerator <= 0:
        raise ValueError("delta must be positive")
    # Exact strip validation without a potentially expanding cross-product.
    # Each quotient, remainder, ceil and subtraction is bounded by the supplied
    # positive denominator. No integer larger than existing input is formed.
    denominator = real.denominator
    lower, remainder = divmod(denominator, 8)
    if remainder:
        lower += 1
    if real.numerator < lower or real.numerator > denominator - lower:
        raise ValueError("s_re must be in the closed strip [1/8,7/8]")


class _Arithmetic:
    """Small local guards for this formula, without a generic algebra layer."""

    def __init__(self, limits):
        self.limits = limits
        self.phase = "admission"
        self.ledger = {name: 0 for name in _CATEGORIES}
        self.ledger["total"] = 0

    def bound(self, predicted):
        if predicted > self.limits["max_bits"]:
            raise _Stop("max_bits")

    def integer(self, value):
        self.bound(_bits(value))
        return value

    def rational(self, numerator, denominator=1):
        self.integer(numerator)
        self.integer(denominator)
        if denominator == 0:
            raise ValueError("zero rational denominator")
        # Fraction normalization/gcd never grows its input integer magnitudes.
        answer = Q(numerator, denominator)
        self.integer(answer.numerator)
        self.integer(answer.denominator)
        return answer

    def own(self, value):
        self.integer(value.numerator)
        self.integer(value.denominator)
        return value

    def iadd(self, left, right):
        self.integer(left)
        self.integer(right)
        if left == 0:
            return right
        if right == 0:
            return left
        self.bound(max(_bits(left), _bits(right)) + 1)
        return self.integer(left + right)

    def ineg(self, value):
        self.integer(value)
        # Sign change preserves bit length, including zero.
        return -value

    def isub(self, left, right):
        return self.iadd(left, self.ineg(right))

    def imul(self, left, right):
        self.integer(left)
        self.integer(right)
        if left == 0 or right == 0:
            return 0
        if left == 1:
            return right
        if right == 1:
            return left
        if left == -1:
            return self.ineg(right)
        if right == -1:
            return self.ineg(left)
        self.bound(_bits(left) + _bits(right))
        return self.integer(left * right)

    def idiv(self, numerator, denominator):
        self.integer(numerator)
        self.integer(denominator)
        if denominator <= 0:
            raise ValueError("integer divisor must be positive")
        # Floor division by an integer >=1 cannot increase absolute bit size.
        return self.integer(numerator // denominator)

    def iexact(self, numerator, denominator):
        self.integer(numerator)
        self.integer(denominator)
        if denominator <= 0 or numerator % denominator:
            raise ValueError("nonexact integer recurrence")
        return self.idiv(numerator, denominator)

    def ipow(self, base, exponent):
        self.integer(base)
        self.integer(exponent)
        if exponent < 0:
            raise ValueError("integer power exponent must be nonnegative")
        result = self.integer(1)
        remaining = exponent
        factor = base
        while remaining:
            if remaining % 2:
                result = self.imul(result, factor)
            remaining = self.idiv(remaining, 2)
            if remaining:
                factor = self.imul(factor, factor)
        return result

    def add(self, left, right):
        self.own(left)
        self.own(right)
        if left.numerator == 0:
            return right
        if right.numerator == 0:
            return left
        a = self.imul(left.numerator, right.denominator)
        b = self.imul(right.numerator, left.denominator)
        numerator = self.iadd(a, b)
        denominator = self.imul(left.denominator, right.denominator)
        return self.rational(numerator, denominator)

    def neg(self, value):
        self.own(value)
        return self.rational(self.ineg(value.numerator), value.denominator)

    def sub(self, left, right):
        return self.add(left, self.neg(right))

    def mul(self, left, right):
        self.own(left)
        self.own(right)
        numerator = self.imul(left.numerator, right.numerator)
        denominator = self.imul(left.denominator, right.denominator)
        return self.rational(numerator, denominator)

    def div(self, left, right):
        self.own(left)
        self.own(right)
        if right.numerator == 0:
            raise ValueError("zero rational divisor")
        return self.mul(left, self.rational(right.denominator, right.numerator))

    def absolute(self, value):
        self.own(value)
        return value if value.numerator >= 0 else self.neg(value)

    def compare(self, left, right):
        self.own(left)
        self.own(right)
        a = self.imul(left.numerator, right.denominator)
        b = self.imul(right.numerator, left.denominator)
        return (a > b) - (a < b)

    def ceil(self, value):
        self.own(value)
        answer = self.idiv(value.numerator, value.denominator)
        # Remainder is smaller than an already admitted denominator.
        if value.numerator % value.denominator:
            answer = self.iadd(answer, 1)
        return answer

    def gadd(self, left, right):
        return self.add(left[0], right[0]), self.add(left[1], right[1])

    def gmul(self, left, right):
        ac = self.mul(left[0], right[0])
        bd = self.mul(left[1], right[1])
        ad = self.mul(left[0], right[1])
        bc = self.mul(left[1], right[0])
        return self.sub(ac, bd), self.add(ad, bc)

    def gscale(self, value, scalar):
        return self.mul(value[0], scalar), self.mul(value[1], scalar)

    def norm_squared(self, value):
        return self.add(self.mul(value[0], value[0]), self.mul(value[1], value[1]))

    def gdiv(self, numerator, denominator):
        norm = self.norm_squared(denominator)
        if norm.numerator == 0:
            raise ValueError("zero Gaussian divisor")
        conjugate = denominator[0], self.neg(denominator[1])
        product = self.gmul(numerator, conjugate)
        return self.div(product[0], norm), self.div(product[1], norm)

    def charge(self, category):
        if self.ledger["total"] == self.limits["max_terms"]:
            raise _Stop("max_terms")
        # Both increments are bounded in advance by the admitted max_terms.
        self.ledger[category] += 1
        self.ledger["total"] += 1


def _order(arithmetic, height, delta):
    a = arithmetic
    a.phase = "order"
    half_delta = a.div(delta, a.rational(2))
    p = a.integer(1)
    while True:
        a.charge("orderCandidates")
        offset = a.iadd(a.imul(2, p), 1)
        n = a.ceil(a.add(height, a.rational(offset)))
        numerator = a.imul(4, n)
        denominator = a.imul(p, a.ipow(36, p))
        error = a.rational(numerator, denominator)
        if a.compare(error, half_delta) <= 0:
            theta = a.div(delta, a.rational(a.imul(18, n)))
            return p, n, error, theta
        if p == a.limits["max_order"]:
            raise _Stop("max_order")
        p = a.iadd(p, 1)


def _bernoulli_and_products(arithmetic, s, p):
    a = arithmetic
    a.phase = "bernoulli"
    two_p = a.imul(2, p)
    upper = a.iadd(two_p, 1)
    one, zero = a.rational(1), a.rational(0)
    numbers = [one]
    # Every range index is bounded by the pre-admitted upper integer.
    for m in range(1, upper):
        m_plus_one = a.iadd(m, 1)
        choose = a.integer(1)
        partial = zero
        for j in range(m):
            a.charge("bernoulliSummands")
            partial = a.add(partial, a.mul(a.rational(choose), numbers[j]))
            if j != a.isub(m, 1):
                factor = a.isub(m_plus_one, j)
                divisor = a.iadd(j, 1)
                choose = a.iexact(a.imul(choose, factor), divisor)
        numbers.append(a.neg(a.div(partial, a.rational(m_plus_one))))
    products = [(one, zero)]
    for j in range(two_p):
        factor = a.gadd(s, (a.rational(j), zero))
        products.append(a.gmul(products[-1], factor))
    return numbers, products


def _basic_log(arithmetic, argument, terms):
    a = arithmetic
    one, two, zero = a.rational(1), a.rational(2), a.rational(0)
    if a.compare(argument, one) < 0 or a.compare(argument, two) > 0:
        raise ValueError("basic log invariant: argument outside [1,2]")
    z = a.div(a.sub(argument, one), a.add(argument, one))
    squared = a.mul(z, z)
    power, partial = z, zero
    for j in range(terms):
        a.charge("logSummands")
        divisor = a.rational(a.iadd(a.imul(2, j), 1))
        partial = a.add(partial, a.div(a.mul(two, power), divisor))
        power = a.mul(power, squared)
    first_omitted = a.rational(a.iadd(a.imul(2, terms), 1))
    tail = a.div(a.mul(two, power), a.mul(first_omitted, a.sub(one, squared)))
    return {"partial": partial, "tail": tail}


def _logs(arithmetic, n, height, theta):
    a = arithmetic
    a.phase = "log"
    target = a.div(theta, a.add(height, a.rational(1)))
    upper = a.iadd(n, 1)
    rows = [{"n": 1, "log": None, "taylor": None,
             "value": (a.rational(1), a.rational(0))}]
    for index in range(2, upper):
        # h=bit_length(index)-1 is nonnegative and at most admitted index.
        exponent = a.integer(index.bit_length() - 1)
        reduced = a.rational(index, a.ipow(2, exponent))
        terms = a.integer(1)
        while True:
            # No cache: both series run for every tested dyadic M, even u=1.
            two = _basic_log(a, a.rational(2), terms)
            unit = _basic_log(a, reduced, terms)
            scale = a.rational(exponent)
            lower = a.add(a.mul(scale, two["partial"]), unit["partial"])
            upper_log = a.add(a.mul(scale, a.add(two["partial"], two["tail"])),
                              a.add(unit["partial"], unit["tail"]))
            width = a.sub(upper_log, lower)
            if a.compare(width, target) <= 0:
                midpoint = a.div(a.add(lower, upper_log), a.rational(2))
                record = {"M": terms, "exponent": exponent, "reduced": reduced,
                          "log2": two, "unit": unit,
                          "bounds": (lower, upper_log), "midpoint": midpoint}
                rows.append({"n": index, "log": record, "taylor": None, "value": None})
                break
            terms = a.imul(terms, 2)
    return rows


def _taylors(arithmetic, s, rows, theta):
    a = arithmetic
    a.phase = "taylor"
    target = a.div(theta, a.rational(2))
    one, zero = a.rational(1), a.rational(0)
    for row in rows[1:]:
        z = a.gscale(s, a.neg(row["log"]["midpoint"]))
        l1 = a.add(a.absolute(z[0]), a.absolute(z[1]))
        magnitude = max(1, a.ceil(l1))
        magnitude = a.integer(magnitude)
        exponential = a.ipow(3, a.iadd(magnitude, 1))
        degree, power, factorial = a.integer(0), magnitude, a.integer(1)
        while True:
            a.charge("tailCandidates")
            tail = a.rational(a.imul(exponential, power), factorial)
            if a.compare(tail, target) <= 0:
                break
            degree = a.iadd(degree, 1)
            power = a.imul(power, magnitude)
            factorial = a.imul(factorial, a.iadd(degree, 1))
        upper = a.iadd(degree, 1)
        term, partial = (one, zero), (zero, zero)
        for j in range(upper):
            a.charge("taylorTerms")
            partial = a.gadd(partial, term)
            if j != degree:
                divisor = a.rational(a.iadd(j, 1))
                product = a.gmul(term, z)
                term = a.div(product[0], divisor), a.div(product[1], divisor)
        row["taylor"] = {"B": magnitude, "K": degree, "tail": tail}
        row["value"] = partial


def _assemble(arithmetic, s, p, n, numbers, products, rows, error, theta, delta):
    a = arithmetic
    a.phase = "assembly"
    one, zero = a.rational(1), a.rational(0)
    coefficient = a.gdiv((a.rational(n), zero), (a.sub(s[0], one), s[1]))
    coefficient = a.gadd(coefficient, (a.rational(1, 2), zero))
    factorial = a.integer(1)
    next_factor = a.integer(1)
    upper = a.iadd(p, 1)
    for k in range(1, upper):
        even = a.imul(2, k)
        after_even = a.iadd(even, 1)
        while next_factor < after_even:
            factorial = a.imul(factorial, next_factor)
            next_factor = a.iadd(next_factor, 1)
        odd = a.isub(even, 1)
        weight = a.div(numbers[even], a.rational(factorial))
        weight = a.div(weight, a.rational(a.ipow(n, odd)))
        coefficient = a.gadd(coefficient, a.gscale(products[odd], weight))
    squared = a.norm_squared(coefficient)
    bound = a.iadd(a.imul(8, n), 1)
    if a.compare(squared, a.rational(a.imul(bound, bound))) > 0:
        raise ValueError("coefficient norm invariant failed")
    center = zero, zero
    for row in rows[:-1]:
        center = a.gadd(center, row["value"])
    center = a.gadd(center, a.gmul(coefficient, rows[-1]["value"]))
    radius = a.add(error, a.mul(a.rational(a.imul(9, n)), theta))
    if a.compare(radius, delta) > 0:
        raise ValueError("requested radius invariant failed")
    square = {part: (a.sub(center[j], radius), a.add(center[j], radius))
              for j, part in enumerate(("real", "imag"))}
    return coefficient, squared, center, radius, square


def _ratio(arithmetic, value):
    arithmetic.own(value)
    return {"num_hex": hex(value.numerator), "den_hex": hex(value.denominator)}


def _gaussian(arithmetic, value):
    return {"real": _ratio(arithmetic, value[0]), "imag": _ratio(arithmetic, value[1])}


def _interval(arithmetic, value):
    lower, upper = value
    return {"lower": _ratio(arithmetic, lower), "upper": _ratio(arithmetic, upper),
            "width": _ratio(arithmetic, arithmetic.sub(upper, lower))}


def _term_record(arithmetic, row):
    a = arithmetic
    if row["n"] == 1:
        return {"n": 1, "log": None, "taylor": None, "value": _gaussian(a, row["value"])}
    log = row["log"]
    basic = lambda pair: {key: _ratio(a, pair[key]) for key in ("partial", "tail")}
    log_record = {"M": log["M"], "exponent": log["exponent"],
                  "reduced": _ratio(a, log["reduced"]), "log2": basic(log["log2"]),
                  "unit": basic(log["unit"]), "bounds": _interval(a, log["bounds"]),
                  "midpoint": _ratio(a, log["midpoint"])}
    taylor = row["taylor"]
    return {"n": row["n"], "log": log_record,
            "taylor": {"B": taylor["B"], "K": taylor["K"],
                       "tail": _ratio(a, taylor["tail"])},
            "value": _gaussian(a, row["value"])}


def _source_sha():
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def certify_point(s_re, s_im, delta, *, max_order, max_terms, max_bits):
    """Return the strict JSON-compatible PointResult contract in README.md.

    This bounded realization can refuse an otherwise valid mathematical input.
    It never claims an enclosure from partial work, or authenticates a host run.
    """
    real = _exact(s_re, "s_re")
    imag = _exact(s_im, "s_im")
    precision = _exact(delta, "delta")
    limits = {"max_order": max_order, "max_terms": max_terms, "max_bits": max_bits}
    for name, limit in limits.items():
        if type(limit) is not int or limit < 1:
            raise ValueError(name + " must be a positive non-bool integer")
    a = _Arithmetic(limits)
    certificate = None
    try:
        for limit in limits.values():
            a.integer(limit)
        for scalar in (real, imag, precision):
            a.own(scalar)
        # Only admitted inputs may take part in domain arithmetic. Although
        # domain validation is nonexpanding, an unadmitted denominator can be
        # larger than max_bits and must not produce new owned integers first.
        _validate_domain(real, imag, precision)
        height = a.absolute(imag)
        height_ceiling = a.ceil(height)
        # N_1+1=ceil(T)+4. This equivalent admission predicate avoids forming
        # an oversized N_1 or an expanding rational T+3 cross-product. The
        # subtraction below is nonnegative and bounded by admitted max_terms.
        if max_terms < 4:
            raise _Stop("max_terms")
        available_height = max_terms - 4
        if height_ceiling > available_height:
            raise _Stop("max_terms")
        initial_sha = _source_sha()
        p, n, error, theta = _order(a, height, precision)
        s = real, imag
        numbers, products = _bernoulli_and_products(a, s, p)
        # This admitted block accounts for the eventual finite main sum and
        # correction terms; actual evaluation follows logs then Taylor phases.
        em_count = a.iadd(a.isub(n, 1), p)
        for _ in range(em_count):
            a.charge("emSummands")
        rows = _logs(a, n, height, theta)
        _taylors(a, s, rows, theta)
        coefficient, squared, center, radius, square = _assemble(
            a, s, p, n, numbers, products, rows, error, theta, precision)
        certificate = {
            "schema": "omega.rational-em.point-certificate.v1", "algorithm": _ALGORITHM,
            "input": {"s_re": _ratio(a, real), "s_im": _ratio(a, imag),
                      "delta": _ratio(a, precision)},
            "limits": dict(limits), "ledger": dict(a.ledger),
            "producer": {"file": "zeta_em.py", "sha256": initial_sha},
            "order": {"P": p, "N": n, "T": _ratio(a, height),
                      "E": _ratio(a, error), "theta": _ratio(a, theta)},
            "bernoulli": [_ratio(a, number) for number in numbers],
            "pochhammer": [_gaussian(a, product) for product in products],
            "coefficient": {"value": _gaussian(a, coefficient),
                            "normSquared": _ratio(a, squared)},
            "terms": [_term_record(a, row) for row in rows],
            "center": _gaussian(a, center), "radius": _ratio(a, radius),
            "square": {part: _interval(a, square[part]) for part in ("real", "imag")},
        }
        if _source_sha() != initial_sha:
            raise ValueError("producer source changed during evaluation")
        status, reason, phase = "success", None, "complete"
    except _Stop as stopped:
        certificate = None
        status = "resource_refused" if a.phase == "admission" else "unverified"
        reason, phase = stopped.reason, a.phase
    return {"schema": "omega.rational-em.point-result.v1", "status": status,
            "reason": reason, "stoppedPhase": phase, "limits": dict(limits),
            "ledger": dict(a.ledger), "certificate": certificate,
            "metadata": {"utc": datetime.now(timezone.utc).isoformat()}}


def _cli_limit(text):
    # Independent frontend admission: at most 18 decimal digits (<2**60).
    # This precedes, and is not governed by, the later point API max_bits.
    if not text or len(text) > 18 or not text.isascii() or not text.isdecimal():
        raise ValueError("CLI limit must have at most 18 positive decimal digits")
    if text[0] == "0":
        raise ValueError("CLI limit must be canonical and positive")
    return int(text)


def _cli_rational(text, max_bits):
    pieces = text.split("/")
    if len(pieces) not in (1, 2):
        raise ValueError("CLI rational must be a decimal integer or numerator/denominator")
    integers = []
    for piece in pieces:
        digits = piece[1:] if piece.startswith("-") else piece
        if not digits or not digits.isascii() or not digits.isdecimal():
            raise ValueError("CLI rationals do not admit decimal points or exponents")
        # len checks precede construction of the integer value.
        if len(digits) > max_bits // 4:
            raise ValueError("CLI rational token exceeds max_bits")
        if (len(digits) > 1 and digits[0] == "0") or piece == "-0":
            raise ValueError("CLI rational token must be canonical")
        value = int(piece)
        if _bits(value) > max_bits:
            raise ValueError("CLI rational value exceeds max_bits")
        integers.append(value)
    numerator = integers[0]
    denominator = integers[1] if len(integers) == 2 else 1
    if denominator <= 0:
        raise ValueError("CLI rational denominator must be positive")
    return Q(numerator, denominator)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--s-re", required=True)
    parser.add_argument("--s-im", required=True)
    parser.add_argument("--delta", required=True)
    parser.add_argument("--max-order", required=True)
    parser.add_argument("--max-terms", required=True)
    parser.add_argument("--max-bits", required=True)
    args = parser.parse_args()
    try:
        limits = {"max_order": _cli_limit(args.max_order),
                  "max_terms": _cli_limit(args.max_terms),
                  "max_bits": _cli_limit(args.max_bits)}
        result = certify_point(_cli_rational(args.s_re, limits["max_bits"]),
                               _cli_rational(args.s_im, limits["max_bits"]),
                               _cli_rational(args.delta, limits["max_bits"]), **limits)
    except ValueError as problem:
        parser.error(str(problem))
    print(json.dumps(result, ensure_ascii=True, allow_nan=False, separators=(",", ":")))
    return 0 if result["status"] == "success" else 2


if __name__ == "__main__":
    raise SystemExit(main())
