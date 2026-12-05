"""Independent exact replay of rational EM point certificates.

Only the sibling producer's bytes may be hashed; no producer is imported or run.
Replay retains the stated classical PAPER trust, not kernel or host-run evidence.
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import re


ROOT = Path(__file__).resolve().parent
RESULT_SCHEMA = "omega.rational-em.point-result.v1"
CERT_SCHEMA = "omega.rational-em.point-certificate.v1"
ALGORITHM = "em-strip-firstpass-p-dyadiclog-degree-v1"
CATEGORIES = ("orderCandidates", "bernoulliSummands", "emSummands",
              "logSummands", "tailCandidates", "taylorTerms")
RESULT_KEYS = {"schema", "status", "reason", "stoppedPhase", "limits",
               "ledger", "certificate", "metadata"}
CERT_KEYS = {"schema", "algorithm", "input", "limits", "ledger", "producer",
             "order", "bernoulli", "pochhammer", "coefficient", "terms",
             "center", "radius", "square"}
HEX = re.compile(r"(?:0x0|-?0x[1-9a-f][0-9a-f]*)\Z")
DECIMAL = re.compile(r"(?:0|-?[1-9][0-9]*)\Z")


def _need(condition, message):
    if not condition:
        raise ValueError(message)


def _positive(value, name):
    _need(type(value) is int and value >= 1, name + ": positive integer required")
    return value


def _bits(value):
    return max(1, abs(value).bit_length())


def _hex_preflight(text, cap):
    _need(type(text) is str and HEX.fullmatch(text) is not None, "fraction_format")
    unsigned = text[1:] if text.startswith("-") else text
    digits = len(unsigned) - 2
    _need(4 * digits <= cap, "fraction_token_bits")


def _scan_tree(value, cap, integer_bits=True):
    """No integer conversion: inspect every numeric/hex field before decoding Q."""
    pending = [(value, False)]
    active, completed = set(), set()
    while pending:
        item, leaving = pending.pop()
        if type(item) in (dict, list):
            identity = id(item)
            if leaving:
                active.remove(identity)
                completed.add(identity)
                continue
            _need(identity not in active, "json_cycle")
            if identity in completed:
                continue
            active.add(identity)
            pending.append((item, True))
        if type(item) is dict:
            for key, child in item.items():
                _need(type(key) is str, "json_key")
                if key in ("num_hex", "den_hex"):
                    _hex_preflight(child, cap)
                pending.append((child, False))
        elif type(item) is list:
            pending.extend((child, False) for child in item)
        elif type(item) is int:
            if integer_bits:
                _need(_bits(item) <= cap, "max_bits: record integer")
        elif type(item) is float:
            raise ValueError("json_float")
        elif type(item) is bool:
            raise ValueError("json_bool")
        else:
            _need(item is None or type(item) is str, "json_type")


def load_result(path, *, max_record_bytes, max_parse_bits):
    """Read at most max+1 bytes, then parse under independent caller-owned caps."""
    _positive(max_record_bytes, "max_record_bytes")
    _positive(max_parse_bits, "max_parse_bits")

    def integer(token):
        _need(DECIMAL.fullmatch(token) is not None, "integer_token_format")
        digits = len(token) - (1 if token.startswith("-") else 0)
        _need(4 * digits <= max_parse_bits, "integer_token_bits")
        value = int(token)
        _need(_bits(value) <= max_parse_bits, "integer_token_bits")
        return value

    def floating(_):
        raise ValueError("json_float")

    def constant(_):
        raise ValueError("json_constant")

    def pairs(rows):
        result = {}
        for key, value in rows:
            _need(key not in result, "duplicate_key")
            result[key] = value
        return result

    try:
        with Path(path).open("rb") as handle:
            raw = handle.read(max_record_bytes + 1)
    except (OSError, OverflowError) as error:
        raise ValueError("record_bytes: bounded read failed") from error
    _need(len(raw) <= max_record_bytes, "record_bytes")
    try:
        text = raw.decode("utf-8", errors="strict")
    except UnicodeDecodeError as error:
        raise ValueError("utf8") from error
    try:
        result = json.loads(text, parse_int=integer, parse_float=floating,
                            parse_constant=constant, object_pairs_hook=pairs)
    except (json.JSONDecodeError, RecursionError) as error:
        raise ValueError("json_syntax") from error
    _need(type(result) is dict, "result_schema")
    _scan_tree(result, max_parse_bits)
    return result


class _Arithmetic:
    """Own conservative integer/rational operations; no CPython scratch hard cap."""

    def __init__(self, max_order, max_terms, max_bits):
        self.max_order = _positive(max_order, "max_order")
        self.max_terms = _positive(max_terms, "max_terms")
        self.max_bits = _positive(max_bits, "max_bits")
        for value in (max_order, max_terms, max_bits):
            self.integer(value)
        self.ledger = {name: 0 for name in CATEGORIES}
        self.ledger["total"] = 0

    def integer(self, value):
        _need(type(value) is int, "integer required")
        _need(_bits(value) <= self.max_bits, "max_bits")
        return value

    def reserve(self, estimate):
        _need(estimate <= self.max_bits, "max_bits: controlled intermediate")

    def add_int(self, a, b):
        self.integer(a)
        self.integer(b)
        self.reserve(max(_bits(a), _bits(b)) + 1)
        return self.integer(a + b)

    def mul_int(self, a, b):
        self.integer(a)
        self.integer(b)
        self.reserve(_bits(a) + _bits(b))
        return self.integer(a * b)

    def power_int(self, base, exponent):
        self.integer(base)
        self.integer(exponent)
        _need(exponent >= 0, "nonnegative power")
        value = self.integer(1)
        while exponent:
            if exponent & 1:
                value = self.mul_int(value, base)
            exponent >>= 1
            if exponent:
                base = self.mul_int(base, base)
        return value

    def fraction(self, numerator, denominator=1):
        self.integer(numerator)
        self.integer(denominator)
        _need(denominator != 0, "zero denominator")
        value = Q(numerator, denominator)
        self.integer(value.numerator)
        self.integer(value.denominator)
        return value

    def check_q(self, value):
        _need(type(value) is Q, "internal rational required")
        self.integer(value.numerator)
        self.integer(value.denominator)
        return value

    def add(self, a, b):
        self.check_q(a)
        self.check_q(b)
        self.reserve(max(_bits(a.numerator) + _bits(b.denominator),
                         _bits(b.numerator) + _bits(a.denominator)) + 1)
        self.reserve(_bits(a.denominator) + _bits(b.denominator))
        n = self.add_int(self.mul_int(a.numerator, b.denominator),
                         self.mul_int(b.numerator, a.denominator))
        d = self.mul_int(a.denominator, b.denominator)
        return self.fraction(n, d)

    def neg(self, a):
        self.check_q(a)
        return self.fraction(-a.numerator, a.denominator)

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def mul(self, a, b):
        self.check_q(a)
        self.check_q(b)
        self.reserve(_bits(a.numerator) + _bits(b.numerator))
        self.reserve(_bits(a.denominator) + _bits(b.denominator))
        return self.fraction(self.mul_int(a.numerator, b.numerator),
                             self.mul_int(a.denominator, b.denominator))

    def div(self, a, b):
        self.check_q(a)
        self.check_q(b)
        _need(b != 0, "zero denominator")
        self.reserve(_bits(a.numerator) + _bits(b.denominator))
        self.reserve(_bits(a.denominator) + _bits(b.numerator))
        return self.fraction(self.mul_int(a.numerator, b.denominator),
                             self.mul_int(a.denominator, b.numerator))

    def power(self, a, exponent):
        self.check_q(a)
        self.integer(exponent)
        _need(exponent >= 0, "nonnegative power")
        value = self.fraction(1)
        while exponent:
            if exponent & 1:
                value = self.mul(value, a)
            exponent >>= 1
            if exponent:
                a = self.mul(a, a)
        return value

    def absolute(self, a):
        self.check_q(a)
        return self.fraction(abs(a.numerator), a.denominator)

    def ceil(self, a):
        self.check_q(a)
        return self.integer(-((-a.numerator) // a.denominator))

    def compare(self, a, b):
        """Guard cross products even when a comparison, rather than Q arithmetic, uses them."""
        self.check_q(a)
        self.check_q(b)
        left = self.mul_int(a.numerator, b.denominator)
        right = self.mul_int(b.numerator, a.denominator)
        return (left > right) - (left < right)

    def charge(self, category, count=1):
        self.integer(count)
        _need(count >= 0, "negative ledger charge")
        total = self.add_int(self.ledger["total"], count)
        _need(total <= self.max_terms, "max_terms")
        charged = self.add_int(self.ledger[category], count)
        self.ledger[category] = charged
        self.ledger["total"] = total


def _keys(obj, names, label):
    _need(type(obj) is dict and set(obj) == set(names), label + ": keys")
    return obj


def _integer(value, arithmetic, label, minimum=0):
    arithmetic.integer(value)
    _need(value >= minimum, label)
    return value


def _decode_q(obj, arithmetic):
    _keys(obj, ("num_hex", "den_hex"), "rational")
    for text in obj.values():
        _hex_preflight(text, arithmetic.max_bits)
    numerator = arithmetic.integer(int(obj["num_hex"], 16))
    denominator = arithmetic.integer(int(obj["den_hex"], 16))
    _need(denominator > 0, "positive denominator")
    value = arithmetic.fraction(numerator, denominator)
    _need(value.numerator == numerator and value.denominator == denominator,
          "unreduced fraction")
    return value


def _decode_g(obj, arithmetic):
    _keys(obj, ("real", "imag"), "Gaussian")
    return _decode_q(obj["real"], arithmetic), _decode_q(obj["imag"], arithmetic)


def _equal_q(saved, expected, arithmetic, label):
    _need(_decode_q(saved, arithmetic) == expected, label)


def _equal_g(saved, expected, arithmetic, label):
    _need(_decode_g(saved, arithmetic) == expected, label)


def _interval(saved, lower, upper, arithmetic, label):
    _keys(saved, ("lower", "upper", "width"), label)
    _need(arithmetic.compare(lower, upper) <= 0, "internal interval order")
    _equal_q(saved["lower"], lower, arithmetic, label + " lower")
    _equal_q(saved["upper"], upper, arithmetic, label + " upper")
    _equal_q(saved["width"], arithmetic.sub(upper, lower), arithmetic, label + " width")


def _gadd(a, b, op):
    return op.add(a[0], b[0]), op.add(a[1], b[1])


def _gneg(a, op):
    return op.neg(a[0]), op.neg(a[1])


def _gsub(a, b, op):
    return _gadd(a, _gneg(b, op), op)


def _gmul(a, b, op):
    return (op.sub(op.mul(a[0], b[0]), op.mul(a[1], b[1])),
            op.add(op.mul(a[0], b[1]), op.mul(a[1], b[0])))


def _gscale(a, scalar, op):
    return op.mul(a[0], scalar), op.mul(a[1], scalar)


def _gdiv(a, b, op):
    denominator = op.add(op.mul(b[0], b[0]), op.mul(b[1], b[1]))
    _need(denominator.numerator > 0, "Gaussian zero divisor")
    conjugate = b[0], op.neg(b[1])
    product = _gmul(a, conjugate, op)
    return op.div(product[0], denominator), op.div(product[1], denominator)


def _limits(saved, op):
    _keys(saved, ("max_order", "max_terms", "max_bits"), "limits")
    for name, value in saved.items():
        _integer(value, op, "positive " + name, 1)
    return saved


def _ledger(saved, op, limits):
    _keys(saved, CATEGORIES + ("total",), "ledger")
    total = op.integer(0)
    for name in CATEGORIES:
        _integer(saved[name], op, "nonnegative ledger")
        total = op.add_int(total, saved[name])
    _integer(saved["total"], op, "nonnegative ledger total")
    _need(total == saved["total"] <= limits["max_terms"], "ledger total")
    _need(saved["orderCandidates"] <= limits["max_order"], "record order cap")
    _need(total <= op.max_terms and saved["orderCandidates"] <= op.max_order,
          "checker admission")
    return saved


def _claimed_output_bits(result, cap):
    """Check exact emitted sizes, without using the record cap for replay work."""
    pending = [result]
    visited = set()
    while pending:
        item = pending.pop()
        if type(item) in (dict, list):
            if id(item) in visited:
                continue
            visited.add(id(item))
        if type(item) is dict:
            for name, value in item.items():
                if name in ("num_hex", "den_hex"):
                    _need(_bits(int(value, 16)) <= cap, "claimed max_bits: fraction")
                pending.append(value)
        elif type(item) is list:
            pending.extend(item)
        elif type(item) is int:
            _need(_bits(item) <= cap, "claimed max_bits: integer")


def _order(height, delta, op):
    two = op.fraction(2)
    p = op.integer(1)
    while p <= op.max_order:
        op.charge("orderCandidates")
        target = op.add(height, op.fraction(op.add_int(op.mul_int(2, p), 1)))
        n = op.ceil(target)
        numerator = op.fraction(op.mul_int(4, n))
        denominator = op.fraction(op.mul_int(p, op.power_int(36, p)))
        error = op.div(numerator, denominator)
        if op.compare(error, op.div(delta, two)) <= 0:
            theta = op.div(delta, op.fraction(op.mul_int(18, n)))
            return p, n, error, theta
        if p == op.max_order:
            break
        p = op.add_int(p, 1)
    raise ValueError("max_order")


def _bernoulli_and_factorials(p, op):
    end = op.mul_int(2, p)
    factorials = [op.integer(1)]
    for j in range(1, op.add_int(end, 2)):
        factorials.append(op.mul_int(factorials[-1], j))
    # Coefficients b_m=B_m/m! of t/(exp(t)-1); distinct from binomial rows.
    normalized = [op.fraction(1)]
    values = [op.fraction(1)]
    for m in range(1, end + 1):
        total = op.fraction(0)
        for j in range(m):
            op.charge("bernoulliSummands")
            total = op.add(total, op.div(normalized[j], op.fraction(factorials[m-j+1])))
        coefficient = op.neg(total)
        normalized.append(coefficient)
        values.append(op.mul(coefficient, op.fraction(factorials[m])))
    return values, factorials


def _basic_log(unit, terms, op):
    zero, one, two = op.fraction(0), op.fraction(1), op.fraction(2)
    z = op.div(op.sub(unit, one), op.add(unit, one))
    partial = zero
    for j in range(terms):
        op.charge("logSummands")
        exponent = op.add_int(op.mul_int(2, j), 1)
        term = op.div(op.power(z, exponent), op.fraction(exponent))
        partial = op.add(partial, op.mul(two, term))
    exponent = op.add_int(op.mul_int(2, terms), 1)
    tail = op.div(op.mul(two, op.power(z, exponent)),
                  op.mul(op.fraction(exponent), op.sub(one, op.mul(z, z))))
    return partial, tail


def _canonical_log(n, threshold, op):
    # Bit-length range reduction is exact for this positive integer input.
    exponent = n.bit_length() - 1
    power_two = op.power_int(2, exponent)
    unit = op.fraction(n, power_two)
    _need(op.compare(op.fraction(1), unit) <= 0
          and op.compare(unit, op.fraction(2)) < 0, "unit range")
    terms = 1
    while True:
        two_partial, two_tail = _basic_log(op.fraction(2), terms, op)
        unit_partial, unit_tail = _basic_log(unit, terms, op)
        lower = op.add(op.mul(op.fraction(exponent), two_partial), unit_partial)
        upper = op.add(op.mul(op.fraction(exponent), op.add(two_partial, two_tail)),
                       op.add(unit_partial, unit_tail))
        width = op.sub(upper, lower)
        if op.compare(width, threshold) <= 0:
            midpoint = op.div(op.add(lower, upper), op.fraction(2))
            return (terms, exponent, unit, two_partial, two_tail,
                    unit_partial, unit_tail, lower, upper, midpoint)
        terms = op.mul_int(terms, 2)


def _check_log(saved, expected, op):
    names = ("M", "exponent", "reduced", "log2", "unit", "bounds", "midpoint")
    _keys(saved, names, "log")
    (terms, exponent, unit, lp, lt, up, ut, lower, upper, midpoint) = expected
    _integer(saved["M"], op, "log M", 1)
    _need(saved["M"] == terms, "noncanonical log M")
    _integer(saved["exponent"], op, "log exponent")
    _need(saved["exponent"] == exponent, "log exponent")
    _equal_q(saved["reduced"], unit, op, "reduced unit")
    for name, part, tail in (("log2", lp, lt), ("unit", up, ut)):
        _keys(saved[name], ("partial", "tail"), name)
        _equal_q(saved[name]["partial"], part, op, name + " partial")
        _equal_q(saved[name]["tail"], tail, op, name + " tail")
    _interval(saved["bounds"], lower, upper, op, "log bounds")
    _equal_q(saved["midpoint"], midpoint, op, "log midpoint")


def _canonical_degree(argument, theta, op):
    magnitude = op.add(op.absolute(argument[0]), op.absolute(argument[1]))
    bound = max(1, op.ceil(magnitude))
    op.integer(bound)
    coefficient = None
    degree = 0
    while True:
        op.charge("tailCandidates")
        if coefficient is None:
            coefficient = op.power_int(3, op.add_int(bound, 1))
        exponent = op.add_int(degree, 1)
        # Rebuild each candidate by guarded integer powers/factorial products.
        power = op.power_int(bound, exponent)
        factorial = op.integer(1)
        for j in range(1, exponent + 1):
            factorial = op.mul_int(factorial, j)
        tail = op.fraction(op.mul_int(coefficient, power), factorial)
        if op.compare(tail, op.div(theta, op.fraction(2))) <= 0:
            return bound, degree, tail
        degree = op.add_int(degree, 1)


def _taylor(argument, degree, op):
    zero, one = op.fraction(0), op.fraction(1)
    value = (zero, zero)
    factorial = op.integer(1)
    for j in range(degree + 1):
        op.charge("taylorTerms")
        if j:
            factorial = op.mul_int(factorial, j)
        # Binary Gaussian powering, not a running term recurrence.
        power = (one, zero)
        factor = argument
        exponent = j
        while exponent:
            if exponent & 1:
                power = _gmul(power, factor, op)
            exponent >>= 1
            if exponent:
                factor = _gmul(factor, factor, op)
        term = _gscale(power, op.fraction(1, factorial), op)
        value = _gadd(value, term, op)
    return value


def _source_identity(saved):
    _keys(saved, ("file", "sha256"), "producer")
    _need(saved["file"] == "zeta_em.py" and type(saved["sha256"]) is str
          and re.fullmatch(r"[0-9a-f]{64}", saved["sha256"]) is not None,
          "producer identity")
    # Read/hash only: source bytes are not parsed, imported or executed.
    hasher = hashlib.sha256()
    try:
        with (ROOT / "zeta_em.py").open("rb") as handle:
            while True:
                block = handle.read(65536)
                if not block:
                    break
                hasher.update(block)
    except OSError as error:
        raise ValueError("producer source unavailable") from error
    _need(hasher.hexdigest() == saved["sha256"], "producer source identity")
    return saved["sha256"]


def verify_result(result, *, max_order, max_terms, max_bits):
    """Replay a canonical complete proof record under checker-owned caps.

    Non-success gives no analytic certificate and does not authenticate its
    stated stopping cause. A later valid choice is rejected only as noncanonical.
    """
    op = _Arithmetic(max_order, max_terms, max_bits)
    _scan_tree(result, max_bits)
    _keys(result, RESULT_KEYS, "result")
    _need(result["schema"] == RESULT_SCHEMA, "result schema")
    limits = _limits(result["limits"], op)
    ledger = _ledger(result["ledger"], op, limits)
    _keys(result["metadata"], ("utc",), "metadata")
    utc = result["metadata"]["utc"]
    _need(utc is None or (type(utc) is str and utc), "utc metadata")
    status = result["status"]
    _need(type(status) is str and status in ("success", "resource_refused", "unverified"),
          "result status")
    if status != "success":
        _need(result["certificate"] is None
              and result["reason"] in ("max_order", "max_terms", "max_bits"),
              "non-success has no proof")
        phases = ("admission",) if status == "resource_refused" else (
            "order", "bernoulli", "log", "taylor", "assembly")
        _need(result["stoppedPhase"] in phases, "non-success phase")
        return {"status": "NO_ANALYTIC_CERTIFICATE", "recordedStatus": status,
                "scope": "Structure only; no analytic result or host/cause authentication."}

    _need(result["reason"] is None and result["stoppedPhase"] == "complete",
          "success fields")
    cert = _keys(result["certificate"], CERT_KEYS, "certificate")
    _need(cert["schema"] == CERT_SCHEMA and cert["algorithm"] == ALGORITHM,
          "certificate algorithm")
    _limits(cert["limits"], op)
    _ledger(cert["ledger"], op, limits)
    _need(cert["limits"] == limits and cert["ledger"] == ledger, "copied limits/ledger")
    _claimed_output_bits(result, limits["max_bits"])
    _keys(cert["input"], ("s_re", "s_im", "delta"), "input")
    real = _decode_q(cert["input"]["s_re"], op)
    imag = _decode_q(cert["input"]["s_im"], op)
    delta = _decode_q(cert["input"]["delta"], op)
    _need(op.compare(op.fraction(1, 8), real) <= 0
          and op.compare(real, op.fraction(7, 8)) <= 0
          and delta.numerator > 0, "input domain")
    height = op.absolute(imag)
    s = (real, imag)
    zero, one = op.fraction(0), op.fraction(1)

    # First P is checked before theta, table lengths, or any saved dependent value.
    p, n, error, theta = _order(height, delta, op)
    _keys(cert["order"], ("P", "N", "T", "E", "theta"), "order")
    _integer(cert["order"]["P"], op, "P", 1)
    _need(cert["order"]["P"] == p, "noncanonical order P")
    _need(p <= limits["max_order"], "declared max_order")
    _integer(cert["order"]["N"], op, "N", 1)
    _need(cert["order"]["N"] == n, "order N")
    _equal_q(cert["order"]["T"], height, op, "height")
    _equal_q(cert["order"]["E"], error, op, "remainder")
    _equal_q(cert["order"]["theta"], theta, op, "theta")

    length = op.add_int(op.mul_int(2, p), 1)
    _need(type(cert["bernoulli"]) is list and len(cert["bernoulli"]) == length,
          "complete Bernoulli table")
    _need(type(cert["pochhammer"]) is list and len(cert["pochhammer"]) == length,
          "complete Pochhammer table")
    _need(type(cert["terms"]) is list and len(cert["terms"]) == n, "complete term table")
    bernoulli, factorials = _bernoulli_and_factorials(p, op)
    for saved, actual in zip(cert["bernoulli"], bernoulli):
        _equal_q(saved, actual, op, "Bernoulli recurrence")
    products = [(one, zero)]
    for j in range(op.mul_int(2, p)):
        factor = _gadd(s, (op.fraction(j), zero), op)
        products.append(_gmul(products[-1], factor, op))
    for saved, actual in zip(cert["pochhammer"], products):
        _equal_g(saved, actual, op, "Pochhammer product")

    op.charge("emSummands", op.add_int(n - 1, p))
    coefficient = _gadd(_gdiv((op.fraction(n), zero),
                              _gsub(s, (one, zero), op), op),
                         (op.fraction(1, 2), zero), op)
    for k in range(1, p + 1):
        degree = op.add_int(op.mul_int(2, k), -1)
        scalar = op.div(bernoulli[2*k], op.fraction(factorials[2*k]))
        scalar = op.div(scalar, op.fraction(op.power_int(n, degree)))
        coefficient = _gadd(coefficient, _gscale(products[degree], scalar, op), op)
    _keys(cert["coefficient"], ("value", "normSquared"), "coefficient")
    _equal_g(cert["coefficient"]["value"], coefficient, op, "coefficient value")
    norm_square = op.add(op.mul(coefficient[0], coefficient[0]),
                         op.mul(coefficient[1], coefficient[1]))
    _equal_q(cert["coefficient"]["normSquared"], norm_square, op, "coefficient norm")
    norm_bound = op.add_int(op.mul_int(8, n), 1)
    _need(op.compare(norm_square, op.fraction(op.mul_int(norm_bound, norm_bound))) <= 0,
          "coefficient bound")

    # Finish all log searches in increasing n before any Taylor search/sum.
    # This preserves the frozen phase order as well as its no-cache ledger.
    arguments = []
    threshold = op.div(theta, op.add(height, one))
    for index, row in enumerate(cert["terms"], 1):
        _keys(row, ("n", "log", "taylor", "value"), "term")
        _integer(row["n"], op, "term n", 1)
        _need(row["n"] == index, "ordered complete terms")
        if index == 1:
            _need(row["log"] is None and row["taylor"] is None, "exact first term")
            _equal_g(row["value"], (one, zero), op, "exact first value")
            arguments.append(None)
        else:
            log_data = _canonical_log(index, threshold, op)
            _check_log(row["log"], log_data, op)
            arguments.append(_gscale(_gneg(s, op), log_data[-1], op))

    values = [(one, zero)]
    for row, argument in zip(cert["terms"][1:], arguments[1:]):
        bound, degree, tail = _canonical_degree(argument, theta, op)
        _keys(row["taylor"], ("B", "K", "tail"), "Taylor")
        _integer(row["taylor"]["K"], op, "Taylor degree")
        _need(row["taylor"]["K"] == degree, "noncanonical Taylor K")
        _integer(row["taylor"]["B"], op, "Taylor bound", 1)
        _need(row["taylor"]["B"] == bound, "Taylor argument bound")
        _equal_q(row["taylor"]["tail"], tail, op, "Taylor tail")
        actual = _taylor(argument, degree, op)
        _equal_g(row["value"], actual, op, "Taylor value")
        values.append(actual)

    center = (zero, zero)
    for term in values[:-1]:
        center = _gadd(center, term, op)
    center = _gadd(center, _gmul(coefficient, values[-1], op), op)
    radius = op.add(error, op.mul(op.fraction(op.mul_int(9, n)), theta))
    _need(op.compare(radius, delta) <= 0, "radius target")
    _equal_g(cert["center"], center, op, "finite formula center")
    _equal_q(cert["radius"], radius, op, "radius")
    _keys(cert["square"], ("real", "imag"), "square")
    for name, value in zip(("real", "imag"), center):
        _interval(cert["square"][name], op.sub(value, radius),
                  op.add(value, radius), op, name + " square")
    _need(op.ledger == ledger, "exact no-cache ledger")
    producer_hash = _source_identity(cert["producer"])
    return {"status": "PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY",
            "algorithm": ALGORITHM, "P": p, "N": n, "ledger": dict(op.ledger),
            "producerSHA256": producer_hash,
            "scope": "Canonical rational replay under the stated PAPER contracts; "
                     "not native/kernel or host execution authentication."}
