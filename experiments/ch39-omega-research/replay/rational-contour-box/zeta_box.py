"""Bounded rational midpoint/derivative whole-box zeta certificates.

The 37-operation schedule, exact result format and PAPER proof are in README.
This module imports only the externally pinned public point producer/verifier;
it implements its own geometry guards and rational decoder. No root-free,
RH, winding/count, preparation, native or host-resource theorem is asserted.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from fractions import Fraction as Q
import hashlib
import importlib.util
from math import gcd
import json
from pathlib import Path
import re
import sys


_DEPENDENCIES = {
    "pointPackageCommit": "2a72926c8b378b5ce7d16c12d2195dfc55b8fc89",
    "pointProducerSHA256": "4ca2695c08ff2a5618ea6b29cf99c4a79c20a961f45f6b06a768b717fd960a7f",
    "pointCheckerSHA256": "c711a640045ae009659bbc327321a66527d77f68e32a8d3991700350ce30a499",
}
_CATEGORIES = ("domainComparisons", "midpointOps", "spanOps", "heightOps",
               "derivativeOps", "pointBindings", "radiusOps", "imageOps",
               "zeroComparisons")
_POINT_CATEGORIES = ("orderCandidates", "bernoulliSummands", "emSummands",
                     "logSummands", "tailCandidates", "taylorTerms")
_POINT_PASS = "PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY"
_POINT_NONE = "NO_ANALYTIC_CERTIFICATE"
_SOURCE_READ_BOUND = 65536  # Separate source-IO bound, not a geometry credit.


class _Stop(Exception):
    def __init__(self, reason):
        super().__init__(reason)
        self.reason = reason


class _BindingFailure(Exception):
    pass


def _bits(integer):
    return max(1, integer.bit_length())


def _exact(value, name):
    if isinstance(value, Q):
        return value
    if type(value) is int:
        # Denominator-one conversion does not grow the supplied integer.
        return Q(value)
    raise ValueError("box_input: " + name + " must be exact rational")


class _Geometry:
    """Named construction operations: work, full preflight, charge, evaluate."""

    def __init__(self, limits):
        self.limits = limits
        self.phase = "admission"
        self.ledger = {key: 0 for key in _CATEGORIES}
        self.ledger["total"] = 0

    def bound(self, predicted):
        if predicted > self.limits["max_bits"]:
            raise _Stop("max_bits")

    def integer(self, integer):
        self.bound(_bits(integer))
        return integer

    def own(self, number):
        self.integer(number.numerator)
        self.integer(number.denominator)
        return number

    def constants(self):
        self.phase = "constants"
        for integer in (0, 1, 2, 3, 4, 1024, 1152):
            self.integer(integer)
        # Only construct these fractions after all their integers are admitted.
        return {"zero": Q(0), "two": Q(2), "quarter": Q(1, 4),
                "threeQuarter": Q(3, 4), "scale": Q(1024), "offset": Q(1152)}

    def _work(self, phase):
        self.phase = phase
        if self.ledger["total"] == self.limits["max_geometry_ops"]:
            raise _Stop("max_geometry_ops")

    def _charge(self, category):
        # Before either increment, both results are bounded by the admitted
        # max_geometry_ops; the category count never exceeds the total.
        self.ledger[category] += 1
        self.ledger["total"] += 1

    def _binary(self, phase, category, left, right, operation):
        self._work(phase)
        self.own(left)
        self.own(right)
        a, b = left.numerator, left.denominator
        c, d = right.numerator, right.denominator
        if operation in ("add", "subtract"):
            self.bound(max(_bits(a) + _bits(d), _bits(c) + _bits(b)) + 1)
            self.bound(_bits(b) + _bits(d))
        elif operation == "multiply":
            self.bound(_bits(a) + _bits(c))
            self.bound(_bits(b) + _bits(d))
        elif operation == "divide":
            self.bound(_bits(a) + _bits(d))
            self.bound(_bits(b) + _bits(c))
            if c == 0:
                raise ValueError("geometry_divisor")
        elif operation == "compare":
            self.bound(_bits(a) + _bits(d))
            self.bound(_bits(c) + _bits(b))
        else:
            raise ValueError("geometry_operation")
        # There are no zero/unit exceptions to the predictions above.
        self._charge(category)
        if operation == "add":
            answer = Q(a*d + c*b, b*d)
        elif operation == "subtract":
            answer = Q(a*d - c*b, b*d)
        elif operation == "multiply":
            answer = Q(a*c, b*d)
        elif operation == "divide":
            answer = Q(a*d, b*c)
        else:
            first, second = a*d, c*b
            if first < second:
                return -1
            if first > second:
                return 1
            return 0
        # The complete unreduced prediction proves this cannot be a new cap
        # stop after charging. A violated invariant is a program failure.
        if (_bits(answer.numerator) > self.limits["max_bits"]
                or _bits(answer.denominator) > self.limits["max_bits"]):
            raise ValueError("geometry_guard_invariant")
        return answer

    def add(self, phase, category, left, right):
        return self._binary(phase, category, left, right, "add")

    def subtract(self, phase, category, left, right):
        return self._binary(phase, category, left, right, "subtract")

    def multiply(self, phase, category, left, right):
        return self._binary(phase, category, left, right, "multiply")

    def divide(self, phase, category, left, right):
        return self._binary(phase, category, left, right, "divide")

    def compare(self, phase, category, left, right):
        return self._binary(phase, category, left, right, "compare")

    def absolute(self, phase, category, number):
        self._work(phase)
        self.own(number)
        self._charge(category)
        numerator = number.numerator
        if numerator < 0:
            numerator = -numerator  # Same admitted magnitude/bit length.
        return Q(numerator, number.denominator)

    def integer_equal(self, phase, category, left, right):
        self._work(phase)
        self.integer(left)
        self.integer(right)
        self._charge(category)
        return left == right


def _sha(path):
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            block = handle.read(65536)
            if not block:
                break
            hasher.update(block)
    return hasher.hexdigest()


def _point_paths():
    sibling = Path(__file__).resolve().parent.parent / "rational-em-zeta"
    return sibling / "zeta_em.py", sibling / "independent_replay_zeta_em.py"


def _check_dependencies():
    captured = []
    for path, field in zip(_point_paths(), ("pointProducerSHA256", "pointCheckerSHA256")):
        try:
            with path.open("rb") as handle:
                raw = handle.read(_SOURCE_READ_BOUND + 1)
        except OSError as problem:
            raise ValueError("dependency_identity: " + path.name) from problem
        if (len(raw) > _SOURCE_READ_BOUND
                or hashlib.sha256(raw).hexdigest() != _DEPENDENCIES[field]):
            raise ValueError("dependency_identity: " + path.name)
        captured.append((path, raw))
    # Both exact byte strings are bound before the first dependency executes.
    return tuple(captured)


def _load_public(path, role, raw):
    # No unchecked sys.path or sys.modules lookup selects the dependency.
    token = hashlib.sha256(str(path.resolve()).encode("utf-8")).hexdigest()
    name = "_omega_contour_box_public_" + role + "_" + token
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ValueError("dependency_identity: unavailable public module")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    # The default loader may read a timestamp-valid .pyc even with -B. Compile
    # only the captured bytes whose pin was checked; never ask it for code.
    code = compile(raw, str(path), "exec", dont_inherit=True, optimize=0)
    exec(code, module.__dict__)
    return module


def _public_points():
    (producer_path, producer_raw), (checker_path, checker_raw) = _check_dependencies()
    producer = _load_public(producer_path, "producer", producer_raw)
    checker = _load_public(checker_path, "checker", checker_raw)
    _check_dependencies()
    if not callable(getattr(producer, "certify_point", None)):
        raise ValueError("dependency_identity: point public API")
    if not callable(getattr(checker, "verify_result", None)):
        raise ValueError("dependency_identity: point verifier API")
    return producer, checker


def _point_protocol(child, max_bits):
    """Validate only the returned diagnostic protocol before copying it."""
    def need(condition):
        if not condition:
            raise ValueError("point_protocol")

    need(type(child) is dict)
    need(all(key in child for key in ("status", "reason", "stoppedPhase", "ledger", "limits")))
    status, reason, phase = child["status"], child["reason"], child["stoppedPhase"]
    need(type(status) is str and status in ("success", "resource_refused", "unverified"))
    if status == "success":
        need(reason is None and phase == "complete")
    else:
        need(type(reason) is str and reason in ("max_order", "max_terms", "max_bits"))
        phases = ("admission",) if status == "resource_refused" else (
            "order", "bernoulli", "log", "taylor", "assembly")
        need(type(phase) is str and phase in phases)
    limits = child["limits"]
    need(type(limits) is dict and set(limits) == {"max_order", "max_terms", "max_bits"})
    for limit in limits.values():
        need(type(limit) is int and limit > 0 and _bits(limit) <= max_bits)
    ledger = child["ledger"]
    need(type(ledger) is dict and set(ledger) == set(_POINT_CATEGORIES) | {"total"})
    for counter in ledger.values():
        need(type(counter) is int and counter >= 0 and _bits(counter) <= max_bits)
    need(ledger["total"] <= limits["max_terms"])
    need(ledger["orderCandidates"] <= limits["max_order"])
    remaining = ledger["total"]
    for key in _POINT_CATEGORIES:
        need(ledger[key] <= remaining)
        # Nonnegative difference is bounded by an admitted returned counter.
        remaining -= ledger[key]
    need(remaining == 0)
    return {"status": status, "reason": reason, "stoppedPhase": phase,
            "ledger": dict(ledger), "replayStatus": "not_called"}


def _decode_q(geometry, saved):
    """Our own canonical bounded decoder, not a private point helper."""
    if type(saved) is not dict or set(saved) != {"num_hex", "den_hex"}:
        raise ValueError("point_protocol: rational fields")
    decoded = []
    for key in ("num_hex", "den_hex"):
        text = saved[key]
        if type(text) is not str:
            raise ValueError("point_protocol: rational text")
        pattern = r"-?0x[0-9a-f]+" if key == "num_hex" else r"0x[0-9a-f]+"
        if re.fullmatch(pattern, text) is None:
            raise ValueError("point_protocol: rational spelling")
        digits = text[3:] if text.startswith("-") else text[2:]
        if len(digits) > geometry.limits["max_bits"] // 4:
            raise _Stop("max_bits")
        integer = int(text, 16)
        geometry.integer(integer)
        if hex(integer) != text:
            raise ValueError("point_protocol: noncanonical rational")
        decoded.append(integer)
    numerator, denominator = decoded
    if denominator <= 0 or gcd(numerator, denominator) != 1:
        raise ValueError("point_protocol: reduced positive denominator")
    return Q(numerator, denominator)


def _ratio(geometry, number):
    # All arithmetic/owning checks already passed in the scheduled operations.
    # Encoding must not invent a cap outcome after the full37-row prefix.
    if (_bits(number.numerator) > geometry.limits["max_bits"]
            or _bits(number.denominator) > geometry.limits["max_bits"]):
        raise ValueError("geometry_encoding_invariant")
    return {"num_hex": hex(number.numerator), "den_hex": hex(number.denominator)}


def _interval(geometry, lower, upper, width):
    # Width has already been computed and charged in its prescribed row.
    return {"lower": _ratio(geometry, lower), "upper": _ratio(geometry, upper),
            "width": _ratio(geometry, width)}


def _not_called():
    return {"status": "not_called", "reason": None, "stoppedPhase": None,
            "ledger": None, "replayStatus": "not_called"}


def _finish(geometry, diagnostic, status, reason, certificate=None):
    phase = "complete" if status == "success" else geometry.phase
    return {"schema": "omega.rational-contour-box.result.v1", "status": status,
            "reason": reason, "stoppedPhase": phase,
            "limits": dict(geometry.limits), "geometryLedger": dict(geometry.ledger),
            "pointDiagnostic": diagnostic, "certificate": certificate,
            "metadata": {"utc": datetime.now(timezone.utc).isoformat()}}


def _require_binding(condition):
    if not condition:
        raise _BindingFailure()


def certify_box(a, b, c, d, delta, *, max_order, max_point_terms,
                max_geometry_ops, max_bits):
    """Return a complete square or the explicit first observed bounded outcome."""
    values = tuple(_exact(value, name) for name, value in
                   zip(("a", "b", "c", "d", "delta"), (a, b, c, d, delta)))
    a, b, c, d, delta = values
    limits = {"max_order": max_order, "max_point_terms": max_point_terms,
              "max_geometry_ops": max_geometry_ops, "max_bits": max_bits}
    for name, limit in limits.items():
        if type(limit) is not int or limit < 1:
            raise ValueError("box_limit: " + name)
    g = _Geometry(limits)
    diagnostic = _not_called()
    try:
        # No domain comparison or growing arithmetic precedes admission.
        for name in ("max_order", "max_point_terms", "max_geometry_ops", "max_bits"):
            g.integer(limits[name])
        for number in values:
            g.own(number)
        constants = g.constants()
        zero, two = constants["zero"], constants["two"]
        if g.compare("domain", "domainComparisons", a, constants["quarter"]) < 0:  # 1
            raise ValueError("box_domain")
        if g.compare("domain", "domainComparisons", a, b) > 0:  # 2
            raise ValueError("box_domain")
        if g.compare("domain", "domainComparisons", b, constants["threeQuarter"]) > 0:  # 3
            raise ValueError("box_domain")
        if g.compare("domain", "domainComparisons", c, d) > 0:  # 4
            raise ValueError("box_domain")
        if g.compare("domain", "domainComparisons", delta, zero) <= 0:  # 5
            raise ValueError("box_domain")

        real_sum = g.add("midpoint", "midpointOps", a, b)  # 6
        mid_real = g.divide("midpoint", "midpointOps", real_sum, two)  # 7
        imag_sum = g.add("midpoint", "midpointOps", c, d)  # 8
        mid_imag = g.divide("midpoint", "midpointOps", imag_sum, two)  # 9
        width_real = g.subtract("span", "spanOps", b, a)  # 10
        width_imag = g.subtract("span", "spanOps", d, c)  # 11
        width_sum = g.add("span", "spanOps", width_real, width_imag)  # 12
        h = g.divide("span", "spanOps", width_sum, two)  # 13
        height_c = g.absolute("height", "heightOps", c)  # 14
        height_d = g.absolute("height", "heightOps", d)  # 15
        height_order = g.compare("height", "heightOps", height_c, height_d)  # 16
        height = height_c if height_order >= 0 else height_d
        derivative_product = g.multiply("derivative", "derivativeOps",
                                        constants["scale"], height)  # 17
        derivative = g.add("derivative", "derivativeOps",
                           derivative_product, constants["offset"])  # 18

        g.phase = "point"
        self_sha = _sha(Path(__file__))
        producer, point_checker = _public_points()
        child = producer.certify_point(mid_real, mid_imag, delta,
                                       max_order=max_order, max_terms=max_point_terms,
                                       max_bits=max_bits)
        diagnostic = _point_protocol(child, max_bits)
        try:
            summary = point_checker.verify_result(child, max_order=max_order,
                                                  max_terms=max_point_terms,
                                                  max_bits=max_bits)
            replay = summary.get("status") if type(summary) is dict else None
        except ValueError:
            replay = None
        if type(replay) is not str or replay not in (_POINT_PASS, _POINT_NONE):
            diagnostic["replayStatus"] = "rejected"
        else:
            diagnostic["replayStatus"] = replay
        if diagnostic["status"] != "success" and replay == _POINT_NONE:
            return _finish(g, diagnostic, "unverified", "point_" + diagnostic["reason"])
        if diagnostic["status"] != "success" or replay != _POINT_PASS:
            return _finish(g, diagnostic, "unverified", "point_verification")
        _check_dependencies()

        child_limits = child["limits"]
        _require_binding(g.integer_equal("point_validation", "pointBindings",
                                         child_limits["max_order"], max_order))  # 19
        _require_binding(g.integer_equal("point_validation", "pointBindings",
                                         child_limits["max_terms"], max_point_terms))  # 20
        _require_binding(g.integer_equal("point_validation", "pointBindings",
                                         child_limits["max_bits"], max_bits))  # 21
        cert = child["certificate"]
        g._work("point_validation")  # Row22 work priority also precedes operand decoding.
        child_real = _decode_q(g, cert["input"]["s_re"])
        _require_binding(g.compare("point_validation", "pointBindings",
                                   child_real, mid_real) == 0)  # 22
        g._work("point_validation")
        child_imag = _decode_q(g, cert["input"]["s_im"])
        _require_binding(g.compare("point_validation", "pointBindings",
                                   child_imag, mid_imag) == 0)  # 23
        g._work("point_validation")
        child_delta = _decode_q(g, cert["input"]["delta"])
        _require_binding(g.compare("point_validation", "pointBindings",
                                   child_delta, delta) == 0)  # 24
        g._work("point_validation")
        point_radius = _decode_q(g, cert["radius"])
        _require_binding(g.compare("point_validation", "pointBindings",
                                   point_radius, delta) <= 0)  # 25
        inflation = g.multiply("radius", "radiusOps", derivative, h)  # 26
        radius = g.add("radius", "radiusOps", point_radius, inflation)  # 27

        g._work("image")  # Row28 work check precedes decoding its center operand.
        center_real = _decode_q(g, cert["center"]["real"])
        real_lower = g.subtract("image", "imageOps", center_real, radius)  # 28
        real_upper = g.add("image", "imageOps", center_real, radius)  # 29
        real_width = g.subtract("image", "imageOps", real_upper, real_lower)  # 30
        g._work("image")
        center_imag = _decode_q(g, cert["center"]["imag"])
        imag_lower = g.subtract("image", "imageOps", center_imag, radius)  # 31
        imag_upper = g.add("image", "imageOps", center_imag, radius)  # 32
        imag_width = g.subtract("image", "imageOps", imag_upper, imag_lower)  # 33
        re_low = g.compare("zero_status", "zeroComparisons", real_lower, zero)  # 34
        re_high = g.compare("zero_status", "zeroComparisons", real_upper, zero)  # 35
        im_low = g.compare("zero_status", "zeroComparisons", imag_lower, zero)  # 36
        im_high = g.compare("zero_status", "zeroComparisons", imag_upper, zero)  # 37
        zero_status = ("excluded" if re_low > 0 or re_high < 0 or im_low > 0 or im_high < 0
                       else "not_excluded")
        if _sha(Path(__file__)) != self_sha:
            raise ValueError("producer_identity: source changed")
        _check_dependencies()
        certificate = {
            "schema": "omega.rational-contour-box.certificate.v1",
            "algorithm": "midpoint-eta-cauchy-inner-strip-v1",
            "input": {key: _ratio(g, number) for key, number in
                      zip(("a", "b", "c", "d", "delta"), values)},
            "limits": dict(limits), "geometryLedger": dict(g.ledger),
            "dependencies": dict(_DEPENDENCIES),
            "producer": {"file": "zeta_box.py", "sha256": self_sha},
            "point_result": child,
            "geometry": {"midpoint": {"real": _ratio(g, mid_real),
                                      "imag": _ratio(g, mid_imag)},
                         "T": _ratio(g, height), "h": _ratio(g, h),
                         "L": _ratio(g, derivative), "pointRadius": _ratio(g, point_radius),
                         "R": _ratio(g, radius)},
            "square": {"real": _interval(g, real_lower, real_upper, real_width),
                       "imag": _interval(g, imag_lower, imag_upper, imag_width)},
            "zero_status": zero_status,
        }
        return _finish(g, diagnostic, "success", None, certificate)
    except _Stop as stopped:
        status = "resource_refused" if diagnostic["status"] == "not_called" else "unverified"
        return _finish(g, diagnostic, status, stopped.reason)
    except _BindingFailure:
        return _finish(g, diagnostic, "unverified", "point_verification")


def _cli_limit(text):
    # Independently bounded frontend; not governed by the later API max_bits.
    if (not text or len(text) > 18 or not text.isascii() or not text.isdecimal()
            or text[0] == "0"):
        raise ValueError("box_limit: CLI limits require at most18 canonical positive decimal digits")
    return int(text)


def _cli_rational(text, max_bits):
    pieces = text.split("/")
    if len(pieces) not in (1, 2):
        raise ValueError("box_input: integer or numerator/denominator required")
    numbers = []
    for piece in pieces:
        digits = piece[1:] if piece.startswith("-") else piece
        if not digits or not digits.isascii() or not digits.isdecimal():
            raise ValueError("box_input: CLI rational spelling")
        if len(digits) > max_bits // 4:
            raise ValueError("box_input: CLI rational token bits")
        if (len(digits) > 1 and digits[0] == "0") or piece == "-0":
            raise ValueError("box_input: canonical CLI rational required")
        number = int(piece)
        if _bits(number) > max_bits:
            raise ValueError("box_input: CLI rational value bits")
        numbers.append(number)
    numerator = numbers[0]
    denominator = numbers[1] if len(numbers) == 2 else 1
    if denominator <= 0:
        raise ValueError("box_input: positive CLI denominator required")
    return Q(numerator, denominator)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("a", "b", "c", "d", "delta", "max-order", "max-point-terms",
                 "max-geometry-ops", "max-bits"):
        parser.add_argument("--" + name, required=True)
    args = parser.parse_args()
    try:
        limits = {"max_order": _cli_limit(args.max_order),
                  "max_point_terms": _cli_limit(args.max_point_terms),
                  "max_geometry_ops": _cli_limit(args.max_geometry_ops),
                  "max_bits": _cli_limit(args.max_bits)}
        values = tuple(_cli_rational(getattr(args, name), limits["max_bits"])
                       for name in ("a", "b", "c", "d", "delta"))
        result = certify_box(*values, **limits)
    except ValueError as problem:
        parser.error(str(problem))
    print(json.dumps(result, ensure_ascii=True, allow_nan=False, separators=(",", ":")))
    return 0 if result["status"] == "success" else 2


if __name__ == "__main__":
    raise SystemExit(main())
