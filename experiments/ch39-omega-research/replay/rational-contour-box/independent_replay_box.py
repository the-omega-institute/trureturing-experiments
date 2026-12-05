"""Independent exact replay of midpoint/derivative whole-box certificates.

Only the pinned point checker's public loader and verifier are reused. Neither
producer is imported. Source identities bind bytes, not executions or the
classical analytic PAPER contracts on which successful replay is conditional.
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import importlib.util
import re


ROOT = Path(__file__).resolve().parent
POINT = ROOT.parent / "rational-em-zeta"
DEPENDENCIES = {
    "pointPackageCommit": "2a72926c8b378b5ce7d16c12d2195dfc55b8fc89",
    "pointProducerSHA256": "4ca2695c08ff2a5618ea6b29cf99c4a79c20a961f45f6b06a768b717fd960a7f",
    "pointCheckerSHA256": "c711a640045ae009659bbc327321a66527d77f68e32a8d3991700350ce30a499",
}
POINT_PASS = "PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY"
POINT_NONE = "NO_ANALYTIC_CERTIFICATE"
RESULT_SCHEMA = "omega.rational-contour-box.result.v1"
CERT_SCHEMA = "omega.rational-contour-box.certificate.v1"
ALGORITHM = "midpoint-eta-cauchy-inner-strip-v1"
RESULT_KEYS = ("schema", "status", "reason", "stoppedPhase", "limits",
               "geometryLedger", "pointDiagnostic", "certificate", "metadata")
CERT_KEYS = ("schema", "algorithm", "input", "limits", "geometryLedger",
             "dependencies", "producer", "point_result", "geometry", "square",
             "zero_status")
LIMIT_KEYS = ("max_order", "max_point_terms", "max_geometry_ops", "max_bits")
CATEGORIES = ("domainComparisons", "midpointOps", "spanOps", "heightOps",
              "derivativeOps", "pointBindings", "radiusOps", "imageOps",
              "zeroComparisons")
COUNTS = (5, 4, 4, 3, 2, 7, 2, 6, 4)
POINT_CATEGORIES = ("orderCandidates", "bernoulliSummands", "emSummands",
                    "logSummands", "tailCandidates", "taylorTerms")
PRE_POINT = {"domain": (0, 4), "midpoint": (5, 8), "span": (9, 12),
             "height": (13, 15), "derivative": (16, 17)}
POST_POINT = {"point_validation": (18, 24), "radius": (25, 26),
              "image": (27, 32), "zero_status": (33, 36)}
HEX = re.compile(r"(?:0x0|-?0x[1-9a-f][0-9a-f]*)\Z")
SHA256 = re.compile(r"[0-9a-f]{64}\Z")
# Source IO has a separate fixed bound; it is not a geometry/max_bits promise.
SOURCE_BYTE_CAP = 1048576


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _positive(value, name):
    _require(type(value) is int and value >= 1, name + ": positive integer required")
    return value


def _bits(value):
    return max(1, value.bit_length())


def _integer(value, cap):
    _require(type(value) is int, "integer required")
    _require(_bits(value) <= cap, "max_bits")
    return value


def _keys(value, names, message):
    _require(type(value) is dict and set(value) == set(names), message + ": keys")
    return value


def _source_bytes(path, message):
    try:
        with path.open("rb") as stream:
            raw = stream.read(SOURCE_BYTE_CAP + 1)
    except OSError as error:
        raise ValueError(message) from error
    _require(len(raw) <= SOURCE_BYTE_CAP, message + ": source bytes")
    return raw


def _hash_file(path, message):
    return hashlib.sha256(_source_bytes(path, message)).hexdigest()


def _point_api():
    """Bind both exact files before importing the source-relative checker.

    No short-name import or unchecked module cache is used. The point checker
    itself imports no producer; its public verifier hashes sibling source only.
    """
    producer = POINT / "zeta_em.py"
    checker = POINT / "independent_replay_zeta_em.py"
    sources = {}
    for path, field in ((producer, "pointProducerSHA256"),
                        (checker, "pointCheckerSHA256")):
        raw = _source_bytes(path, "dependency_identity")
        _require(hashlib.sha256(raw).hexdigest() == DEPENDENCIES[field],
                 "dependency_identity")
        sources[field] = raw
    name = "_pinned_box_point_checker_" + hashlib.sha256(
        str(checker.resolve()).encode("utf-8")).hexdigest()
    spec = importlib.util.spec_from_file_location(name, checker)
    _require(spec is not None and spec.loader is not None, "dependency_identity")
    module = importlib.util.module_from_spec(spec)
    code = compile(sources["pointCheckerSHA256"], str(checker), "exec",
                   dont_inherit=True, optimize=0)
    exec(code, module.__dict__)
    for path, field in ((producer, "pointProducerSHA256"),
                        (checker, "pointCheckerSHA256")):
        _require(_hash_file(path, "dependency_identity") == DEPENDENCIES[field],
                 "dependency_identity")
    _require(callable(module.load_result) and callable(module.verify_result),
             "dependency_identity")
    return module


def load_box_result(path, *, max_record_bytes, max_parse_bits):
    """Delegate bounded generic JSON loading to the trusted public point API."""
    _positive(max_record_bytes, "max_record_bytes")
    _positive(max_parse_bits, "max_parse_bits")
    point = _point_api()
    return point.load_result(path, max_record_bytes=max_record_bytes,
                             max_parse_bits=max_parse_bits)


def _token(text, cap):
    _require(type(text) is str and HEX.fullmatch(text) is not None,
             "fraction_format")
    unsigned = text[1:] if text.startswith("-") else text
    # Parser/preflight bookkeeping is not an integer-arithmetic scratch cap.
    _require(4 * (len(unsigned) - 2) <= cap, "fraction_token_bits")


def _admit_tree(value, cap):
    """Admit direct API dictionaries too, without converting rational tokens."""
    pending = [(value, False)]
    active, complete = set(), set()
    while pending:
        item, leaving = pending.pop()
        if type(item) in (dict, list):
            identity = id(item)
            if leaving:
                active.remove(identity)
                complete.add(identity)
                continue
            _require(identity not in active, "json_cycle")
            if identity in complete:
                continue
            active.add(identity)
            pending.append((item, True))
        if type(item) is dict:
            for key, child in item.items():
                _require(type(key) is str, "json_key")
                if key in ("num_hex", "den_hex"):
                    _token(child, cap)
                pending.append((child, False))
        elif type(item) is list:
            pending.extend((child, False) for child in item)
        elif type(item) is bool:
            raise ValueError("json_bool")
        elif type(item) is int:
            _integer(item, cap)
        elif type(item) is float:
            raise ValueError("json_float")
        else:
            _require(item is None or type(item) is str, "json_type")


def _decode_q(saved, cap):
    _keys(saved, ("num_hex", "den_hex"), "rational")
    _token(saved["num_hex"], cap)
    _token(saved["den_hex"], cap)
    numerator = _integer(int(saved["num_hex"], 16), cap)
    denominator = _integer(int(saved["den_hex"], 16), cap)
    _require(denominator > 0, "positive denominator")
    value = Q(numerator, denominator)
    _require(value.numerator == numerator and value.denominator == denominator,
             "unreduced fraction")
    return value


def _equal_q(saved, expected, cap, message):
    value = _decode_q(saved, cap)
    # Canonical admitted integer equality performs no Fraction cross-product.
    _require(value.numerator == expected.numerator
             and value.denominator == expected.denominator, message)


def _caller_limits(values):
    for name in LIMIT_KEYS:
        _positive(values[name], name)
    for name in LIMIT_KEYS:
        _integer(values[name], values["max_bits"])
    return values


def _limits(saved, caller):
    _keys(saved, LIMIT_KEYS, "limits")
    for name in LIMIT_KEYS:
        _positive(saved[name], name)
        _integer(saved[name], caller["max_bits"])
        _require(saved[name] <= caller[name], "checker cap: " + name)
    return saved


def _ledger(saved, categories, work_cap, bit_cap):
    _keys(saved, categories + ("total",), "ledger")
    for name in categories + ("total",):
        value = _integer(saved[name], bit_cap)
        _require(0 <= value <= work_cap, "ledger counter")
    # Subtracting admitted nonnegative parts from total cannot grow integers.
    remaining = saved["total"]
    for name in categories:
        _require(saved[name] <= remaining, "ledger total")
        remaining -= saved[name]
    _require(remaining == 0, "ledger total")
    return saved


def _prefix(ledger):
    remaining = ledger["total"]
    for name, count in zip(CATEGORIES, COUNTS):
        expected = min(remaining, count)
        _require(ledger[name] == expected, "geometry prefix")
        remaining -= expected
    _require(remaining == 0, "geometry prefix")


def _diagnostic(saved, limits, cap):
    _keys(saved, ("status", "reason", "stoppedPhase", "ledger", "replayStatus"),
          "point diagnostic")
    status = saved["status"]
    _require(type(status) is str, "point diagnostic status")
    if status == "not_called":
        _require(saved["reason"] is None and saved["stoppedPhase"] is None
                 and saved["ledger"] is None
                 and saved["replayStatus"] == "not_called", "not_called diagnostic")
        return saved
    _require(status in ("success", "resource_refused", "unverified"),
             "point diagnostic status")
    _ledger(saved["ledger"], POINT_CATEGORIES, limits["max_point_terms"], cap)
    _require(saved["ledger"]["orderCandidates"] <= limits["max_order"],
             "point diagnostic order cap")
    if status == "success":
        _require(saved["reason"] is None and saved["stoppedPhase"] == "complete",
                 "point diagnostic success")
    else:
        _require(saved["reason"] in ("max_order", "max_terms", "max_bits"),
                 "point diagnostic reason")
        phases = ("admission",) if status == "resource_refused" else (
            "order", "bernoulli", "log", "taylor", "assembly")
        _require(saved["stoppedPhase"] in phases, "point diagnostic phase")
    _require(saved["replayStatus"] in (POINT_PASS, POINT_NONE, "rejected"),
             "point diagnostic replay")
    return saved


def _success_pair(diagnostic):
    return diagnostic["status"] == "success" and diagnostic["replayStatus"] == POINT_PASS


def _non_success(result, limits, ledger, cap):
    _require(result["certificate"] is None, "non-success certificate")
    diagnostic = _diagnostic(result["pointDiagnostic"], limits, cap)
    _prefix(ledger)
    status, reason, phase = result["status"], result["reason"], result["stoppedPhase"]
    total = ledger["total"]
    if status == "resource_refused" and phase in ("admission", "constants"):
        _require(reason == "max_bits" and total == 0
                 and diagnostic["status"] == "not_called", "non-success admission")
    elif status == "resource_refused" and phase in PRE_POINT:
        low, high = PRE_POINT[phase]
        _require(low <= total <= high and diagnostic["status"] == "not_called",
                 "non-success pre-point prefix")
        _failure_budget(reason, total, limits)
    elif status == "unverified" and phase == "point":
        _require(total == 18 and diagnostic["status"] != "not_called",
                 "non-success point")
        if reason in ("point_max_order", "point_max_terms", "point_max_bits"):
            _require(diagnostic["status"] in ("resource_refused", "unverified")
                     and reason == "point_" + diagnostic["reason"]
                     and diagnostic["replayStatus"] == POINT_NONE,
                     "non-success child refusal")
        else:
            _require(reason == "point_verification", "non-success point reason")
            rejected = diagnostic["replayStatus"] == "rejected"
            inconsistent = (diagnostic["status"] == "success"
                            and diagnostic["replayStatus"] == POINT_NONE) or (
                diagnostic["status"] != "success"
                and diagnostic["replayStatus"] == POINT_PASS)
            _require(rejected or inconsistent, "non-success verification outcome")
    elif status == "unverified" and phase == "point_validation" \
            and reason == "point_verification":
        _require(19 <= total <= 25 and _success_pair(diagnostic),
                 "non-success binding prefix")
    elif status == "unverified" and phase in POST_POINT:
        low, high = POST_POINT[phase]
        _require(low <= total <= high and _success_pair(diagnostic),
                 "non-success post-point prefix")
        _failure_budget(reason, total, limits)
    else:
        raise ValueError("non-success phase/reason/status")
    return {"status": "NO_BOX_CERTIFICATE", "recordedStatus": status,
            "scope": "Structure only; no analytic image or host/first-cause authentication."}


def _failure_budget(reason, total, limits):
    if reason == "max_geometry_ops":
        _require(total == limits["max_geometry_ops"], "work-stop prefix")
    elif reason == "max_bits":
        _require(total < limits["max_geometry_ops"], "bit-stop needs a work slot")
    else:
        raise ValueError("geometry failure reason")


class _Geometry:
    """Local guarded rational construction, not total checker/CPU accounting."""

    def __init__(self, limits):
        self.bits = limits["max_bits"]
        self.work = limits["max_geometry_ops"]
        self.ledger = dict.fromkeys(CATEGORIES + ("total",), 0)
        for name in LIMIT_KEYS:
            _integer(limits[name], self.bits)
        for value in (0, 1, 2, 3, 4, 1024, 1152):
            _integer(value, self.bits)
        self.zero, self.two = Q(0), Q(2)
        self.quarter, self.three_quarters = Q(1, 4), Q(3, 4)
        self.slope, self.intercept = Q(1024), Q(1152)

    def own(self, value):
        _require(type(value) is Q, "internal rational")
        _integer(value.numerator, self.bits)
        _integer(value.denominator, self.bits)
        return value

    def slot(self):
        _require(self.ledger["total"] < self.work, "max_geometry_ops")

    def reserve(self, predicted):
        _require(predicted <= self.bits, "max_bits: geometry intermediate")

    def charge(self, category):
        # slot() proves both new counters <= the already admitted work cap.
        self.ledger["total"] += 1
        self.ledger[category] += 1

    def binary(self, category, kind, left, right):
        self.slot()
        self.own(left)
        self.own(right)
        a, b = left.numerator, left.denominator
        c, d = right.numerator, right.denominator
        if kind in ("add", "subtract"):
            self.reserve(max(_bits(a) + _bits(d), _bits(c) + _bits(b)) + 1)
            self.reserve(_bits(b) + _bits(d))
        elif kind == "multiply":
            self.reserve(_bits(a) + _bits(c))
            self.reserve(_bits(b) + _bits(d))
        else:
            _require(kind == "divide" and c != 0, "geometry divisor")
            self.reserve(_bits(a) + _bits(d))
            self.reserve(_bits(b) + _bits(c))
        self.charge(category)
        if kind == "add":
            numerator, denominator = a*d + c*b, b*d
        elif kind == "subtract":
            numerator, denominator = a*d - c*b, b*d
        elif kind == "multiply":
            numerator, denominator = a*c, b*d
        else:
            numerator, denominator = a*d, b*c
        _integer(numerator, self.bits)
        _integer(denominator, self.bits)
        return self.own(Q(numerator, denominator))

    def compare(self, category, left, right):
        self.slot()
        self.own(left)
        self.own(right)
        self.reserve(_bits(left.numerator) + _bits(right.denominator))
        self.reserve(_bits(right.numerator) + _bits(left.denominator))
        self.charge(category)
        first = left.numerator * right.denominator
        second = right.numerator * left.denominator
        return 1 if first > second else (-1 if first < second else 0)

    def absolute(self, category, value):
        self.slot()
        self.own(value)
        self.charge(category)
        return self.own(Q(abs(value.numerator), value.denominator))

    def equal_integer(self, category, first, second):
        self.slot()
        _integer(first, self.bits)
        _integer(second, self.bits)
        self.charge(category)
        return first == second


def _geometry_before_point(op, inputs):
    a, b, c, d, delta = inputs
    for value in inputs:
        op.own(value)
    _require(op.compare("domainComparisons", a, op.quarter) >= 0, "box_domain")
    _require(op.compare("domainComparisons", a, b) <= 0, "box_domain")
    _require(op.compare("domainComparisons", b, op.three_quarters) <= 0, "box_domain")
    _require(op.compare("domainComparisons", c, d) <= 0, "box_domain")
    _require(op.compare("domainComparisons", delta, op.zero) > 0, "box_domain")
    real = op.binary("midpointOps", "divide",
                     op.binary("midpointOps", "add", a, b), op.two)
    imag = op.binary("midpointOps", "divide",
                     op.binary("midpointOps", "add", c, d), op.two)
    width_real = op.binary("spanOps", "subtract", b, a)
    width_imag = op.binary("spanOps", "subtract", d, c)
    span = op.binary("spanOps", "divide",
                     op.binary("spanOps", "add", width_real, width_imag), op.two)
    height_c = op.absolute("heightOps", c)
    height_d = op.absolute("heightOps", d)
    height = height_c if op.compare("heightOps", height_c, height_d) >= 0 else height_d
    derivative = op.binary("derivativeOps", "add",
                           op.binary("derivativeOps", "multiply", op.slope, height),
                           op.intercept)
    return real, imag, height, span, derivative


def _check_source(saved):
    _keys(saved, ("file", "sha256"), "producer")
    _require(saved["file"] == "zeta_box.py" and type(saved["sha256"]) is str
             and SHA256.fullmatch(saved["sha256"]) is not None, "producer identity")
    _require(_hash_file(ROOT / "zeta_box.py", "producer source unavailable")
             == saved["sha256"], "producer source identity")


def verify_box_result(result, *, max_order, max_point_terms, max_geometry_ops, max_bits):
    """Replay a whole-image record under independent caller-owned caps.

    Non-success is structural only. Success is conditional on the published
    point PAPER and inner-strip eta/Cauchy bound, not a kernel or host proof.
    """
    caller = _caller_limits({"max_order": max_order, "max_point_terms": max_point_terms,
                             "max_geometry_ops": max_geometry_ops, "max_bits": max_bits})
    _admit_tree(result, caller["max_bits"])
    _keys(result, RESULT_KEYS, "result")
    _require(result["schema"] == RESULT_SCHEMA, "result schema")
    limits = _limits(result["limits"], caller)
    ledger = _ledger(result["geometryLedger"], CATEGORIES,
                     limits["max_geometry_ops"], caller["max_bits"])
    _keys(result["metadata"], ("utc",), "metadata")
    utc = result["metadata"]["utc"]
    _require(utc is None or (type(utc) is str and utc), "utc metadata")
    status = result["status"]
    _require(type(status) is str and status in ("success", "resource_refused", "unverified"),
             "result status")
    _require(type(result["stoppedPhase"]) is str, "result phase")
    point = _point_api()
    if status != "success":
        return _non_success(result, limits, ledger, caller["max_bits"])

    _require(result["reason"] is None and result["stoppedPhase"] == "complete",
             "success fields")
    cert = _keys(result["certificate"], CERT_KEYS, "certificate")
    _require(cert["schema"] == CERT_SCHEMA and cert["algorithm"] == ALGORITHM,
             "certificate algorithm")
    _limits(cert["limits"], caller)
    _ledger(cert["geometryLedger"], CATEGORIES,
            limits["max_geometry_ops"], caller["max_bits"])
    _require(cert["limits"] == limits and cert["geometryLedger"] == ledger,
             "copied limits/ledger")
    _keys(cert["dependencies"], DEPENDENCIES, "dependencies")
    _require(cert["dependencies"] == DEPENDENCIES, "dependency_identity")
    _keys(cert["input"], ("a", "b", "c", "d", "delta"), "input")
    inputs = tuple(_decode_q(cert["input"][name], caller["max_bits"])
                   for name in ("a", "b", "c", "d", "delta"))
    # Declared caps are admitted below caller caps: they can only tighten replay.
    op = _Geometry(limits)
    real, imag, height, span, derivative = _geometry_before_point(op, inputs)
    delta = inputs[-1]
    child = cert["point_result"]
    try:
        summary = point.verify_result(child, max_order=caller["max_order"],
                                      max_terms=caller["max_point_terms"],
                                      max_bits=caller["max_bits"])
    except ValueError as error:
        raise ValueError("nested_not_accepted") from error
    _require(type(summary) is dict and summary.get("status") == POINT_PASS,
             "nested_not_accepted")
    _require(child["status"] == "success", "nested_not_accepted")
    diagnostic = _diagnostic(result["pointDiagnostic"], limits, caller["max_bits"])
    _require(_success_pair(diagnostic), "success point diagnostic")
    for field in ("status", "reason", "stoppedPhase", "ledger"):
        _require(diagnostic[field] == child[field], "copied point diagnostic")
    for point_name, box_name in (("max_order", "max_order"),
                                 ("max_terms", "max_point_terms"),
                                 ("max_bits", "max_bits")):
        _require(op.equal_integer("pointBindings", child["limits"][point_name],
                                   limits[box_name]), "point_binding")
    child_cert = child["certificate"]
    for name, expected in (("s_re", real), ("s_im", imag), ("delta", delta)):
        value = _decode_q(child_cert["input"][name], op.bits)
        _require(op.compare("pointBindings", value, expected) == 0, "point_binding")
    # No nested radius is decoded until the actual public verifier returned PASS.
    radius = _decode_q(child_cert["radius"], op.bits)
    _require(op.compare("pointBindings", radius, delta) <= 0, "point_binding")
    inflation = op.binary("radiusOps", "multiply", derivative, span)
    outer_radius = op.binary("radiusOps", "add", radius, inflation)
    _keys(child_cert["center"], ("real", "imag"), "point center")
    center_real = _decode_q(child_cert["center"]["real"], op.bits)
    center_imag = _decode_q(child_cert["center"]["imag"], op.bits)
    real_lower = op.binary("imageOps", "subtract", center_real, outer_radius)
    real_upper = op.binary("imageOps", "add", center_real, outer_radius)
    real_width = op.binary("imageOps", "subtract", real_upper, real_lower)
    imag_lower = op.binary("imageOps", "subtract", center_imag, outer_radius)
    imag_upper = op.binary("imageOps", "add", center_imag, outer_radius)
    imag_width = op.binary("imageOps", "subtract", imag_upper, imag_lower)
    outside = [op.compare("zeroComparisons", real_lower, op.zero) > 0,
               op.compare("zeroComparisons", real_upper, op.zero) < 0,
               op.compare("zeroComparisons", imag_lower, op.zero) > 0,
               op.compare("zeroComparisons", imag_upper, op.zero) < 0]
    expected_status = "excluded" if any(outside) else "not_excluded"

    geom = _keys(cert["geometry"], ("midpoint", "T", "h", "L", "pointRadius", "R"),
                 "geometry")
    _keys(geom["midpoint"], ("real", "imag"), "midpoint")
    _equal_q(geom["midpoint"]["real"], real, op.bits, "midpoint real")
    _equal_q(geom["midpoint"]["imag"], imag, op.bits, "midpoint imag")
    for name, expected in (("T", height), ("h", span), ("L", derivative),
                            ("pointRadius", radius), ("R", outer_radius)):
        _equal_q(geom[name], expected, op.bits, "geometry " + name)
    square = _keys(cert["square"], ("real", "imag"), "square")
    for name, lower, upper, width in (("real", real_lower, real_upper, real_width),
                                      ("imag", imag_lower, imag_upper, imag_width)):
        interval = _keys(square[name], ("lower", "upper", "width"), "interval")
        for field, value in (("lower", lower), ("upper", upper), ("width", width)):
            _equal_q(interval[field], value, op.bits, name + " " + field)
    _require(cert["zero_status"] == expected_status, "zero_status")
    _require(op.ledger == ledger and ledger["total"] == 37, "exact geometry ledger")
    _check_source(cert["producer"])
    return {"status": "PASS_CONDITIONAL_PAPER_BOX_REPLAY", "algorithm": ALGORITHM,
            "geometryLedger": dict(op.ledger), "pointReplayStatus": POINT_PASS,
            "scope": "Exact rational replay conditional on point and eta/Cauchy PAPER; "
                     "not native/kernel or host execution authentication."}
