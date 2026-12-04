"""Exact closed-expression phases; Python 3.12+, standard library only.

Run `python3 -B native_phase.py` with one native-phase-v1 JSON request on stdin.
See native_phase_proof.md for the complete codec, all-input manual proof,
literal Parameters attachment, cost model, and remaining source operations.
Generic parameters have presentation semantics only, never actual-field status.
"""

import argparse
from fractions import Fraction
import json
import re
import sys

from cleared_alpha import cleared_alpha, cyclotomic_data, _star_z


class PhaseError(ValueError):
    """Invalid finite syntax, types, parameters, or requested operation."""


def encode_int(value):
    """Canonical signed lowercase hexadecimal, without prefix or leading zeros."""
    if type(value) is not int:
        raise PhaseError("integer required")
    return ("-" if value < 0 else "") + format(abs(value), "x")


def decode_int(value):
    if type(value) is not str or re.fullmatch(r"(?:0|-?[1-9a-f][0-9a-f]*)", value) is None:
        raise PhaseError("expected canonical signed hexadecimal string")
    return int(value, 16)


def _keys(value, expected):
    if type(value) is not dict or set(value) != set(expected.split()):
        raise PhaseError("incorrect object keys")


def _positive(value):
    n = decode_int(value)
    if n < 1:
        raise PhaseError("positive integer required")
    return n


def parameter_data(parameters):
    """Validate/derive parameters without constructing the cyclotomic polynomial.

    Literal primality uses exact finite trial division. No supplied degree,
    trace, polynomial, phase, or local unit value is accepted.
    """
    if type(parameters) is not dict:
        raise PhaseError("parameters must be an object")
    mode = parameters.get("mode")
    if mode == "presentation":
        _keys(parameters, "mode N M")
        N, M = _positive(parameters["N"]), _positive(parameters["M"])
        return {"mode": mode, "N": N, "M": M, "d": 4 * M - 1}
    if mode != "literal":
        raise PhaseError("unknown parameter mode")
    _keys(parameters, "mode N0 d s")
    N0, d, s = (_positive(parameters["N0"]), _positive(parameters["d"]),
                 decode_int(parameters["s"]))
    if N0 % 18480 or s < 0 or 2 * (d + 1) % N0 or (d + 1) % N0 == 0:
        raise PhaseError("invalid Parameters telescope")
    if d < 2 or (d != 2 and d % 2 == 0):
        raise PhaseError("d is not prime")
    p = 3
    while p * p <= d:
        if d % p == 0:
            raise PhaseError("d is not prime")
        p += 2
    log3, v = 0, s
    while v >= 3:
        v //= 3
        log3 += 1
    N = N0 * 3 ** (log3 + 5) * 2 ** s
    return {"mode": mode, "N": N, "M": (d + 1) // 4, "d": d,
            "N0": N0, "s": s}


class PhaseProgram:
    """Validated typed DAG, immutable internal records, fresh residue evaluations.

    Nodes are the JSON objects documented in the proof. Reference indices are
    ordinary JSON/Python ints, strictly backward; all mathematical integers
    are encode_int strings. Outputs must reference phase nodes.
    """

    def __init__(self, parameters, nodes):
        self.parameters = parameter_data(parameters)
        self.N, self.M, self.d = (self.parameters[k] for k in ("N", "M", "d"))
        if type(nodes) is not list:
            raise PhaseError("nodes must be an array")
        self._ops, self._den, self._public = [], [], []
        for node in nodes:
            self._public.append(self._parse(node))
        setup = cyclotomic_data(self.N)
        self.phi = tuple(setup["phi"])
        self.m = len(self.phi) - 1
        sums = [self.m]
        for k in range(1, self.m):
            sums.append(-sum(self.phi[self.m - j] * sums[k - j]
                             for j in range(1, k)) - k * self.phi[self.m - k])
        self.newton = tuple(sums)

    def _scalar(self, op, args, denominator):
        index = len(self._ops)
        self._ops.append((op, tuple(args)))
        self._den.append(denominator)
        return index

    def _atom(self, name):
        return self._scalar(name, (), {"alpha": self.N, "j": self.d,
                                      "half": 2}.get(name, 1))

    def _binary(self, op, a, b):
        return self._scalar(op, (a, b), self._den[a] * self._den[b])

    def _star(self, a):
        return self._scalar("star", (a,), self._den[a])

    def _dot(self, xs, ys, hermitian=False):
        if len(xs) != len(ys):
            raise PhaseError("vector length mismatch")
        acc = self._scalar("rat", (0, 1), 1)
        for x, y in zip(xs, ys):
            acc = self._binary("add", acc, self._binary("mul", self._star(y)
                               if hermitian else x, x if hermitian else y))
        return acc

    def _ref(self, index, kind):
        if type(index) is not int or not 0 <= index < len(self._public):
            raise PhaseError("reference must be a preceding node index")
        actual, value = self._public[index]
        if actual != kind:
            raise PhaseError("node type mismatch")
        return value

    def _parse(self, node):
        if type(node) is not dict or type(node.get("op")) is not str:
            raise PhaseError("node must have a string op")
        op = node["op"]
        atoms = {"c", "z", "alpha", "alpha_inverse", "j", "traceOne", "half", "e", "f"}
        if op in atoms:
            _keys(node, "op")
            return "scalar", self._atom("c" if op == "traceOne" else op)
        if op == "rat":
            _keys(node, "op numerator denominator")
            n, d = decode_int(node["numerator"]), decode_int(node["denominator"])
            if d == 0:
                raise PhaseError("zero denominator")
            return "scalar", self._scalar("rat", (n if d > 0 else -n, abs(d)), abs(d))
        if op in {"add", "sub", "mul"}:
            _keys(node, "op a b")
            return "scalar", self._binary(op, self._ref(node["a"], "scalar"),
                                           self._ref(node["b"], "scalar"))
        if op in {"neg", "star", "div", "pow"}:
            _keys(node, "op a" + (" integer" if op in {"div", "pow"} else ""))
            a = self._ref(node["a"], "scalar")
            if op in {"neg", "star"}:
                return "scalar", self._scalar(op, (a,), self._den[a])
            n = decode_int(node["integer"])
            if op == "div":
                if n == 0:
                    raise PhaseError("division by zero")
                return "scalar", self._scalar(op, (a, n), self._den[a] * abs(n))
            if n < 0:
                inverse = {"alpha": "alpha_inverse", "alpha_inverse": "alpha", "z": "z_inverse"}
                old_op = self._ops[a][0]
                if old_op not in inverse:
                    raise PhaseError("negative power requires alpha, alpha_inverse, or z atom")
                a, n = self._atom(inverse[old_op]), -n
            return "scalar", self._scalar("pow", (a, n), self._den[a] ** n)
        if op == "vector":
            _keys(node, "op items")
            if type(node["items"]) is not list:
                raise PhaseError("items must be an array")
            return "vector", tuple(self._ref(i, "scalar") for i in node["items"])
        if op in {"dot", "chi", "beta"}:
            _keys(node, "op x y")
            x, y = self._ref(node["x"], "vector"), self._ref(node["y"], "vector")
            a = self._dot(x, y, hermitian=op != "dot")
            if op == "dot":
                return "scalar", a
            factor = self._star(self._atom("c")) if op == "chi" else self._atom("half")
            return "phase", ("psi0", self._binary("mul", factor, a))
        if op == "semichar":
            _keys(node, "op x")
            x = self._ref(node["x"], "vector")
            a = self._binary("mul", self._atom("c"), self._atom("half"))
            return "phase", ("psi0", self._binary("mul", a, self._dot(x, x, True)))
        if op in {"psi_f", "psi0"}:
            _keys(node, "op a")
            return "phase", (op, self._ref(node["a"], "scalar"))
        if op in {"phase_add", "phase_sub"}:
            _keys(node, "op a b")
            # Store public phase indices; never recursively evaluate a Python call tree.
            self._ref(node["a"], "phase")
            self._ref(node["b"], "phase")
            return "phase", (op, node["a"], node["b"])
        if op == "phase_scale":
            _keys(node, "op a integer")
            self._ref(node["a"], "phase")
            return "phase", (op, node["a"], decode_int(node["integer"]))
        raise PhaseError("unknown op")

    def _constant(self, n, q):
        return [n % q] + [0] * (2 * self.m - 1)

    def _add(self, a, b, q, sign=1):
        return [(x + sign * y) % q for x, y in zip(a, b)]

    def _scale(self, a, n, q):
        return [n * x % q for x in a]

    def _mul(self, a, b, q):
        m = self.m
        blocks = [[0] * (2 * m - 1), [0] * (2 * m - 1)]
        for i in range(m):
            for j in range(m):
                bb = a[m + i] * b[m + j]
                blocks[0][i + j] += a[i] * b[j] - self.M * bb
                blocks[1][i + j] += a[i] * b[m + j] + a[m + i] * b[j] + bb
        out = []
        for v in blocks:
            for k in range(len(v) - 1, m - 1, -1):
                lead = v[k] % q
                for j in range(m):
                    v[k - m + j] = (v[k - m + j] - lead * self.phi[j]) % q
            out.extend(x % q for x in v[:m])
        return out

    def _power(self, a, n, q):
        out = self._constant(1, q)
        while n:
            if n & 1:
                out = self._mul(out, a, q)
            n >>= 1
            if n:
                a = self._mul(a, a, q)
        return out

    def _conjugate(self, a, q):
        x = _star_z(a[:self.m], self.phi, q)
        y = _star_z(a[self.m:], self.phi, q)
        return [(u + v) % q for u, v in zip(x, y)] + [-v % q for v in y]

    def _evaluate(self, target, q):
        if type(q) is not int or q < 1:
            raise PhaseError("q must be a positive built-in integer")
        alpha, values = None, []
        for i, (op, args) in enumerate(self._ops[:target + 1]):
            if op in {"alpha", "alpha_inverse", "e", "f"} and alpha is None:
                alpha = cleared_alpha(self.N, self.M, q)
            if op == "rat":
                v = self._constant(args[0], q)
            elif op in {"c", "z", "z_inverse", "half", "j"}:
                if op == "c":
                    v = [0] * (2 * self.m)
                    v[self.m] = 1 % q
                elif op == "j":
                    v = self._constant(-1, q)
                    v[self.m] = 2 % q
                elif op in {"z", "z_inverse"}:
                    v = self._constant(-self.phi[0], q) if self.m == 1 else (
                        [0, 1 % q] + [0] * (2 * self.m - 2))
                    if op == "z_inverse":
                        v = self._conjugate(v, q)
                else:
                    v = self._constant(1, q)
            elif op in {"alpha", "alpha_inverse"}:
                v = alpha["A" if op == "alpha" else "B"]
            elif op in {"e", "f"}:
                pair = alpha["selector"][op]
                v = self._constant(pair[0], q)
                v[self.m] = pair[1]
            elif op in {"add", "sub"}:
                a, b = args
                v = self._add(self._scale(values[a], self._den[b], q),
                              self._scale(values[b], self._den[a], q), q,
                              -1 if op == "sub" else 1)
            elif op == "mul":
                v = self._mul(values[args[0]], values[args[1]], q)
            elif op == "star":
                v = self._conjugate(values[args[0]], q)
            elif op == "neg":
                v = self._scale(values[args[0]], -1, q)
            elif op == "div":
                v = self._scale(values[args[0]], 1 if args[1] > 0 else -1, q)
            elif op == "pow":
                v = self._power(values[args[0]], args[1], q)
            else:
                raise ArithmeticError("invalid internal scalar operation")
            values.append(v)
        return values[target]

    def clearer(self, index):
        return self._den[self._ref(index, "scalar")]

    def residue(self, index, q):
        """Canonical coordinates of D_index * X_index mod q, including q=1."""
        return self._evaluate(self._ref(index, "scalar"), q)

    def trace(self, coefficients):
        """Generated presentation trace; actual field trace only under source degree."""
        if (type(coefficients) not in (list, tuple) or len(coefficients) != 2 * self.m
                or any(type(x) is not int for x in coefficients)):
            raise PhaseError("trace requires 2m built-in integer coefficients")
        return sum((2 * coefficients[i] + coefficients[self.m + i]) * self.newton[i]
                   for i in range(self.m))

    def _character(self, op, target):
        D = self._den[target]
        q = D if op == "psi_f" else self.N * self.d * D
        lift = self._evaluate(target, q)
        if op == "psi0":
            a = cleared_alpha(self.N, self.M, q)
            k = self._add(self._add(a["A"], a["A_star"], q), self._constant(self.N, q), q, -1)
            t = self._constant(-1, q)
            t[self.m] = 2 % q
            lift = self._mul(self._mul(t, k, q), lift, q)
        trace = self.trace(lift)
        return Fraction(trace, q) % 1, {"character": op, "scalar": target,
            "clearer": encode_int(D), "modulus": encode_int(q),
            "lift": [encode_int(x) for x in lift], "trace": encode_int(trace)}

    def result(self, outputs):
        if type(outputs) is not list:
            raise PhaseError("outputs must be an array")
        for index in outputs:
            self._ref(index, "phase")
        values, evidence = {}, {}
        for i, (kind, rec) in enumerate(self._public):
            if kind != "phase":
                continue
            op = rec[0]
            if op in {"psi_f", "psi0"}:
                values[i], evidence[i] = self._character(op, rec[1])
            elif op in {"phase_add", "phase_sub"}:
                values[i] = (values[rec[1]] + (1 if op == "phase_add" else -1)
                             * values[rec[2]]) % 1
            else:
                values[i] = (values[rec[1]] * rec[2]) % 1
        return {"schema": "native-phase-result-v1",
                "parameters": {k: encode_int(v) if type(v) is int else v
                               for k, v in self.parameters.items()},
                "semantics": "literal-Parameters-manual-source-correspondence"
                    if self.parameters["mode"] == "literal" else "presentation-only",
                "degree": self.m, "phi": [encode_int(x) for x in self.phi],
                "newton": [encode_int(x) for x in self.newton],
                "scalar_nodes": len(self._ops),
                "clearers": [encode_int(x) for x in self._den],
                "evidence": [{"node": i, **rec} for i, rec in evidence.items()],
                "phases": [{"node": i, "numerator": encode_int(values[i].numerator),
                            "denominator": encode_int(values[i].denominator)} for i in outputs]}


def run(request):
    _keys(request, "schema parameters nodes outputs")
    if request["schema"] != "native-phase-v1":
        raise PhaseError("unknown schema")
    return PhaseProgram(request["parameters"], request["nodes"]).result(request["outputs"])


def loads(text):
    """Strict JSON: duplicates and nonfinite constants are rejected."""
    if type(text) is not str:
        raise PhaseError("JSON input must be text")
    def pairs(items):
        out = {}
        for k, v in items:
            if k in out:
                raise PhaseError("duplicate JSON key")
            out[k] = v
        return out
    def invalid(value):
        raise PhaseError("nonfinite JSON token")
    try:
        return json.loads(text, object_pairs_hook=pairs, parse_constant=invalid)
    except (json.JSONDecodeError, ValueError) as exc:
        raise PhaseError(str(exc)) from exc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    if sys.version_info < (3, 12):
        raise SystemExit("Python 3.12+ is required")
    try:
        response = run(loads(sys.stdin.buffer.read().decode("utf-8")))
    except (PhaseError, UnicodeDecodeError) as exc:
        print(json.dumps({"error": str(exc)}, sort_keys=True), file=sys.stderr)
        return 2
    print(json.dumps(response, sort_keys=True, separators=(",", ":")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
