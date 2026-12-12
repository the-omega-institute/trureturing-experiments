"""Bounded independent tests, Python 3.12+; run python3 -B test_native_phase.py.

The oracle evaluates rational three-patch expressions first, uses exhaustive
Hensel digits/CRT for lifts, and multiplication matrices for traces. It does
not use production clearers, Newton sums, multiplier K, or residue arithmetic
to compute expected phases. Existing test-only cyclotomic/Euclid oracles are
reused unchanged. No test runs the huge literal cyclotomic construction.
"""

from fractions import Fraction as F
from functools import lru_cache
import copy
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import time
import unittest

import native_phase as sut
from test_cleared_alpha import oracle_data, factors, root_zero


COUNTS = {"oracle_phases": 0, "residue_comparisons": 0, "matrix_traces": 0,
          "full_prime_powers": 0, "ramified_tails": 0, "refinements": 0,
          "cli_exits": [], "mutant_exits": {}, "max_N": 0, "max_q_bits": 0}
MUTANTS = ("negative_sign", "wrong_newton_degree", "star_c_only", "star_z_only",
           "radical_precision", "wrong_j", "omit_half", "reverse_chi",
           "tail_complement", "alpha_is_inverse")


def h(n):
    return sut.encode_int(n)


def params(N, M):
    return {"mode": "presentation", "N": h(N), "M": h(M)}


class Oracle:
    def __init__(self, N, M):
        self.N, self.M = N, M
        self.phi, self.G, self.U = oracle_data(N)
        self.m = len(self.phi) - 1
        self.size = 2 * self.m
        self.zero, self.one = self.const(0), self.const(1)
        self.c = tuple(F(int(i == self.m)) for i in range(self.size))
        self.z = self.reduce({(0, 1): F(1)})

    def const(self, n):
        return (F(n),) + (F(0),) * (self.size - 1)

    def reduce(self, monomials):
        # Sparse C,Z monomials, eliminate C^2 first, then Z^m.
        a = dict(monomials)
        for c in range(max((i for i, _ in a), default=0), 1, -1):
            for (ci, zi), value in list(a.items()):
                if ci == c:
                    del a[ci, zi]
                    for key, v in (((ci - 1, zi), value), ((ci - 2, zi), -self.M * value)):
                        a[key] = a.get(key, F(0)) + v
        for z in range(max((j for _, j in a), default=0), self.m - 1, -1):
            for c in (0, 1):
                value = a.pop((c, z), F(0))
                for j, b in enumerate(self.phi[:-1]):
                    key = c, z - self.m + j
                    a[key] = a.get(key, F(0)) - value * b
        return tuple(a.get((c, j), F(0)) for c in (0, 1) for j in range(self.m))

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def scale(self, a, n):
        return tuple(x * n for x in a)

    def mul(self, a, b):
        poly = {}
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                key = i // self.m + j // self.m, i % self.m + j % self.m
                poly[key] = poly.get(key, F(0)) + x * y
        return self.reduce(poly)

    def star(self, a):
        poly = {}
        for i, x in enumerate(a):
            z = (-(i % self.m)) % self.N
            for key, v in (((0, z), x),) if i < self.m else (((0, z), x), ((1, z), -x)):
                poly[key] = poly.get(key, F(0)) + v
        return self.reduce(poly)

    def power(self, a, n):
        # Linear iteration deliberately differs from production binary powering.
        out = self.one
        for _ in range(n):
            out = self.mul(out, a)
        return out

    @lru_cache(None)
    def trace(self, a):
        result = F(0)
        for j in range(self.size):
            basis = tuple(F(int(i == j)) for i in range(self.size))
            result += self.mul(a, basis)[j]
        COUNTS["matrix_traces"] += 1
        return result

    def triple(self, a):
        return a, a, a

    def tmul(self, a, b):
        return tuple(self.mul(x, y) for x, y in zip(a, b))

    def tstar(self, a):
        return self.star(a[1]), self.star(a[0]), self.star(a[2])

    def atom(self, op):
        if op in ("c", "traceOne"):
            return self.triple(self.c)
        if op == "z":
            return self.triple(self.z)
        if op == "j":
            return self.triple(self.scale(self.add(self.scale(self.c, 2), self.const(-1)),
                                          F(1, 4 * self.M - 1)))
        if op == "half":
            return self.triple(self.const(F(1, 2)))
        if op == "e":
            return self.one, self.zero, self.zero
        if op == "f":
            return self.zero, self.one, self.zero
        if op in ("alpha", "alpha_inverse"):
            a = self.U if op == "alpha" else self.G
            v = tuple(map(F, a)) + (F(0),) * self.m
            return self.scale(v, F(1, self.N) if op == "alpha" else 1), self.one, self.one
        raise ValueError(op)

    def lift(self, slots, D, q):
        # Full local powers; reconstruct quadratic coordinates from TWO roots.
        ints = [[x * D for x in a] for a in slots]
        if any(x.denominator != 1 for a in ints for x in a):
            raise AssertionError("oracle denominator does not clear all slots")
        ints = [[int(x) for x in a] for a in ints]
        out, modulus = [0] * self.size, 1
        for p, k, pk in factors(q):
            COUNTS["full_prime_powers"] += 1
            if self.M % p:
                local = [x % pk for x in ints[2]]
                COUNTS["ramified_tails"] += int((4 * self.M - 1) % p == 0)
            else:
                r0 = root_zero(self.M, p, k)
                r1 = (1 - r0) % pk
                a, b = [], []
                for i in range(self.m):
                    v0 = (ints[0][i] + r0 * ints[0][self.m + i]) % pk
                    v1 = (ints[1][i] + r1 * ints[1][self.m + i]) % pk
                    slope = (v1 - v0) * pow(r1 - r0, -1, pk) % pk
                    a.append((v0 - r0 * slope) % pk)
                    b.append(slope)
                local = a + b
            inv = pow(modulus, -1, pk)
            out = [x + modulus * ((y - x) * inv % pk) for x, y in zip(out, local)]
            modulus *= pk
        return [x % q for x in out]

    def phase(self, slots, op="psi_f"):
        if op == "psi0":
            slots = self.tmul(self.tmul(self.atom("j"), self.atom("alpha")),
                               self.tmul(self.tstar(self.atom("alpha")), slots))
        D = math.lcm(*(x.denominator for a in slots for x in a))
        lift = tuple(map(F, self.lift(slots, D, D)))
        COUNTS["oracle_phases"] += 1
        return self.trace(lift) / D % 1

    def evaluate(self, nodes):
        values, kinds = [], []
        for node in nodes:
            op = node["op"]
            if op == "rat":
                value = self.triple(self.const(F(int(node["numerator"], 16), int(node["denominator"], 16))))
            elif op in {"c", "traceOne", "z", "alpha", "alpha_inverse", "j", "half", "e", "f"}:
                value = self.atom(op)
            elif op in {"add", "sub", "mul"}:
                a, b = values[node["a"]], values[node["b"]]
                value = self.tmul(a, b) if op == "mul" else tuple(
                    self.add(x, self.scale(y, -1 if op == "sub" else 1)) for x, y in zip(a, b))
            elif op in {"neg", "star", "div", "pow"}:
                a = values[node["a"]]
                if op == "star":
                    value = self.tstar(a)
                elif op in {"neg", "div"}:
                    scale = -1 if op == "neg" else F(1, int(node["integer"], 16))
                    value = tuple(self.scale(x, scale) for x in a)
                else:
                    n = int(node["integer"], 16)
                    if n < 0:
                        atom = nodes[node["a"]]["op"]
                        a = self.atom({"alpha": "alpha_inverse", "alpha_inverse": "alpha"}[atom]) if atom != "z" else self.tstar(a)
                        n = -n
                    value = tuple(self.power(x, n) for x in a)
            elif op == "vector":
                values.append(tuple(values[i] for i in node["items"]))
                kinds.append("vector")
                continue
            elif op in {"dot", "chi", "beta", "semichar"}:
                x = values[node["x"]]
                y = x if op == "semichar" else values[node["y"]]
                value = self.triple(self.zero)
                for a, b in zip(x, y):
                    prod = self.tmul(a, b if op == "dot" else self.tstar(b))
                    value = tuple(self.add(u, v) for u, v in zip(value, prod))
                if op != "dot":
                    factor = self.tstar(self.atom("c")) if op == "chi" else self.atom("half")
                    if op == "semichar":
                        factor = self.tmul(factor, self.atom("c"))
                    value = self.phase(self.tmul(factor, value), "psi0")
            elif op in {"psi_f", "psi0"}:
                value = self.phase(values[node["a"]], op)
            elif op in {"phase_add", "phase_sub"}:
                value = (values[node["a"]] + (-1 if op == "phase_sub" else 1) * values[node["b"]]) % 1
            elif op == "phase_scale":
                value = values[node["a"]] * int(node["integer"], 16) % 1
            else:
                raise ValueError(op)
            values.append(value)
            kinds.append("phase" if isinstance(value, F) else "scalar")
        return values, kinds


def fixture(denominator=3):
    nodes = []
    def put(op, **kw):
        nodes.append({"op": op, **kw})
        return len(nodes) - 1
    c, z, a, ai = (put(op) for op in ("c", "z", "alpha", "alpha_inverse"))
    sa = put("star", a=a)
    one = put("rat", numerator="1", denominator="1")
    r = put("rat", numerator="-5", denominator=h(-denominator))
    cz = put("add", a=c, b=z)
    x = put("mul", a=a, b=cz)
    x = put("div", a=x, integer=h(denominator))
    y = put("sub", a=sa, b=ai)
    y = put("add", a=y, b=r)
    square = put("pow", a=x, integer="2")
    zero_power = put("pow", a=x, integer="0")
    negative = put("pow", a=a, integer="-2")
    zi = put("pow", a=z, integer="-3")
    e, f = put("e"), put("f")
    tail = put("sub", a=put("sub", a=one, b=e), b=f)
    vx, vy = put("vector", items=[x, y]), put("vector", items=[y, c])
    dot = put("dot", x=vx, y=vy)
    scalars = [c, z, a, ai, sa, r, x, y, square, zero_power, negative, zi, tail, dot]
    phases = [put(op, a=i) for i in (x, y, dot) for op in ("psi_f", "psi0")]
    phases += [put("semichar", x=vx), put("chi", x=vx, y=vy), put("beta", x=vx, y=vy)]
    diff = put("phase_sub", a=phases[0], b=phases[1])
    doubled = put("phase_scale", a=phases[-3], integer="2")
    combined = put("phase_add", a=diff, b=doubled)
    phases += [diff, doubled, combined, put("phase_scale", a=combined, integer="-3")]
    return nodes, phases, scalars


def phase_value(record):
    return F(int(record["numerator"], 16), int(record["denominator"], 16))


class PhaseTests(unittest.TestCase):
    def compare(self, N, M, nodes, outputs):
        oracle = Oracle(N, M)
        expected, kinds = oracle.evaluate(nodes)
        program = sut.PhaseProgram(params(N, M), nodes)
        result = program.result(outputs)
        self.assertEqual(result["semantics"], "presentation-only")
        for record in result["phases"]:
            self.assertEqual(phase_value(record), expected[record["node"]])
        for ev in result["evidence"]:
            q = int(ev["modulus"], 16)
            lift = tuple(F(int(x, 16)) for x in ev["lift"])
            trace = oracle.trace(lift)
            self.assertEqual(trace, int(ev["trace"], 16))
            self.assertTrue(all(0 <= x < q for x in lift))
            self.assertEqual(trace / q % 1, expected[ev["node"]])
        COUNTS["max_N"] = max(N, COUNTS["max_N"])
        return program, oracle, expected, kinds

    def test_newton_against_multiplication_matrices(self):
        for N in range(1, 25):
            for M in (1, 2, 6):
                p = sut.PhaseProgram(params(N, M), [])
                o = Oracle(N, M)
                for j in range(2 * p.m):
                    basis = [int(i == j) for i in range(2 * p.m)]
                    self.assertEqual(p.trace(basis), o.trace(tuple(map(F, basis))))
                self.assertEqual(p.trace(p._constant(1, 100000)), 2 * p.m)

    def test_independent_phase_grid(self):
        for N in range(1, 13):
            for M in (1, 2, 3, 6):
                for d in (1, 2, 3, 5):
                    nodes, outputs, _ = fixture(d)
                    self.compare(N, M, nodes, outputs)

    def test_full_power_residues_refinement_and_tails(self):
        for N, M in ((1, 1), (3, 11), (4, 2), (9, 6), (5, 10)):
            nodes, outputs, scalars = fixture(2)
            p, o, values, _ = self.compare(N, M, nodes, outputs)
            moduli = (1, 8, 27, 25, 49, 43**3, 72, 2**80 * 3**12 * 5**4 * 7**3)
            for i in scalars:
                D = p.clearer(i)
                for q in moduli:
                    actual = p.residue(i, q)
                    self.assertEqual(actual, o.lift(values[i], D, q))
                    COUNTS["residue_comparisons"] += 1
                    COUNTS["max_q_bits"] = max(COUNTS["max_q_bits"], q.bit_length())
                    self.assertEqual([x % q for x in p.residue(i, q * 6)], actual)
                    COUNTS["refinements"] += 1
        # At N=3,M=11, the quadratic tail p=43 is ramified; retained above.
        self.assertGreater(COUNTS["ramified_tails"], 0)

    def test_sign_half_order_and_period(self):
        nodes = [{"op": "c"}, {"op": "div", "a": 0, "integer": "3"},
                 {"op": "rat", "numerator": "1", "denominator": "1"},
                 {"op": "vector", "items": [1]}, {"op": "vector", "items": [2]},
                 {"op": "psi_f", "a": 1}, {"op": "neg", "a": 1},
                 {"op": "psi_f", "a": 6}, {"op": "psi0", "a": 1},
                 {"op": "semichar", "x": 4}, {"op": "chi", "x": 3, "y": 4},
                 {"op": "chi", "x": 4, "y": 3},
                 {"op": "phase_scale", "a": 9, "integer": "2"},
                 {"op": "phase_sub", "a": 10, "b": 11}]
        p, _, _, _ = self.compare(1, 2, nodes, [5, 7, 8, 9, 10, 11, 12, 13])
        self.assertEqual([phase_value(x) for x in p.result([5, 7, 8, 9, 10, 11, 12])["phases"]],
                         [F(1, 3), F(2, 3), F(2, 3), F(1, 2), F(0), F(1, 3), F(0)])
        # Repeated phase uses, nonminimal rational names, negative exponents.
        for n, d in ((-1, 2), (3, 2), (7, 6), (0, 9)):
            ns = [{"op": "c"}, {"op": "rat", "numerator": h(n), "denominator": h(d)},
                  {"op": "mul", "a": 0, "b": 1}, {"op": "psi_f", "a": 2}]
            self.assertEqual(phase_value(sut.PhaseProgram(params(1, 2), ns).result([3])["phases"][0]), F(n, d) % 1)

    def test_star_laws_dyadic_and_empty(self):
        for N, M in ((1, 2), (4, 2), (9, 6)):
            nodes, outputs, scalars = fixture(2)
            x = scalars[6]
            st = len(nodes)
            nodes += [{"op": "star", "a": x}, {"op": "psi_f", "a": st},
                      {"op": "psi_f", "a": x}, {"op": "psi0", "a": st},
                      {"op": "psi0", "a": x}, {"op": "vector", "items": []},
                      {"op": "semichar", "x": st + 5}]
            p, _, _, _ = self.compare(N, M, nodes, list(range(st + 1, st + 5)) + [st + 6])
            values = [phase_value(x) for x in p.result([st + 1, st + 2, st + 3, st + 4, st + 6])["phases"]]
            self.assertEqual(values[0], values[1])
            self.assertEqual((values[2] + values[3]) % 1, 0)
            self.assertEqual(values[-1], 0)
        p = sut.PhaseProgram(params(4, 2), [{"op": "alpha"}])
        self.assertEqual(p.residue(0, 1), [0] * 4)
        self.assertNotEqual(p.residue(0, p.clearer(0)), [0] * 4)
        # Losing p^2 digits changes a phase although numerators coincide mod p.
        for n in (1, 6):
            ns = [{"op": "rat", "numerator": h(n), "denominator": h(25)}, {"op": "psi_f", "a": 0}]
            value = phase_value(sut.PhaseProgram(params(1, 2), ns).result([1])["phases"][0])
            self.assertEqual(value, F(2 * n, 25) % 1)

    def test_actual_degree_is_essential_and_GU_scope(self):
        # Phi3 quotient has GU=3; the raw product equals 3-4*Phi3.
        o = Oracle(3, 1)
        raw = [0] * 3
        for i, a in enumerate(o.G):
            for j, b in enumerate(o.U):
                raw[i + j] += a * b
        self.assertEqual(raw, [-1, -4, -4])
        self.assertNotEqual(raw, [3, 0, 0])
        self.assertEqual(o.mul(tuple(map(F, o.G)) + (F(0), F(0)),
                               tuple(map(F, o.U)) + (F(0), F(0))), o.const(3))
        # Actual overlap E=Q(C), C^2-C+1=0, Z=C-1: F3(Z)=0.
        actual = Oracle(1, 1)
        z = actual.add(actual.c, actual.const(-1))
        self.assertEqual(actual.add(actual.add(actual.mul(z, z), z), actual.one), actual.zero)
        self.assertEqual(o.trace(o.one), 4)
        self.assertEqual(actual.trace(actual.one), 2)
        ns = [{"op": "rat", "numerator": "1", "denominator": "4"}, {"op": "psi_f", "a": 0}]
        out = sut.PhaseProgram(params(3, 1), ns).result([1])
        self.assertEqual(out["semantics"], "presentation-only")
        self.assertEqual(phase_value(out["phases"][0]), 0)
        self.assertEqual(actual.trace(actual.one) / 4, F(1, 2))

    def test_literal_parameter_derivation_without_expansion(self):
        # Only the parameter arithmetic runs; no huge Phi_N is constructed.
        d = 9239
        while any(d % p == 0 for p in range(2, math.isqrt(d) + 1)):
            d += 18480
        for s in (0, 1, 2, 3, 8, 9):
            data = sut.parameter_data({"mode": "literal", "N0": h(18480), "d": h(d), "s": h(s)})
            k = 0
            while 3 ** (k + 1) <= s:
                k += 1
            self.assertEqual(data["N"], 18480 * 3 ** (k + 5) * 2**s)
            self.assertEqual(data["M"], (d + 1) // 4)
            self.assertEqual(math.gcd(data["N"], d), 1)
        for N0, d, s in ((1, 7, 0), (18480, 18479, 0), (18480, 9239 * 3, 0), (18480, 9239, -1)):
            with self.assertRaises(sut.PhaseError):
                sut.parameter_data({"mode": "literal", "N0": h(N0), "d": h(d), "s": h(s)})

    def test_represented_unit_changes_character_not_selected_choice(self):
        # Quadratic degree-correct model: two explicit inverses on the c-patch
        # of 3 have identical ideal/valuation information, different unit signs.
        nodes = [{"op": "e"}, {"op": "rat", "numerator": "1", "denominator": "1"},
                 {"op": "div", "a": 0, "integer": "3"},
                 {"op": "sub", "a": 1, "b": 0},
                 {"op": "add", "a": 3, "b": 2},
                 {"op": "sub", "a": 3, "b": 2},
                 {"op": "psi0", "a": 4}, {"op": "psi0", "a": 5}]
        p, _, _, _ = self.compare(1, 3, nodes, [6, 7])
        self.assertEqual([phase_value(x) for x in p.result([6, 7])["phases"]], [F(1, 3), F(2, 3)])
        with self.assertRaises(sut.PhaseError):
            sut.PhaseProgram(params(1, 3), [{"op": "chosen_generator_inverse"}])

    def test_codec_API_rejections_and_request_immutability(self):
        nodes, outputs, _ = fixture()
        req = {"schema": "native-phase-v1", "parameters": params(4, 2), "nodes": nodes, "outputs": outputs}
        before = copy.deepcopy(req)
        self.assertEqual(sut.run(req), sut.run(sut.loads(json.dumps(req))))
        self.assertEqual(req, before)
        self.assertEqual(sut.PhaseProgram(params(1, 1), []).result([])["phases"], [])
        for value in (True, 1, 1.5, None, "00", "-0", "+1", "0x1", "A", " 1", "١", ""):
            with self.assertRaises(sut.PhaseError):
                sut.decode_int(value)
        for text in ('{"x":1,"x":2}', 'NaN', 'Infinity', '{} {}', ''):
            with self.assertRaises(sut.PhaseError):
                sut.loads(text)
        for value in (b"{}", None, True, {}):
            with self.assertRaises(sut.PhaseError):
                sut.loads(value)
        bad_nodes = [[{"op": "trace", "answer": "1"}], [{"op": "alpha", "phase": "1"}],
                     [{"op": "star", "a": 0}], [{"op": "rat", "numerator": "1", "denominator": "0"}],
                     [{"op": "c"}, {"op": "div", "a": 0, "integer": "0"}],
                     [{"op": "c"}, {"op": "pow", "a": 0, "integer": "-1"}],
                     [{"op": "c"}, {"op": "star", "a": True}],
                     [{"op": "vector", "items": []}, {"op": "psi_f", "a": 0}],
                     [{"op": "vector", "items": []}, {"op": "c"},
                      {"op": "vector", "items": [1]}, {"op": "chi", "x": 0, "y": 2}]]
        for bad in bad_nodes:
            with self.assertRaises(sut.PhaseError):
                sut.PhaseProgram(params(1, 2), bad)
        p = sut.PhaseProgram(params(1, 2), [{"op": "c"}])
        for q in (0, -1, True, 1.5):
            with self.assertRaises(sut.PhaseError):
                p.residue(0, q)
        with self.assertRaises(sut.PhaseError):
            p.result([0])

    def test_cli_success_failure_and_bytes(self):
        nodes, outputs, _ = fixture()
        req = {"schema": "native-phase-v1", "parameters": params(4, 2), "nodes": nodes, "outputs": outputs}
        script = str(Path(__file__).with_name("native_phase.py"))
        for payload, args, expected in ((json.dumps(req).encode(), [], 0), (b"{}", [], 2),
                                        (b"{} {}", [], 2), (b"NaN", [], 2), (b"\xff", [], 2),
                                        (b"{}", ["extra"], 2)):
            run = subprocess.run([sys.executable, "-B", script, *args], input=payload, capture_output=True, timeout=30)
            COUNTS["cli_exits"].append(run.returncode)
            self.assertEqual(run.returncode, expected, run.stderr)
            if expected == 0:
                self.assertEqual(json.loads(run.stdout), sut.run(req))
                self.assertEqual(run.stdout, (json.dumps(sut.run(req), sort_keys=True, separators=(",", ":")) + "\n").encode())
                self.assertEqual(run.stderr, b"")
            else:
                self.assertEqual(run.stdout, b"")

    def test_semantic_mutation_probe(self):
        nodes, outputs, _ = fixture(2)
        self.compare(4, 2, nodes, outputs)
        self.compare(3, 6, nodes, outputs)
        self.test_sign_half_order_and_period()

    def test_mutations_detected_in_child_memory_only(self):
        for name in MUTANTS:
            run = subprocess.run([sys.executable, "-B", str(Path(__file__)), "--mutant", name],
                                 capture_output=True, text=True, timeout=30)
            status = json.loads(run.stdout)
            COUNTS["mutant_exits"][name] = run.returncode
            self.assertEqual(run.returncode, 1, (name, run.stderr))
            self.assertEqual((status["tests"], status["failures"], status["errors"]), (1, 1, 0), (name, run.stderr))


def install_mutant(name):
    cls = sut.PhaseProgram
    if name == "negative_sign":
        original = cls._character
        def character(self, op, target):
            value, evidence = original(self, op, target)
            return -value % 1, evidence
        cls._character = character
    elif name == "wrong_newton_degree":
        original = cls.trace
        cls.trace = lambda self, a: 2 * original(self, a)
    elif name in ("star_c_only", "star_z_only"):
        original = cls._conjugate
        def conjugate(self, a, q):
            if name == "star_c_only":
                return [(x + y) % q for x, y in zip(a[:self.m], a[self.m:])] + [-y % q for y in a[self.m:]]
            return sut._star_z(a[:self.m], self.phi, q) + sut._star_z(a[self.m:], self.phi, q)
        cls._conjugate = conjugate
    elif name == "radical_precision":
        original = cls._evaluate
        cls._evaluate = lambda self, i, q: original(self, i, math.prod(p for p, _, _ in factors(q)))
    elif name in ("wrong_j", "omit_half", "reverse_chi"):
        original = cls._parse
        def parse(self, node):
            if name == "omit_half" and node["op"] == "half":
                node = {"op": "rat", "numerator": "1", "denominator": "1"}
            if name == "reverse_chi" and node["op"] == "chi":
                node = {**node, "x": node["y"], "y": node["x"]}
            result = original(self, node)
            # semichar synthesizes half internally, so mutate its atom too below.
            return result
        cls._parse = parse
        atom = cls._atom
        def changed_atom(self, op):
            if name == "omit_half" and op == "half":
                return self._scalar("rat", (1, 1), 1)
            return atom(self, op)
        cls._atom = changed_atom
        if name == "wrong_j":
            original_character = cls._character
            def character(self, op, target):
                v, e = original_character(self, op, target)
                return (-v % 1 if op == "psi0" else v), e
            cls._character = character
    elif name in ("tail_complement", "alpha_is_inverse"):
        original = sut.cleared_alpha
        def alpha(N, M, q):
            a = original(N, M, q)
            if name == "alpha_is_inverse":
                a["A"] = a["B"]
            else:
                m = a["degree"]
                # Corrupt f into 1-e only on a genuine off-M tail.
                if math.gcd(M, q) == 1 and q > 1:
                    a["A_star"] = [(x + (1 if i == 0 else 0)) % q for i, x in enumerate(a["A_star"])]
            return a
        sut.cleared_alpha = alpha
    else:
        raise ValueError(name)


if __name__ == "__main__":
    assert sys.version_info >= (3, 12)
    start = time.perf_counter()
    if len(sys.argv) == 3 and sys.argv[1] == "--mutant" and sys.argv[2] in MUTANTS:
        install_mutant(sys.argv[2])
        suite = unittest.TestSuite([PhaseTests("test_semantic_mutation_probe")])
    elif len(sys.argv) == 1:
        suite = unittest.defaultTestLoader.loadTestsFromTestCase(PhaseTests)
    else:
        raise SystemExit(2)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    print(json.dumps({"successful": result.wasSuccessful(), "tests": result.testsRun,
                      "failures": len(result.failures), "errors": len(result.errors),
                      "elapsed_seconds": time.perf_counter() - start, "scope": COUNTS}, sort_keys=True))
    sys.exit(0 if result.wasSuccessful() else 1)
