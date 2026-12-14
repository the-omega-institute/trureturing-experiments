"""Exact formal series and native products for the eighth-order Pell deficit."""

from collections import defaultdict, deque
from fractions import Fraction as Q
from functools import cache
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


OWNER = Path(__file__).resolve().parents[1]
NATIVE = run_path(str(OWNER / "seventh-order" / "check_native.py"))
RADIAL = run_path(str(OWNER / "seventh-order" / "check_radial.py"))
MODEL_SHA256 = "1e1b64fafb081f4f6103dc4b7107d801987ef81877e1703ca4e1f0e618636ad5"
A, F = NATIVE["A"], NATIVE["F_PAIR"]
TAIL = (60, 12, 10, 8, 11, 19, 16, 55, 19)
TAIL_ROWS = "000101021"
MEDIUM = ("AFAF", "AAFF")
FINE = ("A"*34 + "F"*32 + "AA", "AA" + "F"*32 + "A"*34)
SIX_BEST = ("001021", "010120", "101021", "110120")
DENOMINATOR = 4194304
PRECISION = 10


class Series:
    """Sparse rational polynomials in eta and auxiliary variables, modulo eta**10."""

    def __init__(self, terms):
        self.terms = {key: Q(value) for key, value in terms.items() if value}

    @staticmethod
    def constant(value):
        return Series({(0, ()): value})

    def __bool__(self):
        return bool(self.terms)

    def __eq__(self, other):
        other = other if isinstance(other, Series) else Series.constant(other)
        return self.terms == other.terms

    def __add__(self, other):
        other = other if isinstance(other, Series) else Series.constant(other)
        terms = defaultdict(Q, self.terms)
        for key, value in other.terms.items():
            terms[key] += value
        return Series(terms)

    __radd__ = __add__

    def __neg__(self):
        return -1 * self

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, Series):
            return Series({key: value*other for key, value in self.terms.items()})
        terms = defaultdict(Q)
        for (i, variables), left in self.terms.items():
            for (j, factors), right in other.terms.items():
                if i + j < PRECISION:
                    key = (i+j, tuple(sorted(variables + factors)))
                    terms[key] += left*right
        return Series(terms)

    __rmul__ = __mul__

    def __pow__(self, exponent):
        result = Series.constant(1)
        for _ in range(exponent):
            result *= self
        return result

    def cut(self, modulus):
        return Series({key: value for key, value in self.terms.items() if key[0] < modulus})

    def coefficient(self, degree):
        return Series({(0, variables): value for (i, variables), value in self.terms.items()
                       if i == degree})

    def evaluate(self, **values):
        total = Q(0)
        for (degree, variables), coefficient in self.terms.items():
            assert degree == 0
            for variable in variables:
                coefficient *= values[variable]
            total += coefficient
        return total

    def unit_power(self, exponent, modulus=PRECISION):
        delta = self.cut(modulus) - 1
        assert not delta.cut(1)
        total = term = Series.constant(1)
        for i in range(1, modulus):
            term = (term*delta).cut(modulus) * (Q(exponent-i+1) / i)
            if not term:
                break
            total += term
        return total

    def __truediv__(self, other):
        if isinstance(other, Series):
            leading = other.terms[(0, ())]
            return self * (other/leading).unit_power(-1) / leading
        return self * Q(1, other)

    def polynomial(self):
        # The order matches the archived rational polynomial in the phase z.
        parts = []
        for (_, variables), coefficient in sorted(self.terms.items(), reverse=True):
            sign = "-" if coefficient < 0 else "+"
            variable = "*".join(variables)
            if variables and len(set(variables)) == 1 and len(variables) > 1:
                variable = f"{variables[0]}**{len(variables)}"
            magnitude = str(abs(coefficient))
            term = magnitude if not variable else f"{magnitude}*{variable}"
            parts.append((sign, term))
        if not parts:
            return "0"
        sign, term = parts[0]
        return ("-" if sign == "-" else "") + term + "".join(f" {s} {t}" for s, t in parts[1:])


def variable(name):
    return Series({(0, (name,)): 1})


eta = Series({(1, ()): 1})
z, w = map(variable, ("z", "w"))
a, c = 1 - eta/2, 1 - eta
p7 = sum(Q(n, d)*eta**i for i, n, d in (
    (2, 7, 32), (3, 19, 64), (4, 621, 2048), (5, 2269, 8192),
    (6, 15985, 65536), (7, 8147, 32768),
))
z0 = Q(3, 16)
phase_square = (z-z0)**2/8


def radius_ratio(ratio):
    return ((1+ratio**2)/2).unit_power(Q(1, 2))


def row_step(state, row):
    # P, Q, T are p, q, t divided by sqrt(2)*u. H is v/u.
    p, q, h, t = state
    u = Series.constant(1)
    if row == "2":
        h, t = c*h, c*t
    else:
        transfer = eta*(p+q)/2
        kick = (1-2*int(row))*eta/2
        p, q = c*p+transfer, c*q+transfer
        u, h, t = c, a*h+kick*t, a*t+kick*h
    next_u = p*u
    return ((p**2/2+(u**2+h**2)/4)/next_u, (q**2/2+t**2/4)/next_u,
            h/u, q*t/next_u)


def matched_loss(rows, target, inlet_masses=(0, 0, 0)):
    minor, leakage, contrast = inlet_masses
    inlet = Series.constant(1)
    for degree in range(1, PRECISION+1):
        state = (radius_ratio(inlet)+minor*eta**2, leakage*eta**2, inlet, contrast*eta**2)
        for row in rows:
            state = row_step(state, row)
        p, q, actual, _ = state
        residual = target - actual
        if not residual:
            return 1-(1+actual)/(2*(p+q)), 1-radius_ratio(actual)/(p+q)
        assert degree < PRECISION and not residual.cut(degree), (rows, degree)
        inlet += eta**degree * residual.coefficient(degree)
    raise AssertionError("terminal ratio was not matched")


def exp_phase(phase):
    return 1 + phase + phase**2/2 + phase**3/6


@cache
def reference(rows):
    return matched_loss(rows, exp_phase(eta**3*z))


def coefficient_checks():
    five_best = []
    for f, g, j in product("012", "01", "01"):
        rows = f+g+j+"2"+str(1-int(j))
        loss, _ = reference(rows)
        assert loss.cut(6) == p7.cut(6)
        gap = (loss-p7).coefficient(6) - phase_square
        assert gap in [Q(n, 65536) for n in (0, 48, 256, 304)], rows
        if not gap:
            five_best.append(rows)
    assert five_best == ["00120", "01021", "10120", "11021"]

    seventh_gaps = {}
    for head, tail in product("012", five_best):
        rows = head+tail
        loss, _ = reference(rows)
        assert loss.cut(7) == p7.cut(7) + eta**6*phase_square
        gap = (loss-p7).coefficient(7) + 15*(z-z0)/256
        assert gap in [Q(n, 32768) for n in (0, 6, 64, 70)], rows
        seventh_gaps[rows] = gap.polynomial()
    assert tuple(rows for rows, gap in seventh_gaps.items() if gap == "0") == SIX_BEST

    seventh = p7 + eta**6*phase_square - 15*eta**7*(z-z0)/256
    cases, radial_cases = {}, {}
    for rows in (*SIX_BEST, *(h+t for h, t in product("012", SIX_BEST))):
        loss, radial = reference(rows)
        assert loss.cut(8) == seventh
        intercept = radial.coefficient(8).evaluate(z=0)
        eighth = loss.coefficient(8)
        assert radial.coefficient(8) == intercept - 313*z/8192 + z**2/32
        assert (loss-radial).coefficient(8) == -7*z**2/256
        assert eighth == intercept - 313*z/8192 + z**2/256
        minimized = eighth.evaluate(z=z0) - Q(225, 32768)
        assert minimized == intercept - Q(58272, DENOMINATOR)
        # Cross-check the projective recurrence with the maintained
        # homogeneous square at the three rational phases of R587.
        for phase in (-1, 0, 1):
            homogeneous = RADIAL["losses"](tuple(map(int, rows)), Q(phase))
            assert homogeneous == tuple(radial.coefficient(i).evaluate(z=phase)
                                        for i in range(9)), (rows, phase)
        radial_cases[rows] = {
            "radial_aligned": str(intercept), "loss_polynomial": eighth.polynomial(),
            "phase_minimized": str(minimized),
        }
        if len(rows) == 6:
            continue
        expected = 1494911 if rows[1:] in ("101021", "010120") else 1500031
        expected += 192*(rows[0] == "2")
        assert intercept == Q(expected, DENOMINATOR)
        six_loss, _ = reference(rows[1:])
        assert (loss-six_loss).coefficient(8) == Q(256 if rows[0] == "2" else 64, DENOMINATOR)
        mixed, _ = matched_loss(rows, exp_phase(eta**3*z), (Q(1, 8), Q(1, 4), Q(1, 8)))
        assert (mixed-loss).cut(9) == 0
        eight_minus_seven = {}
        for head in "012":
            extended, _ = reference(head+rows)
            assert (extended-loss).cut(9) == 0
            eight_minus_seven[head] = (extended-loss).coefficient(9).polynomial()
        cases[rows] = {
            "aligned_radial_numerator": expected, "minimized_numerator": expected-58272,
            "power_9_pure_loss": loss.coefficient(9).polynomial(),
            "power_9_mixed_inlet_minus_pure": (mixed-loss).coefficient(9).polynomial(),
            "power_9_eight_minus_seven": eight_minus_seven,
        }

    minimum = min(case["minimized_numerator"] for case in cases.values())
    assert minimum == cases[TAIL_ROWS[-7:]]["minimized_numerator"] == 1436639
    shift = variable("lambda")
    tuned, _ = matched_loss(TAIL_ROWS[-7:], exp_phase(z0*eta**3 + shift*eta**4))
    assert tuned.cut(9) == p7 + eta**8*(Q(minimum, DENOMINATOR)+(shift-Q(15, 64))**2/8)
    assert (tuned-p7).coefficient(8).evaluate(**{"lambda": 0}) - Q(minimum, DENOMINATOR) == Q(225, 32768)
    return {
        "precision": PRECISION, "sixth_minimizers": five_best, "seventh_gaps": seventh_gaps,
        "seven_rows": cases, "minimum_eighth_coefficient": str(Q(minimum, DENOMINATOR)),
        "phase_center": "3/16 + 15*eta/64",
    }, radial_cases


def addresses(pairs):
    return tuple(address for pair in pairs for address in (A if pair == "A" else F))


def pair_rows(pairs):
    return tuple(row for pair in pairs for row in ((0, 0) if pair == "A" else (1, 0)))


def sign_sums(pairs):
    rows = pair_rows(pairs)
    signs = tuple(1-2*row for row in rows)
    lags = [sum(u*v for u, v in zip(signs, signs[i:])) for i in (1, 2, 3)]
    adjacent = tuple(u*v for u, v in zip(signs, signs[1:]))
    quartets = sum(u*v for u, v in zip(adjacent, adjacent[2:]))
    return [*lags, quartets, sum(i*value for i, value in enumerate(adjacent, 2))]


def block_phase(pairs):
    q2, q3, x2, x3, x4 = map(variable, ("q2", "q3", "x2", "x3", "x4"))
    q = q2*eta**2 + q3*eta**3
    x = x2*eta**2 + x3*eta**3 + x4*eta**4
    normal_inverse = 1 + (Q(3, 2)-w/2)*eta
    inverse_a = a.unit_power(-1, 6)
    phase = Series.constant(0)
    for i, row in enumerate(pair_rows(pairs)):
        kick = (1-2*row)*eta/2
        vsq = w + i*w*(1-w)*eta
        qq, pp = c*q+eta/2, a-c*q
        v_factor, t_factor = a+kick*x, a*x+kick
        phase += (kick*x*inverse_a).cut(6)
        x = (qq*t_factor*(pp*v_factor).unit_power(-1, 5)).cut(5)
        q = ((qq**2+vsq*t_factor**2)*normal_inverse/2).cut(4)
    return phase


def reserve_checks():
    sums = {}
    for name, pairs, overlap in (("medium", MEDIUM, 2), ("fine", FINE, 4)):
        old, new = map(pair_rows, pairs)
        assert old[:overlap] == new[:overlap] and old[-overlap:] == new[-overlap:]
        sums[name] = [sign_sums(block) for block in pairs]
    medium, fine = sums["medium"], sums["fine"]
    assert [s[:2] for s in medium] == [[-1, 0], [-1, 4]]
    assert fine[0][:4] == fine[1][:4] == [7, 130, 5, 125]
    assert fine[1][4] - fine[0][4] == 8192
    medium_step = block_phase(MEDIUM[1])-block_phase(MEDIUM[0])
    fine_step = block_phase(FINE[1])-block_phase(FINE[0])
    assert medium_step.cut(5) == eta**4/4
    assert fine_step == 256*w*(1-w)*eta**5
    coarse_margin = Q(5, 8)*Q(1, 4) - Q(1, 8)
    fine_margin = Q(2, 136)*Q(256, 12) - Q(1, 4)
    assert coarse_margin == Q(1, 32) and fine_margin == Q(13, 204)
    return {
        "medium_sums": medium, "fine_sums": fine,
        "medium_eta4": medium_step.coefficient(4).polynomial(),
        "medium_eta5": medium_step.coefficient(5).polynomial(),
        "fine_eta5": fine_step.coefficient(5).polynomial(),
        "medium_margin": str(coarse_margin), "fine_margin": str(fine_margin),
        "shifted_eta8": "1436639/4194304", "unshifted_excess_eta8": "225/32768",
    }


def native_checks():
    gates, keys, reader, digest = NATIVE["read_model"]()
    assert digest == MODEL_SHA256
    NATIVE["verify_blocks"](gates, keys, reader)
    transpose, multiply = NATIVE["transpose"], NATIVE["multiply"]
    frame_key, conjugate = NATIVE["frame_key"], NATIVE["conjugate"]
    identity = NATIVE["IDENTITY"]

    @cache
    def advance(prefix, address):
        destination = multiply(gates[address], prefix)
        return destination, str(keys[frame_key(destination)])

    def trace(word):
        prefix, rows = identity, []
        for address in word:
            prefix, row = advance(prefix, address)
            rows.append(row)
        return prefix, "".join(rows)

    blocks = {
        "A": (A, "00"), "F": (F, "10"),
        "join": (NATIVE["JOIN"], "2200"), "split": (NATIVE["SPLIT"], "2020"),
        **{f"L{n}": (NATIVE["cluster"](n), "2"*n+"0") for n in (1, 3, 5)},
        **{f"{name}{i}": (addresses(pairs), "".join(map(str, pair_rows(pairs))))
           for name, choices in (("medium", MEDIUM), ("fine", FINE))
           for i, pairs in enumerate(choices)},
        "tail": (TAIL, TAIL_ROWS),
    }
    block_records = {}
    for name, (word, expected) in blocks.items():
        prefix, rows = trace(word)
        assert rows == expected and (prefix == identity) == (name != "tail"), name
        assert conjugate(transpose(prefix), reader) == reader, name
        block_records[name] = {"addresses": word, "rows": rows, "identity": prefix == identity}
    tail_product, _ = trace(TAIL)
    block_records["tail"]["product"] = tuple(tuple(map(str, row)) for row in tail_product)

    @cache
    def transitions(prefix):
        by_row = {row: {} for row in "012"}
        for address in range(len(gates)):
            destination, row = advance(prefix, address)
            first = next(value for line in destination for value in line if value)
            if first < 0:
                destination = tuple(tuple(-value for value in line) for line in destination)
            by_row[row].setdefault(destination, address)
        return by_row

    reachable = {identity: ()}
    frontier = deque([identity])
    while frontier:
        prefix = frontier.popleft()
        for destinations in transitions(prefix).values():
            for destination, address in destinations.items():
                if destination not in reachable:
                    reachable[destination] = reachable[prefix] + (address,)
                    frontier.append(destination)
    assert len(reachable) == 288

    @cache
    def paths_to(rows, allow_prefix):
        if not rows:
            return reachable if allow_prefix else {identity: ()}
        paths = {}
        for prefix, word in paths_to(rows[:-1], allow_prefix).items():
            for destination, address in transitions(prefix)[rows[-1]].items():
                paths.setdefault(destination, word + (address,))
        return paths

    readers = {sign: tuple(tuple(sign*v for v in row) for row in reader) for sign in (1, -1)}
    reader_sign = {}
    for prefix in reachable:
        pulled_back = conjugate(transpose(prefix), reader)
        for sign, signed_reader in readers.items():
            if pulled_back == signed_reader:
                reader_sign[prefix] = sign
    paths, exact_depth_counts = {}, defaultdict(int)
    for length in (7, 8):
        for head, tail in product(product("012", repeat=length-6), SIX_BEST):
            rows = "".join(head)+tail
            paths[rows] = {}
            for sign in readers:
                word = next(word for prefix, word in paths_to(rows, True).items()
                            if reader_sign.get(prefix) == sign)
                prefix, actual = trace(word)
                assert actual.endswith(rows) and conjugate(transpose(prefix), reader) == readers[sign]
                paths[rows][str(sign)] = word
                if any(reader_sign.get(prefix) == sign for prefix in paths_to(rows, False)):
                    exact_depth_counts[f"{length}:{sign}"] += 1
    assert exact_depth_counts == {"7:1": 2, "7:-1": 2, "8:1": 9, "8:-1": 9}
    return {
        "model_sha256": digest, "projective_prefix_products": len(reachable),
        "exact_depth_counts": exact_depth_counts, "suffix_witnesses": paths,
        "r587_positive_reader_tail": TAIL_ROWS, "blocks": block_records,
    }


def main():
    if not __debug__:
        sys.exit("Run without -O so the exact checks execute.")
    arithmetic, radial_cases = coefficient_checks()
    print(json.dumps({
        "arithmetic": arithmetic, "radial_and_loss": radial_cases,
        "native": native_checks(), "reserves": reserve_checks(),
    }, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
