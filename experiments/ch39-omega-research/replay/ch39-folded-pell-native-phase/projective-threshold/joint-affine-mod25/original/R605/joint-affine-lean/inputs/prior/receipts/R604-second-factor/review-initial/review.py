"""Rebuild the native language and compare the independent finite closures."""
import ast
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources/r603"
ROWS = "123"
SEED = (4, 1, 2, 0, 0)
PARTNERS = ((3, 4, 2, 0, 1), (4, 3, 2, 1, 0), (1, 0, 2, 4, 3))
READER = (-2, -12, 10, -7, -7)
H = ((1, 0, 1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (-1, 0, 1, 0))
IDENTITY = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))


def read_json(path):
    return json.loads(path.read_bytes())


def check_sources():
    for name, entry in read_json(ROOT / "source-manifest.json").items():
        data = (ROOT / name).read_bytes()
        assert len(data) == entry["bytes"]
        assert sha256(data).hexdigest() == entry["sha256"], name
    old = read_json(SOURCE / "inputs/manifest.json")
    for path in (SOURCE / "inputs").rglob("*"):
        if not path.is_file() or path.name == "manifest.json" and path.parent == SOURCE / "inputs":
            continue
        relative = str(path.relative_to(SOURCE))
        assert sha256(path.read_bytes()).hexdigest() == old[relative]["sha256"], relative
    for platform in (SOURCE, ROOT / "sources/r602"):
        for stream in ("stdout", "stderr", "exit", "argv.json"):
            assert (platform / "runs/final" / stream).is_file()
        assert (platform / "runs/final/exit").read_bytes() == b"0\n"
        assert not (platform / "runs/final/stderr").read_bytes()
    for stream in ("stdout", "stderr", "exit"):
        assert (SOURCE / "runs/final" / stream).read_bytes() == (SOURCE / "runs/independent" / stream).read_bytes()
    assert (SOURCE / "runs/initial/exit").read_bytes() == b"1\n"
    assert not (SOURCE / "runs/initial/stdout").read_bytes()
    assert (SOURCE / "runs/initial/stderr").stat().st_size > 0
    for stream in ("stdout", "stderr", "exit", "argv.json"):
        assert (SOURCE / "inputs/suffix/runs/final" / stream).read_bytes() == (
            ROOT / "sources/r602/runs/final" / stream).read_bytes()


def matrix(entries):
    return tuple(map(tuple, entries))


def mul(left, right):
    columns = tuple(zip(*right))
    return tuple(tuple(sum(a*b for a, b in zip(row, column)) for column in columns) for row in left)


def transpose(block):
    return tuple(zip(*block))


def scale(n, block):
    return tuple(tuple(n*x for x in row) for row in block)


def diagonal(block):
    return tuple(tuple(x if i == j else 0 for j, x in enumerate(row))
                 for i, row in enumerate(block))


def block(values):
    u, v, z, h, k = values
    return ((u, z, 0, 0), (z, v, 0, 0), (0, 0, h, 0), (0, 0, 0, k))


def archived_tags():
    source = (SOURCE / "inputs/suffix/inputs/r599/native.py").read_text()
    constants = {node.targets[0].id: ast.literal_eval(node.value)
                 for node in ast.parse(source).body
                 if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                 and node.targets[0].id in {"TRANSITIONS", "ACCEPTING"}}
    return constants["TRANSITIONS"], constants["ACCEPTING"]


class Native:
    def __init__(self):
        model = read_json(SOURCE / "inputs/audit/inputs/r599/frame-model.json")
        self.gates = tuple(map(matrix, model["gates_twice"]))
        self.bell = matrix(model["bell"])
        self.seed = tuple(model["seed_vector"])
        self.tags, self.accepting = archived_tags()
        root = scale(2, IDENTITY)
        assert mul(transpose(H), H) == root
        w = tuple((n,) for n in self.seed)
        moved = mul(transpose(H), w)
        assert mul(moved, transpose(moved)) == scale(4, block(SEED))
        assert len(self.gates) == len(set(self.gates)) == 64
        for gate in self.gates:
            assert mul(gate, transpose(gate)) == scale(4, IDENTITY)
        self.frames = [root]
        self.edges = []
        index = {root: 0}
        for frame in self.frames:
            edges = []
            for gate in self.gates:
                doubled = mul(gate, frame)
                assert all(x % 2 == 0 for row in doubled for x in row)
                target = tuple(tuple(x // 2 for x in row) for row in doubled)
                if target not in index:
                    index[target] = len(self.frames)
                    self.frames.append(target)
                edges.append(index[target])
            self.edges.append(edges)
        self.rows, self.signs = self.check_operators()
        self.certify_tags()

    def check_operators(self):
        units = tuple(tuple(int(i == j) for i in range(5)) for j in range(5))
        signatures = {}
        for row, partners in zip(ROWS, PARTNERS):
            signature = []
            for unit in units:
                mixed = [unit[i] + unit[partners[i]] for i in range(5)]
                mixed[2] = 2*unit[2] if row == "3" else 0
                signature.append(scale(32, block(mixed)))
            signatures[tuple(signature)] = row
        reference = ((16, 16, 0, 0), (16, -16, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0))
        rows = []
        signs = {}
        counts = Counter()
        for index, frame in enumerate(self.frames):
            assert mul(frame, transpose(frame)) == scale(4, IDENTITY)
            basis = mul(frame, H)
            dual = transpose(basis)
            signature = tuple(mul(mul(dual, diagonal(mul(mul(basis, block(unit)), dual))), basis)
                              for unit in units)
            row = signatures[signature]
            rows.append(row)
            reader = mul(mul(dual, self.bell), basis)
            if reader == reference or reader == scale(-1, reference):
                sign = 1 if reader == reference else -1
                signs[index] = sign
                counts[row, sign] += 1
                continue
            u, v, h, k = (reader[i][i] for i in range(4))
            numerators = (4*reader[0][1], u-v+h-k, u-v-h+k, u+v-h-k)
            assert u+v+h+k == 0
            for sign in (-1, 1):
                assert sum(max(0, sign*n) for n in numerators) <= 64
        assert signs[0] == 1
        assert Counter(rows) == dict.fromkeys(ROWS, 192)
        assert counts == {(row, sign): 4 for row in "12" for sign in (-1, 1)}
        return rows, signs

    def certify_tags(self):
        reachable = [frozenset({0})]
        tag_of = {reachable[0]: 0}
        for subset in reachable:
            tag = tag_of[subset]
            assert bool(subset.intersection(self.signs)) == (tag in self.accepting)
            for i, row in enumerate(ROWS):
                target = frozenset(dst for src in subset for dst in self.edges[src] if self.rows[dst] == row)
                label = self.tags[tag][i]
                if target not in tag_of:
                    reachable.append(target)
                    tag_of[target] = label
                assert tag_of[target] == label
        assert len(self.frames) == 576 and len(reachable) == 24
        assert set(tag_of.values()) == set(range(16))
        assert self.accepting == {0, 2, 4, 10}

    def tag(self, word, tag=0):
        for row in word:
            tag = self.tags[tag][int(row) - 1]
        return tag

    @cache
    def witness(self, word):
        paths = {0: ()}
        for row in word:
            next_paths = {}
            for src, prefix in sorted(paths.items(), key=lambda item: item[1]):
                for address, dst in enumerate(self.edges[src]):
                    if self.rows[dst] == row:
                        next_paths.setdefault(dst, prefix + (address,))
            paths = next_paths
        choices = [(path, self.signs[dst]) for dst, path in paths.items() if dst in self.signs]
        assert bool(choices) == (self.tag(word) in self.accepting)
        return min(choices) if choices else None

    def trace(self, addresses):
        current = 0
        word = ""
        for address in addresses:
            current = self.edges[current][address]
            word += self.rows[current]
        return word, self.signs.get(current)


def add(a, b):
    result = [0]*max(len(a), len(b))
    for i, n in enumerate(a):
        result[i] += n
    for i, n in enumerate(b):
        result[i] += n
    return result


def polynomial_mul(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


def remainder(poly, divisor, modulus):
    assert divisor[-1] == 1
    degree = len(divisor)-1
    work = [n % modulus for n in poly] + [0]*max(0, degree-len(poly))
    for i in range(len(work)-1, degree-1, -1):
        lead = work[i] % modulus
        for j in range(degree):
            work[i-degree+j] -= lead * divisor[j]
    return tuple(n % modulus for n in work[:degree])


def quotient_read(word, divisor, modulus):
    def reduce(poly):
        return remainder(poly, divisor, modulus)

    def times(x, y):
        return reduce(polynomial_mul(x, y))

    state = [(n, 0) for n in SEED]
    for row in word:
        partners = PARTNERS[int(row) - 1]
        mixed = [add(times((1, -1), state[i]), times((0, 1), state[j])) for i, j in enumerate(partners)]
        mixed[2] = state[2] if row == "3" else times((1, -2), state[2])
        u, v, z, h, k = mixed
        product2 = times(z, z)
        state = [add(times(u, u), product2), add(times(v, v), product2),
                 times(z, add(u, v)), times(h, h), times(k, k)]
    return reduce([sum(w * x[i] for w, x in zip(READER, state)) for i in range(2)])


def native_read(native, addresses, divisor, modulus):
    def reduce(poly):
        return remainder(poly, divisor, modulus)

    def times(left, right):
        return tuple(tuple(reduce(sum_poly(polynomial_mul(a, b) for a, b in zip(row, col)))
                           for col in transpose(right)) for row in left)

    inv2 = pow(2, -1, modulus)
    rho = tuple(tuple((a*b,) for b in native.seed) for a in native.seed)
    for address in addresses:
        gate = tuple(tuple((inv2*x,) for x in row) for row in native.gates[address])
        moved = times(times(gate, rho), transpose(gate))
        mixed = tuple(tuple(value if i == j else reduce(polynomial_mul((1, -2), value))
                            for j, value in enumerate(row)) for i, row in enumerate(moved))
        rho = times(mixed, mixed)
    trace = sum_poly(rho[i][i] for i in range(4))
    numerator = sum_poly([native.bell[i][j]*n for n in rho[i][j]] for i in range(4) for j in range(4))
    _, sign = native.trace(addresses)
    return reduce(add([5*sign*n for n in numerator], [-14*n for n in trace]))


def sum_poly(terms):
    result = [0]
    for term in terms:
        result = add(result, term)
    return result


def check_witness(native, word, digit, expected_tag, archive=None):
    divisor = (2+5*digit[1], 4+5*digit[0], 1)
    path, sign = native.witness(word)
    assert native.tag(word) == expected_tag and native.trace(path) == (word, sign)
    assert quotient_read(word, divisor, 25) == (0, 0)
    assert native_read(native, path, divisor, 25) == (0, 0)
    if archive is not None:
        old_path = archive["addresses_zero_based"]
        old_sign = archive["bell_sign"]
        assert native.trace(old_path) == (word, old_sign)
        assert native_read(native, old_path, divisor, 25) == (0, 0)
    return {"word": word, "tag": expected_tag, "addresses_zero_based": path, "sign": sign}


def direct_rational_tie(native):
    address = 2
    word, sign = native.trace([address])
    assert (word, sign) == ("2", 1) and native.tag(word) == 2
    retention = Fraction(163, 187)
    gate = scale(Fraction(1, 2), native.gates[address])
    seed = tuple((x,) for x in native.seed)
    moved = mul(gate, seed)
    rho = mul(moved, transpose(moved))
    mixed = tuple(tuple(x if i == j else retention*x for j, x in enumerate(row))
                  for i, row in enumerate(rho))
    squared = mul(mixed, mixed)
    score = sum(native.bell[i][j]*squared[j][i] for i in range(4) for j in range(4))
    score /= sum(squared[i][i] for i in range(4))
    assert score == Fraction(14, 5)
    q = [-12, 187]
    g = [2, 4, 1]
    reducible = polynomial_mul(q, g)
    imprimitive = [5*x for x in q]
    assert gcd(*q) == gcd(*reducible) == 1 and gcd(*imprimitive) == 5
    assert remainder(q, g, 5) == (3, 2)
    assert remainder(reducible, g, 5) == remainder(reducible, g, 25) == (0, 0)
    assert remainder(imprimitive, g, 5) == (0, 0)
    assert remainder([25*x for x in q], g, 25) == (0, 0)
    assert quotient_read(word, g, 5) != (0, 0)
    assert native_read(native, [address], g, 5) != (0, 0)
    return {"word": word, "address": address, "score": str(score), "c": str(retention),
            "minimal_polynomial": q, "primitive_reducible_relation": reducible,
            "imprimitive_relation_mod5": imprimitive, "imprimitive_relation_mod25": [25*x for x in q],
            "comparison_mod5": quotient_read(word, g, 5)}


def lift_checks():
    g = [2, 4, 1]
    simple = [7, 14, 1, 5]  # Degree drops mod 5 and the coefficient of X^3 is a nonunit.
    repeated = add(polynomial_mul(g, g), [-5])
    found = {}
    for name, coefficients in (("simple_nonmonic", simple), ("repeated", repeated)):
        assert gcd(*coefficients) == 1 and remainder(coefficients, g, 5) == (0, 0)
        found[name] = {"coefficients": coefficients, "monic_lift_digits": [
            (u, v) for u, v in product(range(5), repeat=2)
            if remainder(coefficients, [2+5*v, 4+5*u, 1], 25) == (0, 0)]}
    assert len(found["simple_nonmonic"]["monic_lift_digits"]) == 1
    assert not found["repeated"]["monic_lift_digits"]
    # g(X)^2-5 has a physical root and is irreducible over Q.
    # Over Q(sqrt(5)), the quadratic g(X)-sqrt(5) has discriminant 8+4sqrt(5),
    # whose field norm is -16. A square would have a nonnegative norm.
    assert repeated == [-1, 16, 20, 8, 1] and Fraction(2)**2 < 5 < Fraction(17, 4)**2
    assert all((x*x+4*x+2) % 5 for x in range(5))
    return found


def tags_input(native):
    numbers = [x for row in native.tags for x in row]
    numbers += [int(i in native.accepting) for i in range(16)]
    return " ".join(map(str, numbers)) + "\n"


def compare_prime(native, lines, archive, r602):
    sizes = None
    zero_classes = []
    suffixes = {}
    for kind, *fields in lines:
        if kind == "prime":
            sizes = list(map(int, fields))
        elif kind == "class":
            word, centers, *data, tag, tail = fields
            zero_classes.append({"word": word.replace("-", ""), "centers_capped_at_two": int(centers),
                                 "payload": [[int(n) % 5, int(n) // 5] for n in data],
                                 "tag": int(tag), "tail": tail.replace("-", "")})
        elif kind == "suffix":
            suffix, eligible, zeros, first, rejected, first_rejected, *pairs = fields
            support = sorted([int(v) % 5, int(v) // 5, int(n)] for v, n in zip(pairs[::2], pairs[1::2]))
            suffixes[suffix] = {"eligible": int(eligible), "zeros": int(zeros),
                                "shortest": first, "rejected_zeros": int(rejected),
                                "shortest_rejected": first_rejected, "readouts": support}
        else:
            raise ValueError(kind)
    assert sizes == [archive["tagged_raw_states"], archive["augmented_states"]] == [315, 739]
    assert archive["augmented_edges"] == 739*3
    assert zero_classes == archive["zero_classes"]
    assert {r["word"] for r in zero_classes} == {"", "1131", "2131", "11132", "21232"}
    for item in zero_classes:
        word = item["word"]
        assert native.tag(word) == item["tag"]
        assert native.witness(word) is not None
        assert quotient_read(word, (2, 4, 1), 5) == (0, 0)
        if word:
            assert item["centers_capped_at_two"] == 1 and word[-2:] in {"31", "32"}
    assert {s: {k: r[k] for k in ("eligible", "zeros")} for s, r in suffixes.items()} == archive["suffixes"]
    old = next(r["nonvanishing_suffixes_modulo_5"] for r in r602["results"] if r["quadratic_modulo_5"] == [2, 4, 1])
    for s, record in old.items():
        assert suffixes[s]["readouts"] == record["readouts"]
        assert suffixes[s]["eligible"] == record["eligible_tagged_inlets"]
        assert suffixes[s]["zeros"] == 0
    assert old == archive["r602_five_row_remainders"]

    # Guard against treating every raw zero as a native matching zero.
    rejected = [s["shortest_rejected"] for s in suffixes.values() if s["rejected_zeros"]]
    negative = min(rejected, key=lambda w: (len(w), w))
    assert native.witness(negative) is None and native.tag(negative) not in native.accepting
    assert quotient_read(negative, (2, 4, 1), 5) == (0, 0)
    assert any(x == "3" for x in negative)
    assert native.witness("31") is not None and quotient_read("31", (2, 4, 1), 5) != (0, 0)
    return {"raw_states": sizes[0], "augmented_states": sizes[1], "augmented_edges": 3*sizes[1],
            "zero_classes": zero_classes, "suffixes": suffixes, "tag_rejected_zero": {
                "word": negative, "tag": native.tag(negative), "remainder": (0, 0)},
            "accepted_shape_nonzero": {"word": "31", "tag": native.tag("31"),
                                      "remainder": quotient_read("31", (2, 4, 1), 5)}}


def compare_lifts(native, lines, archives):
    lifts = {}
    for kind, *fields in lines:
        if kind == "lift":
            u, v, size = map(int, fields)
            digit = (u, v)
            groups = {}
            zeroes = defaultdict(list)
            lifts[digit] = {"states": size, "groups": groups, "classes": zeroes}
        elif kind == "group":
            ending, tag, eligible, zeros, word = fields
            groups[ending, int(tag)] = (int(eligible), int(zeros), word)
        elif kind == "zero":
            ending, tag, *coordinates, inlet, tail = fields
            zeroes[ending, int(tag)].append([*map(int, coordinates), int(inlet), tail.replace("-", "")])
        else:
            raise ValueError(kind)
    assert list(lifts) == list(product(range(5), repeat=2))
    suffixes = ("1", "2", "3", "11", "12", "21", "22", "31", "32", "131", "132", "231", "232",
                "1231", "2231", "3231", "1132", "2132", "3132", "31231", "32132")
    by_suffix = dict.fromkeys(suffixes)
    by_suffix = {s: [] for s in by_suffix}
    root_lifts = []
    excluded = []
    validated = 0
    for source in archives:
        digit = tuple(source["digits"])
        data = lifts[digit]
        assert data["states"] == source["raw_side_prefix_states"] == 32455
        assert data["states"]*2 == source["side_edges"]
        groups = data["groups"]
        assert {f"{s}/{tag}" for s, tag in groups} == set(source["groups"])
        positive = {}
        for key, (eligible, zeros, word) in groups.items():
            ending, tag = key
            group = source["groups"][f"{ending}/{tag}"]
            assert (eligible, zeros) == (group["eligible_prefix_classes"], group["zero_prefix_classes"])
            assert data["classes"].get(key, []) == group.get("zero_classes_packed", [])
            assert (word == "-") == (zeros == 0)
            if zeros:
                assert word == group["shortest_witness"]["word"] and word.endswith(ending)
                positive[key] = check_witness(native, word, digit, tag, group["shortest_witness"])
                validated += 1
        count = sum(item[1] for item in groups.values())
        if count == 0:
            excluded.append(digit)
            assert not source["zero_sides"]
            continue
        assert count == 2509
        sides = sorted({s[-1] for s, tag in positive})
        assert sides == source["zero_sides"]
        root_lifts.append({"digits": digit, "polynomial_ascending": source["polynomial_ascending"],
                           "terminal_rows": sides})
        for suffix in suffixes:
            possible = [w for (s, tag), w in positive.items() if s.endswith(suffix)]
            if not possible:
                continue
            shortest = min(possible, key=lambda w: (len(w["word"]), w["word"]))
            by_suffix[suffix].append({"digits": digit, **shortest})
    assert len(excluded) == 14 and len(root_lifts) == 11
    return {"states_per_lift": 32455, "side_edges_per_lift": 64910, "root_lifts": root_lifts,
            "excluded_lifts": excluded, "shortest_by_suffix": by_suffix,
            "addressed_group_shortest_checked": validated, "residual_classes_per_root_lift": 2509,
            "residual_total": 2509*len(root_lifts)}


def compare_summaries(prime, lifts, summary):
    assert lifts["root_lifts"] == summary["root_lifts"]
    assert list(map(list, lifts["excluded_lifts"])) == summary["excluded_lifts"]
    by_suffix = lifts["shortest_by_suffix"]
    for s, original in summary["roots_by_suffix"].items():
        assert [(list(w["digits"]), w["word"], w["tag"]) for w in by_suffix[s]] == [
            (w["digits"], w["shortest_word"], w["tag"]) for w in original]
    suffixes = prime["suffixes"]
    assert {s for s, entry in suffixes.items() if len(s) == 1 and entry["eligible"]} == {"1", "2"}
    assert by_suffix["1"] and by_suffix["2"]
    assert suffixes["3"]["eligible"] == 0
    assert {s for s, entry in suffixes.items() if len(s) == 2 and entry["eligible"] and not entry["zeros"]} == {
        "11", "12", "21", "22"}
    assert not any(by_suffix[s] for s in ("11", "12", "21", "22"))
    for triple, excluded in (("231", "3231"), ("132", "3132")):
        assert by_suffix[triple]
        for prepend in ROWS:
            case = prepend + triple
            assert bool(by_suffix[case]) == (case != excluded)
            assert bool(suffixes[case]["zeros"]) == (case != excluded)
            assert suffixes[case]["eligible"] > 0


def main():
    check_sources()
    native = Native()
    if sys.argv[1:] == ["--tags"]:
        sys.stdout.write(tags_input(native))
        return
    assert len(sys.argv) == 2
    rows = [line.split() for line in Path(sys.argv[1]).read_text().splitlines()]
    lift_start = next(i for i, line in enumerate(rows) if line[0] == "lift")
    archive = read_json(SOURCE / "runs/final/stdout")
    r602 = read_json(ROOT / "sources/r602/runs/final/stdout")
    prime = compare_prime(native, rows[:lift_start], archive["prime"], r602)
    lifts = compare_lifts(native, rows[lift_start:], archive["lifts"])
    compare_summaries(prime, lifts, archive["summary"])
    native_results = {"gates": len(native.gates), "frames": len(native.frames),
                      "addressed_edges": sum(map(len, native.edges)), "subsets": 24,
                      "subset_edges": 72, "tags": len(native.tags), "accepted_tags": sorted(native.accepting)}
    output = {"native": native_results, "prime": prime, "lifts": lifts,
              "primitivity": direct_rational_tie(native), "lift_hypotheses": lift_checks()}
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
