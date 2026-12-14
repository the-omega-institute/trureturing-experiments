"""Independent finite-cut replay in co-moving Pauli coefficients."""
from collections import deque
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

EVIDENCE = Path(__file__).resolve().parents[2]
R571 = EVIDENCE / "sshx-r571-asymptotic-and-closure.d5VYQZ2d"
R570 = EVIDENCE / "sshx-r570-full-retention-and-eight.zm5PxHE6"
R569 = EVIDENCE / "sshx-r569-eight-suffixes-and-formal.V57uJ6Li"
R567 = EVIDENCE / "sshx-r567-prepare-and-endpoint.SmtgFsMZ"
REPLAY = (EVIDENCE / "8453-depth124-closure-root.qOFUI7LW/relocated delivery"
          / "experiments/ch39-omega-research/replay")
GRID = 10**300
REPORT_GRID = 10**60
BLOCK = 8
MIRROR = str.maketrans("12", "21")


class Interval:
    """Integer endpoints on one common grid, with outward rounding."""

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def point(value):
        numerator, denominator = Fraction(value).as_integer_ratio()
        scaled = numerator * GRID
        return Interval(scaled // denominator, -(-scaled // denominator))

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        values = [a*b for a, b in product((self.lo, self.hi), (other.lo, other.hi))]
        return Interval(min(values) // GRID, -(-max(values) // GRID))

    def __truediv__(self, other):
        assert other.lo > 0
        pairs = tuple(product((self.lo, self.hi), (other.lo, other.hi)))
        return Interval(min(a*GRID // b for a, b in pairs),
                        max(-(-a*GRID // b) for a, b in pairs))

    def expand(self, radius):
        return Interval(self.lo - radius, self.hi + radius)

    def absolute_upper(self):
        return max(abs(self.lo), abs(self.hi))

    def report(self):
        scale = GRID // REPORT_GRID
        return [self.lo // scale, -(-self.hi // scale)]


ZERO, ONE, TWO = map(Interval.point, (0, 1, 2))


class Jet:
    """First derivatives with respect to four coefficients and retention."""

    def __init__(self, value, tangent):
        self.value, self.tangent = value, tangent

    @staticmethod
    def constant(value):
        return Jet(value, (ZERO,) * 5)

    def __add__(self, other):
        tangent = tuple(a+b for a, b in zip(self.tangent, other.tangent, strict=True))
        return Jet(self.value + other.value, tangent)

    def __mul__(self, other):
        tangent = tuple(a*other.value + self.value*b
                        for a, b in zip(self.tangent, other.tangent, strict=True))
        return Jet(self.value * other.value, tangent)

    def __truediv__(self, other):
        value = self.value / other.value
        tangent = tuple((a-value*b)/other.value
                        for a, b in zip(self.tangent, other.tangent, strict=True))
        return Jet(value, tangent)


def step(state, row, c, one, two):
    x, a, b, z = state
    if row == "3":
        a, b = a*c, b*c
    else:
        x, z = x*c, z*c
        if row == "1":
            b = b*c
        else:
            a = a*c
    x2 = x*x
    denominator = one + two*x2 + a*a + b*b + z*z
    return (two*x*(one+z)/denominator,
            two*(a+b*z)/denominator,
            two*(b+a*z)/denominator,
            two*(z+x2+a*b)/denominator)


def rooted_ratio(word, eta):
    c = Interval.point(1-(eta[0]+eta[1])/2)
    c_radius = Interval.point((eta[1]-eta[0])/2).hi
    center = tuple(map(Interval.point, ("4/5", "3/5", "3/5", "1")))
    radii = (0,) * 4 + (c_radius,)
    largest_radius = 0
    for start in range(0, len(word), BLOCK):
        block = word[start:start+BLOCK]
        box = [value.expand(radius) for value, radius in zip((*center, c), radii, strict=True)]
        jets = [Jet(value, tuple(ONE if i == j else ZERO for j in range(5)))
                for i, value in enumerate(box)]
        x = jets[:4]
        for row in block:
            center = step(center, row, c, ONE, TWO)
            x = step(x, row, jets[4], Jet.constant(ONE), Jet.constant(TWO))
        # Integrate the block Jacobian along the segment to the exact center.
        errors = [sum(slope.absolute_upper()*radius
                      for slope, radius in zip(jet.tangent, radii, strict=True))
                  for jet in x]
        radii = tuple(-(-error // GRID) for error in errors) + (c_radius,)
        largest_radius = max(largest_radius, *radii[:4])
    assert max(value.hi-value.lo for value in center) < GRID // 10**75
    assert largest_radius < GRID // 10**35
    x, a, b, _ = [value.expand(radius)
                  for value, radius in zip(center, radii[:4], strict=True)]
    return (a+b)/(TWO*x)


def load(path):
    return json.loads(path.read_bytes())


def follow(edges, word, tag=0):
    for row in word:
        tag = edges[tag][int(row)-1]
    return tag


def reachable_pairs(edges):
    pending = deque([(0, 0)])
    reached = set(pending)
    while pending:
        tag, parity = pending.popleft()
        for child in edges[tag]:
            pair = child, 1-parity
            if pair not in reached:
                reached.add(pair)
                pending.append(pair)
    return reached


def cover_and_inputs():
    glue = load(R571 / "eight-cylinder-coupled-gluing/gluing-receipt.json")
    old = load(R569 / "eight-suffix-admitted-profile-dominance/profile-receipt.json")
    old_native = load(R569 / "native-run-root/6b1febee8b34f1b4f043bb51/attempt-1/result.json")["conclusion"]
    predecessor = load(R570 / "eight-cylinders-preterminal-kernel/preterminal-receipt.json")
    predecessor_native = load(R570 / "native-run-root/6b1fef4e1c387d5ab0d5771f/attempt-1/result.json")["conclusion"]
    glue_native = load(R571 / "native-run-root/6b1ff20ba0dff45bc979fe22/attempt-1/result.json")["conclusion"]
    source = load(R567 / "post112-context-dominance/dominance-receipt.json")
    scope = old["inherited_scope"]
    cover = old["cover"]
    assert source["range"] == predecessor["range"] == {
        key: glue[key] for key in ("eta", "terminal_ratio")}
    assert [scope[key] for key in ("eta", "terminal_ratio")] == [glue["eta"], glue["terminal_ratio"]]
    assert source["threshold"] == predecessor["threshold"] == scope["squared_threshold"] == "196/25"
    assert source["prepend_cover"]["last_all_stops_excluded"] == 153
    eight = [head+source["contexts_even"][context]+source["suffix_even"]
             for context, head in source["prepend_cover"]["layers"][-1]["remaining"]]
    assert len(eight) == len(set(eight)) == 8 and all(len(word) == 153 for word in eight)
    assert eight == cover["initial_suffixes_even"] == glue["eight_even_suffixes"]
    assert eight == [row["even"]["ending"] for row in predecessor["cylinders"]]
    assert [word.translate(MIRROR) for word in eight] == glue["eight_odd_suffixes"]
    assert all(word[3:] == eight[0][3:] for word in eight)
    assert scope["seed"] == [2, 1, 1, -2] and scope["root_tag"] == 0
    assert scope["inlet_R_s_squared_t_h"] == ["3/4", "0", "0", "0"]
    assert glue["terminal_accepting_tags"] == scope["accepted_terminal_tags"] == {"even": 4, "odd": 10}
    predecessor_scope = predecessor_native["scope"]
    latest_scope = glue_native["scope"]
    assert predecessor_scope["root_seed"] == scope["seed"] == latest_scope["seed"]
    assert predecessor_scope["rooted_chart_inlet"] == scope["inlet_R_s_squared_t_h"] == latest_scope["inlet_R_s_squared_t_h"]
    assert predecessor_scope["root_tag"] == scope["root_tag"] == latest_scope["root_tag"]
    assert predecessor_scope["accepting_tags"] == scope["accepted_terminal_tags"] == latest_scope["accepted_terminal_tags"]
    assert predecessor_scope["eta_closed"] == scope["eta"] == latest_scope["eta_closed"]
    assert predecessor_scope["terminal_ratio_r_closed"] == scope["terminal_ratio"] == latest_scope["terminal_ratio_closed"]
    assert predecessor_scope["threshold_squared"] == scope["squared_threshold"] == latest_scope["squared_threshold"]
    assert predecessor_scope["minimum_rooted_depth"] == predecessor["minimum_rooted_depth"] == 154
    assert cover["last_depth_excluded"] == 257 and cover["residual_minimum_depth"] == 258
    suffixes = glue["residual_even_suffixes"]
    u, b = "132231", "13223231"
    d = b + u*3
    e7 = b + u*4 + "13" + eight[0][3:]
    assert suffixes == [head + u*3 + d*2 + e7 for head in ("131", "231")]
    assert suffixes == cover["residual_suffixes_even"] == old_native["residual"]["necessary_even_suffixes"]
    latest_residual = glue_native["residual"]
    assert latest_residual["necessary_even_suffixes"] == suffixes
    assert [word.translate(MIRROR) for word in suffixes] == cover["residual_suffixes_odd"] == latest_residual["necessary_odd_suffixes"]
    assert all(len(word) == 257 for word in suffixes)
    assert latest_residual["minimum_depth"] == 261
    assert latest_residual["new_complete_depth_exclusions"] == [258, 259, 260]
    assert latest_residual["rooted_checks_by_depth"] == [6, 18, 54]
    edges = old["native_transition_rows"]
    native = run_path(str(REPLAY / "ch39-folded-pell-native-language.py"))
    assert edges == list(map(list, native["TRANSITIONS"]))
    assert tuple(scope["seed"]) == native["SEED"]
    assert native["SEED_COORDINATES"] == tuple(map(Fraction, ("4/5", "3/5", "3/5", "1")))
    assert native["CENTER_SCORE_STATES"] == set(glue["terminal_accepting_tags"].values())
    pairs = reachable_pairs(edges)
    assert pairs == {(tag, parity) for tag, parity, _ in old["native_root_reachable_tag_parities"]}
    for tag, parity, connector in old["native_root_reachable_tag_parities"]:
        assert follow(edges, connector) == tag and len(connector) % 2 == parity

    # Verify the lineage of each cylinder, the signed decisions and rooted dispositions.
    live = eight
    permanently_excluded = root_checks = 0
    window = tuple(map(Fraction, glue["terminal_ratio"]))
    assert [item["depth"] for item in cover["layers"]] == list(range(153, 258))
    old_grid = int(old["grid"])
    for layer in cover["layers"]:
        depth = layer["depth"]
        assert all(len(word) == depth for word in live)
        records = layer["records"]
        assert [item["word_even"] for item in records] == live
        remaining = []
        for item in records:
            word, bound = item["word_even"], item["bound"]
            assert bound["scaled_gap"][0] <= bound["scaled_gap"][1]
            assert bound["minimum_divisor"] * 10000 > old_grid * 8128
            if bound["scaled_gap"][1] < 0:
                assert "rooted_stop" not in item
                permanently_excluded += 1
                continue
            remaining.append(word)
            stop = item["rooted_stop"]
            required = 10 if depth % 2 else 4
            physical = word.translate(MIRROR) if depth % 2 else word
            tag = follow(edges, physical)
            lo, hi = (Fraction(i, old_grid) for i in stop["ratio_times_grid"])
            assert lo <= hi
            assert (tag, required) == (stop["tag"], stop["required_tag"])
            # A grid interval can be marginally wider than the exact window.
            disjoint = hi < window[0] or lo > window[1]
            assert stop["excluded"] and (disjoint or tag != required)
            root_checks += 1
        assert remaining == layer["remaining_even"]
        live = [row+word for word in remaining for row in "123"]
    assert remaining == suffixes
    assert (permanently_excluded, root_checks) == (cover["permanent_cylinders"], cover["root_tests"])
    assert (permanently_excluded, root_checks) == (386, 192)

    # Check the fixed profile routes against the same graph and exact mirror.
    routes = {}
    for name in ("P6", "P7", "P8", "P9", "P10"):
        profile = old["profiles"][name]
        routes[name] = {}
        for parity, orientation in enumerate(("even", "odd")):
            route = profile["routes"][orientation]
            connector = route["root_connector"]
            cut = route["cut_tag"]
            target = glue["terminal_accepting_tags"][orientation]
            period = profile["even_period"]
            ending = profile["even_ending"]
            if parity:
                period, ending = period.translate(MIRROR), ending.translate(MIRROR)
            assert (period, ending, target) == (route["period"], route["ending"], route["terminal_tag"])
            assert len(period) % 2 == 0 and (len(connector)+len(ending)) % 2 == parity
            assert follow(edges, connector) == cut and (cut, len(connector) % 2) in pairs
            assert follow(edges, period, cut) == cut and follow(edges, ending, cut) == target
            routes[name][orientation] = route
    # Every parity-correct older prefix enters each suffix through a valid tag.
    prefix_tags = {}
    for parity, orientation in enumerate(("even", "odd")):
        target = glue["terminal_accepting_tags"][orientation]
        prefix_tags[orientation] = sorted(tag for tag, p in pairs if p == 1-parity)
        for suffix in suffixes:
            physical = suffix.translate(MIRROR) if parity else suffix
            assert all(follow(edges, physical, tag) == target for tag in prefix_tags[orientation])

    e6 = "13" + eight[0][3:]
    marks = (d*2+e7, d+e7, e7, e6, "")
    blocks = [left[:len(left)-len(right)] for left, right in zip(marks[:-1], marks[1:], strict=True)]
    assert blocks == [d, d, b+u*4, e6]
    cuts = glue["remaining_nested_cut_preimages"]
    assert cuts["remaining_suffix_lengths_at_cuts"] == [len(mark) for mark in marks]
    assert cuts["remaining_suffix_lengths_at_cuts"] == latest_residual["cut_lengths_before_terminal"]
    assert [path["suffix"] for path in cuts["paths"]] == suffixes
    for path in cuts["paths"]:
        assert all(path["suffix"].endswith(mark) for mark in marks)
        assert [part["block"] for part in path["transition_tests"]] == blocks
    return glue, edges, suffixes, routes, len(pairs), prefix_tags, permanently_excluded, root_checks


def main():
    pins = load(Path(__file__).resolve().with_name("input-pins.json"))
    for name, expected in pins.items():
        assert sha256((EVIDENCE / name).read_bytes()).hexdigest() == expected, name
    glue, edges, suffixes, routes, pair_count, prefix_tags, permanent, roots = cover_and_inputs()
    eta = tuple(map(Fraction, glue["eta"]))
    j_lo, j_hi = (Interval.point(v) for v in glue["terminal_ratio"])
    original_grid = glue["grid"]
    records = []
    for added, reported, lower, upper in zip(
            (1, 2, 3), glue["boundary_rooted_stops"],
            ("0.07746788", "0.12241840", "0.020002625"),
            ("0.07746789", "0.12241841", "0.020002626"), strict=True):
        depth = 257+added
        stops = []
        for head in product("123", repeat=added):
            for suffix in suffixes:
                word = "".join(head)+suffix
                physical = word.translate(MIRROR) if depth % 2 else word
                tag = follow(edges, physical)
                assert tag == (10 if depth % 2 else 4)
                ratio = rooted_ratio(physical, eta)
                if ratio.hi < j_lo.lo:
                    gap = j_lo-ratio
                else:
                    assert ratio.lo > j_hi.hi
                    gap = ratio-j_hi
                stops.append({"normalized_word": word, "physical_word": physical,
                              "tag": tag, "ratio": ratio.report(), "separation_from_J_plus": gap.report()})
        assert len(stops) == len({item["physical_word"] for item in stops}) == reported["root_stops"]
        assert depth == reported["depth"]
        smallest = min(stops, key=lambda item: item["separation_from_J_plus"][0])
        assert smallest["normalized_word"] == reported["nearest_word_even_normalized"]
        minimum = smallest["separation_from_J_plus"][0]
        minimum_upper = min(item["separation_from_J_plus"][1] for item in stops)
        original = Fraction(reported["minimum_separation_times_grid"], original_grid)
        assert Fraction(lower) < Fraction(minimum, REPORT_GRID)
        assert Fraction(minimum_upper, REPORT_GRID) < Fraction(upper)
        assert Fraction(lower) < original < Fraction(upper)
        records.append({"depth": depth, "count": len(stops), "minimum_separation_strict_lower": lower,
                        "minimum_separation_strict_upper": upper,
                        "minimum_enclosure": [minimum, minimum_upper], "checks": stops})

    report = {
        "issue": 8453,
        "strength_eta_closed": glue["eta"],
        "terminal_ratio_J_plus_closed": glue["terminal_ratio"],
        "grid": REPORT_GRID,
        "arithmetic_grid": GRID,
        "jacobian_block_size": BLOCK,
        "reachable_tag_parity_pairs": pair_count,
        "compatible_older_prefix_tags_by_total_depth_parity": prefix_tags,
        "validated_profile_routes": routes,
        "r569_cover": {"permanent_comparisons": permanent, "root_checks": roots, "last_depth": 257},
        "boundary": records,
        "necessary_even_suffixes": suffixes,
        "necessary_odd_suffixes": [word.translate(MIRROR) for word in suffixes],
    }
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
