"""Check a folded cap-1293 experiment under the registered three-release mask."""

import argparse
import ast
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from hashlib import sha1, sha256
from itertools import accumulate, product
import json
from math import gcd, prod
from pathlib import Path

PACKAGE = Path(__file__).resolve().parent
REPOSITORY = PACKAGE.parents[3]
EXPERIMENT = "experiments/quantum-geometry/"
REPLAY = EXPERIMENT + "replay/"
R262_EXACT = "baselines/r262-exact.json"
HEAD = "5f2b61acd71badb8f7e15eb39b89ae83e1bb4c8c"
MERGE = "ddf00182ce718611afbaed7cd08c7917bd2278df"
FOLD_MERGE = "13d805964918b1f6573da3dc940d7c330d7c6699"
MODEL_MERGE = "c5342997335397e690865a3ae142f3cf61ca51cb"
GRID_MERGE = "344f94a33c7eef44224e174c30585993ce575b07"
SINGLE = "folded-singlet-cap1293-single-cylinder"
MULTIPLE = "folded-singlet-cap1293-multiple-cylinders"
PARENTS = "folded-singlet-cap1293-prefix-free-parents"
MODEL = "folded-singlet-charged-nine-symbol-tolerance.py"
CHAPTER = "folded-singlet-herald-transport.md"
GRID = "folded-singlet-cap1293-seven-feasible.bin.gz"
DISPATCH = "dispatch-risk.tsv"
SUPPORT = "repair-support.tsv"
SINGLE_JSON = "single-cylinder.json"
MULTIPLE_JSON = "folded-multiple-cylinders.json"
PARENTS_JSON = "folded-prefix-free-parents.json"
R262_PINS = {
    R262_EXACT: "8cb158f1e8d391b0680f9b53246386108ab4b4b35243f2d2d3831f7ddb8950a9",
}
LANDED_PINS = {
    MULTIPLE + ".md": "30eff5d2b97fcb7793e45bc198c1c7ec6df7e661facb3f40c89192d87eb5d34d",
    MULTIPLE + ".py": "ed8b8b598e822d096211db017b4e32555b94588dd618f33427448c788b2d247c",
    PARENTS + ".md": "e4ce86577760beed1166a6a2852d6372173d19ab3d3c56eae5255c1a42719196",
    PARENTS + ".py": "6ae02bda8ecf95d14582c5aacbbd8e5b941c7b8e91a184340513444da3e633f7",
    SINGLE + ".py": "8e07305e4537ddc51d80e26a19e46cadb9649eb7916008d90cb3468c1b973b44",
}
OUTPUT_PINS = {
    SINGLE_JSON: "431b68934b3dbb6a3a3d7092a8b93eca15118f87871af3d66bcfb1488939a684",
    MULTIPLE_JSON: "0d89f971a11da7f64b88b22a088ec0105c9c65744e5b696960c5a98a4829aea4",
    PARENTS_JSON: "01255da5ea1c3b413ceab75a321da0ce73127fcb85b846e033ede389fa52eaa5",
}

CAP = 1293
ANCHOR_DEPTH = 2
SUFFIX = CAP - ANCHOR_DEPTH
TARGET = Q(1, 100)
LATTICE = 10**12
SYMBOLS = "012345678"
RELEASED = ("51", "72", "83")
TOLERANCE = Q(1, 6_000_000)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return sha256(data).hexdigest()


def pinned(data, expected, name):
    require(digest(data) == expected, f"SHA-256 mismatch for {name}")
    return data


def assignments(source):
    return {
        node.targets[0].id: node.value
        for node in ast.parse(source).body
        if isinstance(node, ast.Assign) and len(node.targets) == 1
        and isinstance(node.targets[0], ast.Name)
    }


def strict_json(data):
    def object_from_pairs(pairs):
        result = dict(pairs)
        require(len(result) == len(pairs), "Duplicate JSON key")
        return result

    def reject_constant(value):
        raise ValueError(f"Invalid JSON constant {value}")

    return json.loads(data, object_pairs_hook=object_from_pairs, parse_constant=reject_constant)


@dataclass(frozen=True)
class Model:
    denominator: int
    null: tuple
    signal: tuple
    outer: tuple
    charge: Q
    c: Q
    f: Q
    delta: Q
    second_anchor_signal: Q

    @property
    def w(self):
        return self.c / self.f

    @property
    def pooled_signal_ratio(self):
        return (self.f + self.second_anchor_signal) / self.f

    @property
    def peak(self):
        return Q(self.null[0][7], self.denominator)


def load_sources(capture_dir):
    """Check accepted repository bytes, generated captures, and the exact comparison fixture."""
    captures = {
        CHAPTER: REPOSITORY / EXPERIMENT / CHAPTER,
        MODEL: REPOSITORY / REPLAY / MODEL,
        GRID: REPOSITORY / REPLAY / GRID,
        **{name: capture_dir / name for name in (DISPATCH, SUPPORT, *OUTPUT_PINS)},
    }
    accepted = {name: REPOSITORY / REPLAY / name for name in LANDED_PINS}
    landed = {name: pinned(accepted[name].read_bytes(), expected, name)
              for name, expected in LANDED_PINS.items()}

    # The checkers' literal input manifests come from the accepted source bytes.
    fold_input_pins = ast.literal_eval(assignments(landed[SINGLE + ".py"])["INPUTS"])
    capture_names = {"chapter": CHAPTER, "checker": MODEL, "r137_dispatch": DISPATCH,
                     "r217_capture": SUPPORT, "r3297_grid": GRID}
    require(fold_input_pins.keys() == capture_names.keys(), "Unexpected #3435 input manifest")
    runtime = {name: fold_input_pins[key] for key, name in capture_names.items()}
    accepted_input_pins = ast.literal_eval(assignments(landed[MULTIPLE + ".py"])["PINS"])
    require(accepted_input_pins == {name: (runtime | OUTPUT_PINS)[name]
                                    for name in (SINGLE_JSON, MODEL, DISPATCH)},
            "#3435 and #3447 input manifests disagree")
    for name, doc in ((SINGLE_JSON, PARENTS), (MULTIPLE_JSON, MULTIPLE), (PARENTS_JSON, PARENTS)):
        require(OUTPUT_PINS[name].encode() in landed[doc + ".md"], f"Missing published digest for {name}")

    capture_data = {name: pinned(captures[name].read_bytes(), expected, name)
                    for name, expected in (runtime | OUTPUT_PINS).items()}
    provenance = strict_json((PACKAGE / "SOURCES.json").read_bytes())
    require(provenance["local_source_sha"] == MERGE and provenance["merge_parents"][1] == HEAD,
            "#3447 provenance differs")
    entries = {entry["accepted_path"]: entry for entry in provenance["git_files"]}
    git_paths = ({REPLAY + name: (accepted[name], data) for name, data in landed.items()}
                 | {REPLAY + name: (captures[name], capture_data[name]) for name in (MODEL, GRID)}
                 | {EXPERIMENT + CHAPTER: (captures[CHAPTER], capture_data[CHAPTER])})
    require(entries.keys() == git_paths.keys() and len(entries) == len(provenance["git_files"]),
            "Accepted Git path manifest differs")
    for path, (repository_file, data) in git_paths.items():
        entry = entries[path]
        blob = sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        require((entry["accepted_path"], entry["sha256"], entry["git_blob"])
                == (repository_file.relative_to(REPOSITORY).as_posix(), digest(data), blob),
                f"Git blob manifest differs for {path}")

    fold, multiple, parent = (strict_json(capture_data[name]) for name in OUTPUT_PINS)
    require(fold["input_sha256"] == fold_input_pins, "#3435 output input manifest differs")
    for output in (multiple, parent):
        require(output["input_sha256"] == accepted_input_pins, "#3447 output input manifest differs")
        require((output["coefficients"], output["delta"]) == (fold["coefficients"], fold["delta"]),
                "#3447 fold constants differ")

    exact = strict_json(pinned((PACKAGE / R262_EXACT).read_bytes(), R262_PINS[R262_EXACT], R262_EXACT))
    require(exact["source"]["accepted_3447_head"] == HEAD
            and exact["source"]["accepted_3447_merge"] == MERGE,
            "R262 exact artifact or #3447 provenance differs")

    values = assignments(capture_data[MODEL])
    den = ast.literal_eval(values["den"])
    null, signal = (ast.literal_eval(values[key]) for key in ("nulls", "signal_attained"))
    outer = signal + ast.literal_eval(values["signal_outer"].right)
    charge = Q(*(ast.literal_eval(arg) for arg in values["a"].args))
    c, f = map(Q, fold["coefficients"])
    # The accepted fold attains the first two signal records using S0.
    signal_root = signal[0]
    first_anchor_signal = Q(signal_root[7] * signal_root[2], den**2)
    second_anchor_signal = Q(signal_root[8] * signal_root[3], den**2)
    require((first_anchor_signal, second_anchor_signal) == (f, Q(27, 2500)),
            "Accepted anchor signal weights differ")
    model = Model(den, null, signal, outer, charge, c, f, Q(fold["delta"]), second_anchor_signal)
    require(all(len(row) == len(SYMBOLS) and min(row) >= 0 and sum(row) == den
                for row in null + outer), "Invalid registered row")
    require(all(row[7] == row[8] == model.peak * den for row in null + outer),
            "Reverse cylinder digits lack common mass")
    clock = exact["clock_and_fold"]
    require((clock["paid_cap"], clock["suffix_horizon"]) == (CAP, SUFFIX)
            and tuple(Q(clock[key]) for key in ("c", "f", "w", "delta", "pre_active_charge",
                                              "good_port_cap", "retained_floor_tolerance"))
            == (c, f, model.w, model.delta, charge, (TARGET - charge) / (1 - charge), TOLERANCE),
            "R262 clock or fold differs from the accepted inputs")
    pins = {
        "accepted_3447_head": HEAD, "accepted_3447_merge": MERGE, "fold_3435_merge": FOLD_MERGE,
        "model_3383_merge": MODEL_MERGE, "grid_3297_merge": GRID_MERGE,
        "accepted_git_file_sha256": LANDED_PINS, "accepted_input_sha256": runtime,
        "accepted_replay_sha256": OUTPUT_PINS, "r262_sha256": R262_PINS,
    }
    return model, pins, accepted | captures, exact, parent


def keys(obj, expected, label):
    require(isinstance(obj, dict) and obj.keys() == set(expected), f"Invalid fields for {label}")


def integer(value, lower, upper, label):
    require(type(value) is int and lower <= value <= upper, f"{label} must be an integer in [{lower}, {upper}]")
    return value


def prefix_free(words, alphabet, label):
    require(isinstance(words, list), f"{label} must be a list")
    require(all(isinstance(word, str) and len(word) <= SUFFIX and set(word) <= set(alphabet)
                for word in words), f"Invalid suffix word in {label}")
    ordered = sorted(words)
    require(not any(right.startswith(left) for left, right in zip(ordered, ordered[1:])),
            f"{label} must be distinct and prefix-free")
    return ordered


def row_tree(leaves, bank, den, extreme=max):
    """Back up conditional leaf values through the sparse occupied trie."""
    values = dict(leaves)
    ancestors = {word[:depth] for word in values for depth in range(len(word))}
    for word in sorted(ancestors, key=len, reverse=True):
        children = [values.get(word + symbol, 0) for symbol in SYMBOLS]
        values[word] = extreme(sum(weight * child for weight, child in zip(row, children))
                               for row in bank) / den
    return values.get("", Q(0))


def parent_bounds(parents, model):
    require(isinstance(parents, list), "parents must be a list")
    for parent in parents:
        keys(parent, ("word", "extra_records", "cap"), "parent")
    prefix_free([parent["word"] for parent in parents], SYMBOLS, "forward parents")
    bounded = []
    for parent in parents:
        word = parent["word"]
        depth = integer(parent["extra_records"], 0, SUFFIX - len(word), "extra_records")
        cap = integer(parent["cap"], 0, len(SYMBOLS)**depth, "cap")
        bounded.append((word, depth, cap))
    upper = []
    for bank in (model.null, model.outer):
        peak = Q(max(map(max, bank)), model.denominator)
        leaves = {word: min(Q(1), cap * peak**depth) for word, depth, cap in bounded}
        upper.append(row_tree(leaves, bank, model.denominator))
    return tuple(upper)


@cache
def r261_capacities(model):
    """Exact signal maxima for the registered pooled mixed-depth profile."""
    signal = model.signal
    den = model.denominator
    alphabet = "125678"
    first, optional = signal[1], signal[2]
    require(all(row[1] <= first[1] and row[3] <= first[3] for row in model.outer)
            and all(row[int(j)] <= optional[int(j)] for row in model.outer for j in alphabet),
            "The registered profile no longer has jointly attainable column bounds")
    ranked_symbols = sorted(alphabet, key=lambda symbol: (-optional[int(symbol)], symbol))
    slots = []
    for parent, extra in (("3776", 2), ("3777", 3)):
        for digits in product(alphabet, repeat=extra - 1):
            local_cap = 1 if digits[0] == "7" else 2
            for symbol in ranked_symbols[:local_cap]:
                word = parent + "".join(digits) + symbol
                mass = Q(first[3], den) * model.peak**2 * prod(Q(optional[int(j)], den) for j in word[3:])
                slots.append((mass, word))
    ranked = sorted(slots, key=lambda slot: (-slot[0], slot[1]))
    complete = Q(first[1], den) * model.peak**2 * Q(first[3], den)
    return tuple(accumulate((mass for mass, _ in ranked), initial=complete)), ("1773", *(word for _, word in ranked))


def forward_bounds(spec, model):
    require(isinstance(spec, dict), "forward must be an object")
    kind = spec.get("kind")
    if kind == "cylinders":
        keys(spec, ("kind", "words"), "forward cylinders")
        words = prefix_free(spec["words"], SYMBOLS, "forward cylinders")
        leaves = dict.fromkeys(words, Q(1))
        return tuple(row_tree(leaves, bank, model.denominator) for bank in (model.null, model.outer))
    if kind == "parent_caps":
        keys(spec, ("kind", "parents"), "forward parent caps")
        return parent_bounds(spec["parents"], model)
    require(kind == "r261_pooled", "Unknown forward kind")
    keys(spec, ("kind", "optional_cap"), "R261 forward profile")
    capacities, _ = r261_capacities(model)
    cap = integer(spec["optional_cap"], 0, len(capacities) - 1, "optional_cap")
    return None, capacities[cap]


def score_upper(bank, den, horizon, miss):
    """Upper numerators indexed by threshold from -horizon through +horizon."""
    left, right = (0, LATTICE) if miss else (LATTICE, 0)
    moves = sorted({(row[0], den - row[0] - row[1], row[1]) for row in bank})
    factor = gcd(den, *(value for move in moves for value in move))
    moves = [tuple(value // factor for value in move) for move in moves]
    den //= factor
    cells = [left]
    for _ in range(horizon):
        padded = [left, left, *cells, right, right]
        cells = [(max(p * down + z * stay + n * up for p, z, n in moves) + den - 1) // den
                 for down, stay, up in zip(padded, padded[1:], padded[2:])]
    # The last entry represents the constant reject rule, also when horizon is zero.
    return (*cells, right)


@cache
def proxy_bounds(model, horizon):
    sizes = score_upper(model.null, model.denominator, horizon, miss=False)
    misses = score_upper(model.outer, model.denominator, horizon, miss=True)
    w = model.w
    best = min(range(len(sizes)), key=lambda i: w.numerator * sizes[i] + w.denominator * misses[i])
    size, miss = Q(sizes[best], LATTICE), Q(misses[best], LATTICE)
    cost = w * size + miss
    return {
        "accept_at_score_at_least": best - horizon, "paid_records": horizon,
        "size_upper": size, "miss_upper": miss, "weighted_cost_upper": cost,
        "reverse_credit_multiplier": 1 + model.pooled_signal_ratio * (w - cost),
    }


def charged_floor(model, weighted_loss):
    return TARGET + (1 - model.charge) * (model.delta - weighted_loss)


def check_case(case, model):
    require(isinstance(case, dict) and {"forward", "reverse"} <= case.keys()
            and case.keys() <= {"forward", "reverse", "proxy_paid_records"}, "Invalid case fields")
    null_upper, signal_upper = forward_bounds(case["forward"], model)
    reverse = prefix_free(case["reverse"], "78", "required reverse cylinders")
    require(all(reverse), "Required reverse cylinders must be nonempty words")
    longest = max(map(len, reverse), default=0)
    available = SUFFIX - longest
    horizon = integer(case.get("proxy_paid_records", available), 0, available, "proxy_paid_records")
    eta = sum((model.peak**len(word) for word in reverse), Q(0))
    proxy = proxy_bounds(model, horizon) if eta else None
    credit = proxy["reverse_credit_multiplier"] * eta if proxy else Q(0)
    signal_loss = model.f * (signal_upper - credit)
    null_loss = model.c * null_upper if null_upper is not None else None
    loss = signal_loss if null_loss is None else min(null_loss, signal_loss)
    floor = charged_floor(model, loss)
    return {
        "forward_null_mass_upper": null_upper, "forward_signal_mass_upper": signal_upper,
        "required_reverse_mass": eta, "maximum_reverse_depth": longest, "proxy": proxy,
        "charged_attempts_through_proxy_at_deepest_cylinder": ANCHOR_DEPTH + longest + horizon if proxy else None,
        "null_fold_weighted_loss_upper": null_loss, "signal_fold_weighted_loss_upper": signal_loss,
        "charged_size_cap": TARGET, "good_port_size_cap": (TARGET - model.charge) / (1 - model.charge),
        "charged_miss_floor_given_size_cap": floor, "strictly_excluded": floor > TARGET,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path, help="JSON object mapping case names to specifications")
    parser.add_argument("--capture-dir", type=Path, required=True, help="outputs from the accepted baseline replay")
    args = parser.parse_args()
    try:
        model, pins, _, _, _ = load_sources(args.capture_dir)
        cases = strict_json(args.cases.read_bytes())
        require(isinstance(cases, dict) and cases and all(cases), "Provide a nonempty named case mapping")
        result = {
            "source_pins": pins,
            "paid_cap": CAP, "suffix_horizon": SUFFIX, "release_mask": RELEASED,
            "retained_floor_tolerance": TOLERANCE, "pre_active_charge": model.charge,
            "anchor_signal_weights": {"72": model.f, "83": model.second_anchor_signal},
            "pooled_signal_ratio": model.pooled_signal_ratio,
            "cases": {name: check_case(case, model) for name, case in cases.items()},
        }
    except (OSError, ValueError) as error:
        parser.exit(2, f"checker: {error}\n")
    print(json.dumps(result, default=str, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
