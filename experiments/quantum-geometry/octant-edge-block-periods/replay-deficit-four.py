"""Exact interval replay for a mixed square-root-two block cycle at deficit four."""

import argparse
from collections import Counter
from dataclasses import dataclass
import json
from pathlib import Path

Scalar = tuple[int, int]
ZERO = (0, 0)
ONE = (1, 0)
T = (3, -2)


def add(left: Scalar, right: Scalar) -> Scalar:
    return left[0] + right[0], left[1] + right[1]


def subtract(left: Scalar, right: Scalar) -> Scalar:
    return left[0] - right[0], left[1] - right[1]


def multiply(left: Scalar, right: Scalar) -> Scalar:
    a, b = left
    c, d = right
    return a * c + 2 * b * d, a * d + b * c


def sign(value: Scalar) -> int:
    a, b = value
    if a >= 0 and b >= 0:
        return int(a != 0 or b != 0)
    if a <= 0 and b <= 0:
        return -1
    square_difference = a * a - 2 * b * b
    return 1 if (a > 0) == (square_difference > 0) else -1


def power(value: Scalar, exponent: int) -> Scalar:
    result = ONE
    for _ in range(exponent):
        result = multiply(result, value)
    return result


@dataclass
class Trace:
    runs: int
    max_exponent: int

    def __post_init__(self) -> None:
        self.powers = [ONE]
        for _ in range(self.runs * self.max_exponent):
            self.powers.append(multiply(self.powers[-1], T))
        self.scale = 2 ** (self.runs // 2)
        self.target = self.powers[2]

    def endpoint_sign(self, exponents: tuple[int, ...], *, upper: bool) -> int:
        # Variables in a tail are positive. The lower corner evaluates them at zero.
        if upper:
            exponents = tuple(abs(exponent) for exponent in exponents)
        else:
            exponents = tuple(max(0, exponent) for exponent in exponents)

        a, b, c, d = ONE, ZERO, ZERO, ONE
        for index, exponent in enumerate(exponents):
            parameter = self.powers[exponent] if exponent else ZERO
            if index % 2 == 0:
                b, d = multiply(b, parameter), multiply(d, parameter)
            else:
                first_sum, second_sum = add(a, b), add(c, d)
                first_difference = multiply(parameter, subtract(a, b))
                second_difference = multiply(parameter, subtract(c, d))
                a, b = add(first_sum, first_difference), subtract(first_sum, first_difference)
                c, d = add(second_sum, second_difference), subtract(second_sum, second_difference)

        determinant_over_target = self.powers[sum(exponents) - 2] if all(exponents) else ZERO
        expected = add(self.target, determinant_over_target)
        scaled_expected = (self.scale * expected[0], self.scale * expected[1])
        return sign(subtract(add(a, d), scaled_expected))


def review(runs: int, shard: int, max_exponent: int) -> dict:
    trace = Trace(runs, max_exponent)
    # The first run is a singleton after cyclic rotation and optional exchange
    # of letters. The sixteen masks partition the next four runs by length one.
    prefix = tuple(1 if shard & (1 << index) else -2 for index in range(4))
    initial = (1, *prefix, *([-1] * (runs - 5)))
    lower = trace.endpoint_sign(initial, upper=False)
    upper = trace.endpoint_sign(initial, upper=True)
    stack = [(initial, lower, upper)]
    totals = Counter()
    unresolved = []

    while stack:
        case, lower, upper = stack.pop()
        totals["boxes"] += 1
        assert lower <= upper, (case, lower, upper)
        if lower > 0 or upper < 0:
            totals["excluded"] += 1
            continue

        tails = [exponent for exponent in case if exponent < 0]
        if not tails:
            assert lower == upper == 0, (case, lower, upper)
            unresolved.append({"lengths": case, "kind": "exact equality"})
            continue
        if lower == 0:
            totals["excluded_at_zero_boundary"] += 1
            continue

        split = max(tails)
        if -split == max_exponent:
            unresolved.append({"lengths": case, "kind": "subdivision limit"})
            continue
        index = case.index(split)
        fixed = (*case[:index], -split, *case[index + 1 :])
        remaining = (*case[:index], split - 1, *case[index + 1 :])
        stack.append((remaining, lower, trace.endpoint_sign(remaining, upper=True)))
        stack.append((fixed, trace.endpoint_sign(fixed, upper=False), upper))

    leaves = totals["excluded"] + totals["excluded_at_zero_boundary"] + len(unresolved)
    assert totals["boxes"] == 2 * leaves - 1
    return {"runs": runs, "shard": shard, "max_exponent": max_exponent, **totals, "unresolved": unresolved}


def verify_receipts(receipts: Path) -> None:
    expected_counts = {12: (570184, 285065, 35), 14: (23410, 11713, 0)}
    missing = {(runs, shard) for runs in expected_counts for shard in range(16)}
    totals = {runs: Counter() for runs in expected_counts}
    with receipts.open() as stream:
        for line in stream:
            row = json.loads(line)
            key = row["runs"], row["shard"]
            if key not in missing:
                raise ValueError(f"duplicate or unexpected shard {key}")
            if row["max_exponent"] != 16 or row["unresolved"]:
                raise ValueError(f"shard {key} did not close at the specified limit")
            boxes = row["boxes"]
            excluded = row.get("excluded", 0)
            boundary = row.get("excluded_at_zero_boundary", 0)
            if min(excluded, boundary) < 0 or boxes != 2 * (excluded + boundary) - 1 or boxes < 1:
                raise ValueError(f"inconsistent traversal counts for shard {key}")
            totals[key[0]].update(boxes=boxes, excluded=excluded, boundary=boundary)
            missing.remove(key)
    if missing:
        raise ValueError(f"missing shards {sorted(missing)}")
    for runs, expected in expected_counts.items():
        counts = totals[runs]
        actual = counts["boxes"], counts["excluded"], counts["boundary"]
        if actual != expected:
            raise ValueError(f"{runs} runs produced counts {actual}, expected {expected}")
        print(f"{runs} runs: {actual[0]} boxes, {actual[1]} strict exclusions, {actual[2]} boundary exclusions")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run", help="replay one shard")
    run.add_argument("runs", type=int, choices=(12, 14))
    run.add_argument("shard", type=int, choices=range(16))
    run.add_argument("--max-exponent", type=int, default=16)
    verify = commands.add_parser("verify", help="check a combined JSON Lines receipt")
    verify.add_argument("receipts", type=Path)
    args = parser.parse_args()
    if args.command == "verify":
        verify_receipts(args.receipts)
        return
    if args.max_exponent < 2:
        parser.error("--max-exponent must be at least two")

    # With no singletons the simple entrywise bound would be below the target.
    t_squared = power(T, 2)
    q = args.runs // 2
    upper_without_singletons = power(add(ONE, t_squared), args.runs)
    scaled_target = (2**q * t_squared[0], 2**q * t_squared[1])
    assert sign(subtract(upper_without_singletons, scaled_target)) < 0

    result = review(args.runs, args.shard, args.max_exponent)
    print(json.dumps(result, sort_keys=True))
    if result["unresolved"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
