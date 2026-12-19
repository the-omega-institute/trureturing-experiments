"""Replay the paid-clock policies for the folded charged model."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path
from subprocess import run
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
UNIT = 10**12
CAP = 1394
LEVEL = Q(1, 100)
LARGER_ALLOWANCE = Q(809539, 13750809539)
LARGER_TARGET = Q(1242714149, 125000000000)
EDITS = {103: 1338, 104: 1376, 106: 1364, 111: 1344, 118: 1385}
R104_GATES = {
    90: 1343, 91: 1365, 92: 1372, 93: 1377, 94: 1343, 95: 1372,
    96: 1377, 97: 1343, 98: 1377, 99: 1377, 100: 1343, 101: 1377,
    102: 1380, 103: 1323, 104: 1380, 105: 1382, 106: 1335, 107: 1382,
    108: 1337, 109: 1381, 110: 1387, 111: 1345, 112: 1390, 113: 1373,
    114: 1390, 115: 1357, 116: 1389, 117: 1361, 118: 1392, 120: 1373,
    124: 1386, 125: 1376, 127: 1390, 128: 1379, 129: 1385, 131: 1387,
    133: 1390, 134: 1384, 136: 1389, 139: 1390, 142: 1388, 145: 1388,
    148: 1392, 152: 1392,
}


def compile_clock(source, binary):
    run(["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         str(HERE / source), "-o", str(binary)], check=True)


def report_charge(eta, expected_target, bounds, expected_charged, expected_allowance):
    conditional_target = (LEVEL - eta) / (1 - eta)
    assert conditional_target == expected_target
    size, miss = (eta + (1 - eta) * error for error in bounds)
    assert (size, miss) == expected_charged
    assert size < LEVEL and miss < LEVEL
    worst = max(bounds)
    allowance = (LEVEL - worst) / (1 - worst)
    assert allowance == expected_allowance and eta <= allowance
    print(f"effective_conditional_budget={conditional_target}")
    print(f"unconditional_size_upper={size}")
    print(f"unconditional_miss_upper={miss}")
    print(f"allowance_upper_inclusive={allowance}")


def check_budget(private_coin):
    with TemporaryDirectory(prefix="folded-r106-budget-") as temp:
        binary = Path(temp) / "charged-budget"
        compile_clock("folded-singlet-charged-budget.cpp", binary)
        command = [str(binary)]
        if private_coin:
            command.append("--private-terminal")
        result = run(command, check=True, capture_output=True, text=True)

    assert result.stderr == "", result.stderr
    grid, core, tail, outcomes, root, miss = map(int, result.stdout.split())
    if private_coin:
        assert (grid, core, tail, outcomes, root, miss) == (16500, 1303, 0, 16500, 164, 9901118612)
        charged_miss = Q(27389983983, 2750161907800)
    else:
        assert (grid, core, tail, outcomes, root, miss) == (16500, 1304, 5, 32, 164, 9921067383)
        charged_miss = Q(109779372413, 11000647631200)
    assert root == grid * LARGER_TARGET.numerator // LARGER_TARGET.denominator
    bounds = Q(root, grid), Q(miss, UNIT)
    print(f"cap={core + tail} core={core} tail_paid={tail} grid={grid} root={root}")
    print(f"conditional_size_upper={bounds[0]}")
    print(f"conditional_miss_upper={bounds[1]}")
    report_charge(LARGER_ALLOWANCE, LARGER_TARGET, bounds,
                  (Q(412428617, 41252428617), charged_miss),
                  Q(1, 16336))


def check_private_1292():
    with TemporaryDirectory(prefix="folded-private-1292-") as temp:
        binary = Path(temp) / "charged-private-1292"
        compile_clock("folded-singlet-charged-private-1292.cpp", binary)
        result = run([str(binary)], check=True, capture_output=True, text=True)

    assert result.stderr == "", result.stderr
    cap, budget, states, root, miss, transitions = map(int, result.stdout.split())
    assert (cap, budget, states, root, miss) == (1292, 2**30, 11265, 10674833, 9925587022)
    assert transitions == cap * states
    assert root == budget * LARGER_TARGET.numerator // LARGER_TARGET.denominator
    bounds = Q(root, budget), Q(miss, UNIT)
    print(f"cap={cap} core={cap} tail_paid=0 budget_denominator={budget} grid_nodes={states} root={root}")
    print(f"checked_transitions={transitions}")
    print(f"conditional_size_upper={bounds[0]}")
    print(f"conditional_miss_upper={bounds[1]}")
    report_charge(LARGER_ALLOWANCE, LARGER_TARGET, bounds,
                  (Q(1153501481503587, 115350150905331712), Q(54914544221, 5500323815600)),
                  Q(1564631, 26576674775))
    print(f"expected_active_paid_range=[{cap * (1 - LARGER_ALLOWANCE)},{cap}]")


def greedy_tail_words(alpha, atoms, denominator, gap):
    target = min(Q(1), alpha / (1 - gap))
    remaining = denominator * target
    selected = set()
    for weight, word in atoms:
        if weight <= remaining:
            selected.add(word)
            remaining -= weight
    return selected


def check_deterministic_1296():
    tail = 4
    # Lexicographic symbol order is joint-X, joint-Y, nonjoint-X, nonjoint-Y.
    symbol_weights = (16, 16, 9, 9)
    denominator = sum(symbol_weights)**tail
    atoms = [(prod(symbol_weights[s] for s in word), word)
             for word in product(range(4), repeat=tail)]
    atoms.sort(key=lambda atom: (-atom[0], atom[1]))
    minimum = atoms[-1][0]
    assert (len(atoms), minimum, denominator) == (256, 6561, 6250000)
    gap = Q(minimum, denominator)
    # This prefix condition bounds the residual of descending greedy by
    # less than the minimum atom, for every target in [0, 1].
    prefix = 0
    for weight, _ in reversed(atoms):
        assert weight <= prefix + minimum
        prefix += weight
    assert prefix == denominator
    assert greedy_tail_words(Q(0), atoms, denominator, gap) == set()
    assert greedy_tail_words(1 - gap, atoms, denominator, gap) == {word for _, word in atoms}
    assert greedy_tail_words(Q(1), atoms, denominator, gap) == {word for _, word in atoms}
    assert greedy_tail_words(gap * (1 - gap), atoms, denominator, gap) == {(2, 2, 2, 2)}

    with TemporaryDirectory(prefix="folded-deterministic-1296-") as temp:
        binary = Path(temp) / "charged-core"
        compile_clock("folded-singlet-charged-private-1292.cpp", binary)
        result = run([str(binary), "--deterministic-1296"], check=True,
                     capture_output=True, text=True)

    assert result.stderr == "", result.stderr
    core, budget, states, root, miss, transitions = map(int, result.stdout.split())
    assert (core, budget, states, root, miss) == (1292, 2**30, 21505, 10663626, 9930352323)
    assert transitions == core * states
    private_root = int(budget * LARGER_TARGET)
    assert root == int(private_root * (1 - gap))
    bounds = Q(root, budget) / (1 - gap), (1 + gap) * Q(miss, UNIT)
    cap = core + tail
    print(f"cap={cap} core={core} tail_paid={tail} budget_denominator={budget} grid_nodes={states} root={root}")
    print(f"checked_transitions={transitions}")
    print(f"tail_words={len(atoms)} tail_gap={gap} core_miss_upper={Q(miss, UNIT)}")
    print(f"conditional_size_upper={bounds[0]}")
    print(f"conditional_miss_upper={bounds[1]}")
    report_charge(LARGER_ALLOWANCE, LARGER_TARGET, bounds,
                  (Q(225056733540953316799, 22505675963069791207424),
                   Q(687476100663753233, 68754047695000000000)),
                  Q(305276014787, 5185307747963075))
    print(f"expected_active_paid_range=[{cap * (1 - LARGER_ALLOWANCE)},{cap}]")


def check_deterministic_1294():
    with TemporaryDirectory(prefix="folded-record-deterministic-1294-") as temp:
        binary = Path(temp) / "charged-record"
        compile_clock("folded-singlet-charged-record-1294.cpp", binary)
        result = run([str(binary), "9", "0", "1294", "10", "16"],
                     check=True, capture_output=True, text=True)

    assert result.stderr == "", result.stderr
    row = tuple(map(int, result.stdout.splitlines()[-1].split()))
    assert row == (9, 0, 10, 16, 1294, 10665984, 9929320990, 9933257669,
                   10665984, 9929320990, 9933257669)
    cap, root, miss, size = row[4:8]
    bounds = Q(size, UNIT), Q(miss, UNIT)
    print(f"cap={cap} root={root} recorded_outcomes=9")
    print(f"conditional_size_upper={bounds[0]}")
    print(f"conditional_miss_upper={bounds[1]}")
    report_charge(LARGER_ALLOWANCE, LARGER_TARGET, bounds,
                  (Q(109913465559, 11000647631200), Q(10987016209, 1100064763120)),
                  Q(66742331, 990066742331))
    print(f"expected_active_paid_range=[{cap * (1 - LARGER_ALLOWANCE)},{cap}]")


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")

    parser = ArgumentParser(description=__doc__)
    branch = parser.add_mutually_exclusive_group()
    branch.add_argument("--larger-allowance", action="store_true",
                        help="certify the R104 1394-attempt policy")
    branch.add_argument("--larger-allowance-1309", action="store_true",
                        help="certify the R106 deterministic 1309-attempt policy")
    branch.add_argument("--larger-allowance-1303-private", action="store_true",
                        help="certify the 1303-attempt policy with a private terminal draw")
    branch.add_argument("--larger-allowance-1292-private", action="store_true",
                        help="certify the R108 1292-attempt policy with a private terminal draw")
    branch.add_argument("--larger-allowance-1294", action="store_true",
                        help="certify the record-deterministic 1294-attempt policy")
    branch.add_argument("--larger-allowance-1296", action="store_true",
                        help="certify the R109 deterministic 1296-attempt policy")
    branch.add_argument("--larger-allowance-1397", action="store_true",
                        help="replay the original 1397-attempt policy")
    args = parser.parse_args()

    first = run_path(str(HERE / "folded-singlet-first-passage.py"))
    first["check_physical_fixtures"]()
    if args.larger_allowance_1294:
        check_deterministic_1294()
        return
    if args.larger_allowance_1296:
        check_deterministic_1296()
        return
    if args.larger_allowance_1292_private:
        check_private_1292()
        return
    if args.larger_allowance_1309 or args.larger_allowance_1303_private:
        check_budget(args.larger_allowance_1303_private)
        return

    clock = run_path(str(HERE / "folded-singlet-paid-clock.py"))
    generated, _ = first["optimize"](1403, Q(51, 50))
    table = generated[:477]
    assert len(generated) == 1404 and len(table) == 477 and table[0] == 1
    assert all(generated[k] == k + 1 for k in range(len(table), len(generated)))
    digest = sha256((" ".join(map(str, table)) + "\n").encode()).hexdigest()
    assert digest == "913357de8ad5bb4f414c8e7cc13b7729bc87c675c17122565ac84839e28172e1"
    print(f"PASS regenerated threshold table SHA256 {digest} and checked no-crossing suffix", flush=True)

    null = clock["vertices"]((Q(0), Q(4, 25)), (Q(0), Q(1, 2)))
    signal = clock["coupled_signal_vertices"](first["score_law"])
    assert null == [(0, 0, 1000), (0, 160, 840), (80, 80, 840)]
    assert signal == [(70, 30, 900), (100, 0, 900), (120, 40, 840), (160, 0, 840)]
    base = clock["OVERRIDES_1394"]
    assert {k: base[k] for k in EDITS} == {103: 1298, 104: 1384, 106: 1372, 111: 1340, 118: 1386}
    gates = base | EDITS
    if args.larger_allowance or args.larger_allowance_1397:
        eta = LARGER_ALLOWANCE
        expected_target = LARGER_TARGET
        assert len(gates) == 19 and 128 not in gates and table[128] == 79
        table[128] = 80
        if args.larger_allowance:
            cap, gates = CAP, R104_GATES
            assert len(gates) == 44 and gates[128] == 1379
            expected = (9924286677, 9940761977)
            expected_charged = Q(109814784647, 11000647631200), Q(109996012947, 11000647631200)
            expected_allowance = Q(59238023, 990059238023)
        else:
            cap = 1397
            gates = {k: paid + 4 for k, paid in gates.items()}
            gates[128] = 1360
            expected = (9935839249, 9929669546)
            expected_charged = Q(109941862939, 11000647631200), Q(54936998103, 5500323815600)
            expected_allowance = Q(21386917, 330021386917)
        digest = sha256((" ".join(map(str, table)) + "\n").encode()).hexdigest()
        assert digest == "102f41bdbe866d9feb8cd48a778b040f3a37109d9827666156bf18d6ea33247f"
        print(f"paid_clock_cap={cap} table_sha256={digest}")
        print("paid_clock_activations=" + " ".join(f"{k}@{t}" for k, t in sorted(gates.items())))
    else:
        cap, eta = CAP, Q(3058803, UNIT)
        expected = (9996588590, 9995031251)
        expected_target = Q(9996941197, 999996941197)
        expected_charged = Q(999961681540483114223, 10**23), Q(9998059481168424347447, 10**24)
        expected_allowance = Q(341141, 99000341141)

    with TemporaryDirectory(prefix="folded-r97-clock-") as temp:
        binary = Path(temp) / "paid-clock"
        compile_clock("folded-singlet-paid-clock.cpp", binary)
        clock["check_clock"](binary, null, signal)
        clock["check_activation_traces"](cap, table, gates)
        allowance = clock["check_policy"](binary, cap, table, gates, null, signal, expected)

    assert allowance == expected_allowance
    bounds = tuple(Q(error, UNIT) for error in expected)
    report_charge(eta, expected_target, bounds, expected_charged, expected_allowance)


if __name__ == "__main__":
    main()
