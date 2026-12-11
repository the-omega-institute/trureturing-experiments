"""Replay the deterministic paid-clock policies for the folded charged model."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from subprocess import run
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
UNIT = 10**12
CAP = 1394
EDITS = {103: 1338, 104: 1376, 106: 1364, 111: 1344, 118: 1385}


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--larger-allowance", action="store_true",
                        help="certify the 1397-attempt policy")
    larger_allowance = parser.parse_args().larger_allowance

    clock = run_path(str(HERE / "folded-singlet-paid-clock.py"))
    first = run_path(str(HERE / "folded-singlet-first-passage.py"))
    first["check_physical_fixtures"]()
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
    level = Q(1, 100)
    if larger_allowance:
        cap, eta = 1397, Q(809539, 13750809539)
        expected = (9935839249, 9929669546)
        expected_target = Q(1242714149, 125000000000)
        expected_charged = Q(109941862939, 11000647631200), Q(54936998103, 5500323815600)
        expected_allowance = Q(21386917, 330021386917)
        assert len(gates) == 19 and 128 not in gates and table[128] == 79
        gates = {k: paid + 4 for k, paid in gates.items()}
        table[128] = 80
        gates[128] = 1360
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
        command = ["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                   str(HERE / "folded-singlet-paid-clock.cpp"), "-o", str(binary)]
        run(command, check=True)
        clock["check_clock"](binary, null, signal)
        clock["check_activation_traces"](cap, table, gates)
        allowance = clock["check_policy"](binary, cap, table, gates, null, signal, expected)

    conditional_target = (level - eta) / (1 - eta)
    assert conditional_target == expected_target
    bounds = tuple(Q(error, UNIT) for error in expected)
    size, miss = (eta + (1 - eta) * error for error in bounds)
    assert (size, miss) == expected_charged
    assert size < level and miss < level
    assert allowance == expected_allowance and eta <= allowance
    print(f"effective_conditional_budget={conditional_target}")
    print(f"unconditional_size_upper={size}")
    print(f"unconditional_miss_upper={miss}")
    print(f"allowance_upper_inclusive={allowance}")


if __name__ == "__main__":
    main()
