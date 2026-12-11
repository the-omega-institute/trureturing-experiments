"""Replay the 1394-attempt policy for the folded R97 charged model."""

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
    with TemporaryDirectory(prefix="folded-r97-clock-") as temp:
        binary = Path(temp) / "paid-clock"
        command = ["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                   str(HERE / "folded-singlet-paid-clock.cpp"), "-o", str(binary)]
        run(command, check=True)
        clock["check_clock"](binary, null, signal)
        clock["check_activation_traces"](CAP, table, gates)
        allowance = clock["check_policy"](binary, CAP, table, gates, null, signal,
                                          (9996588590, 9995031251))

    level, eta = Q(1, 100), Q(3058803, UNIT)
    conditional_target = (level - eta) / (1 - eta)
    assert conditional_target == Q(9996941197, 999996941197)
    bounds = (Q(9996588590, UNIT), Q(9995031251, UNIT))
    size, miss = (eta + (1 - eta) * error for error in bounds)
    assert size == Q(999961681540483114223, 10**23)
    assert miss == Q(9998059481168424347447, 10**24)
    assert size < level and miss < level
    assert allowance == Q(341141, 99000341141) and eta < allowance
    print(f"effective_conditional_budget={conditional_target}")
    print(f"unconditional_size_upper={size}")
    print(f"unconditional_miss_upper={miss}")
    print(f"allowance_upper_inclusive={allowance}")


if __name__ == "__main__":
    main()
