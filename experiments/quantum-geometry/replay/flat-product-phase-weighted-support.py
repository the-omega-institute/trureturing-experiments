"""Replay the fixed-fixture weighted support bounds at 49.224 ppm."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
RADIUS = F(6153, 125000000)
TARGET = F(1, 20)
A, B = F(14, 125), F(6, 125)
HORIZON = 279
GRID = 10**12


def check_comparison_rows(physical, reference):
    """Rebuild both admissible laws and check chi-square on the raw cells."""
    physical["check_fixtures_and_bases"]()
    bases = [physical["basis"](i) for i in range(5)]
    settings = physical["EDGE_SETTINGS"]
    equal_shares = (F(1, 2), F(1, 2))
    channels = {
        radius: [physical["transition"](physical["sign_swap"](radius, i, equal_shares))
                 for i in range(5)]
        for radius in (RADIUS, reference)
    }
    delta = reference - RADIUS
    by_live_count = {
        k: delta**2 / k * (1 / (A - RADIUS / k) + 1 / (B + RADIUS / k))
        for k in (1, 2)
    }
    by_live_count[0] = F(0)
    assert 0 < by_live_count[2] < by_live_count[1]

    counts = Counter()
    for fixture in physical["FIXTURES"]:
        density = physical["density"](fixture)
        x, y, c, z = fixture
        marks = dict(zip(physical["REGISTRY"], (x, y, x*c, y*c, c, z)))
        for i, j in physical["RAW_PORTS"]:
            live = {edge for edge, setting in settings.items() if setting == (i, j)}
            k = len(live)
            labels = tuple(product(bases[i], bases[j]))
            nominal = tuple(physical["born"](density, a[0], b[0]) for a, b in labels)
            signs = tuple(-u*v*marks[a, b] if (a, b) in live else 0
                          for (_, a, u), (_, b, v) in labels)
            assert signs.count(0) == 25 - 4*k
            assert signs.count(-1) == signs.count(1) == 2*k
            assert nominal == tuple(F(5 + 2*sign, 125) for sign in signs)

            rows = []
            for radius, table in channels.items():
                row = physical["apply"](nominal, table[i])
                shift = radius / (2*k) if k else 0
                assert row == tuple(p - shift*sign for p, sign in zip(nominal, signs))
                assert min(row) > 0 and sum(row) == 1
                assert physical["total_variation"](nominal, row) == (radius if k else 0)
                rows.append(row)
            at_radius, at_reference = rows
            chi2 = sum((q-p)**2 / p for p, q in zip(at_radius, at_reference))
            assert chi2 == by_live_count[k]
            counts[k] += 1

    assert counts == {0: 320, 1: 64, 2: 16}
    print("comparison_rows=400 raw_cells_per_law=10000")
    return HORIZON * by_live_count[1]


def check_support(name, prior, reference_lower, budget, units, expected_prior_chi2):
    assert len(prior) == 16 and min(prior) > 0 and sum(prior) == 1
    # The prior density ratio appears once because the fixture persists.
    prior_chi2 = sum((F(1, 16)-w)**2 / w for w in prior)
    assert prior_chi2 == expected_prior_chi2
    joint_chi2 = (1 + prior_chi2) / (1 - budget) - 1

    def slack(x):
        return (reference_lower-x)**2 - x*(1-x)*joint_chi2

    lower, next_point = F(units, GRID), F(units+1, GRID)
    assert 0 < lower < next_point < TARGET < reference_lower < F(1, 2)
    assert slack(lower) > 0 >= slack(next_point)
    print(f"prior={name} prior_chi2={prior_chi2} joint_chi2_upper={joint_chi2}"
          f" strict_support_lower={lower} grid_units={units} grid_denominator={GRID}")
    print(f"squared_slack={slack(lower)} next_grid_squared_slack={slack(next_point)}")
    return {"strict_support_lower": lower, "joint_chi2_upper": joint_chi2}


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    selective_path = HERE / "flat-product-phase-selective-witness.py"
    selective_hash = "01d9f1b3ff19718adb76fd0a98765781db9cdc11998e20e16651123732b40238"
    # Check the inherited checker before executing it.
    assert sha256(selective_path.read_bytes()).hexdigest() == selective_hash
    selective = run_path(str(selective_path))
    for path, digest in selective["SOURCE_HASHES"].items():
        selective["pinned_bytes"](path, digest)
    selective["check_error_constants"]()
    selective["check_margin"]([HERE / "phase-r101-captures" / f"{units}.txt"
                               for units, _ in selective["ANCHORS"]])
    reference_lower = TARGET + selective["EXPECTED_MARGIN"]
    reference = selective["RAW_TV"]
    assert reference == F(5280912573, 10**14)
    assert selective["TARGET"] == TARGET and selective["HORIZON"] == HORIZON
    print(f"raw_tv={RADIUS} reference_raw_tv={reference} reference_lower={reference_lower}")

    physical = run_path(str(selective["PHYSICAL"]))
    budget = check_comparison_rows(physical, reference)
    assert budget == F(11953407644914470597, 112065581520788000000000000) < 1
    print(f"horizon={HORIZON} horizon_times_row_chi2={budget}")
    fixtures = physical["FIXTURES"]
    support_bounds = {
        "uniform": check_support("uniform", (F(1, 16),) * len(fixtures),
                                 reference_lower, budget, 49_928_868_218, F(0)),
        "tilted_z": check_support("tilted_z", tuple((1 + F(z, 10000)) / 16
                                                  for _, _, _, z in fixtures),
                                  reference_lower, budget, 49_925_610_833, F(1, 99_999_999)),
    }
    lattice = run_path(str(HERE / "flat-product-phase-likelihood-lattice.py"))
    exact = lattice["verify_lattice"](reference, reference_lower, support_bounds)
    assert F(exact["uniform"]["strict_enclosure_of_exact_relaxed_minimum"][0]) == F(
        9993024962611983, 200000000000000000
    )
    for name, certificate in exact.items():
        print(f"prior={name} lattice_strict_support_lower="
              f"{certificate['strict_support_lower_decimal']}")
    print("weighted_support=PASS")


if __name__ == "__main__":
    main()
