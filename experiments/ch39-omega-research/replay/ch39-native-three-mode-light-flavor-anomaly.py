"""Replay exact traces and local operators of the native (0, 0, 3) light spectrum."""

import hashlib
import json
import runpy
from contextlib import redirect_stdout
from io import StringIO
from itertools import product
from pathlib import Path


FLUX = "ch39-native-five-link-coupled-seven-weight-obstruction.py"
UV = "ch39-su3-center-triplication-yukawa-proton.py"
SOURCES = {
    FLUX: "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55",
    UV: "bd8cf23d426dc51eb0ed149f4a4233845708fed87de68aa797f33f8544781022",
}
TRACE_COLUMNS = ("CCX", "WWX", "qqX", "qXX", "XXX", "gravX")
GENERATIONS = 3


def load_certificate(name, digest):
    path = Path(__file__).with_name(name)
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA-256 for {name}")
    return runpy.run_path(str(path))


def light_tables(sm, flavor_signs, fields, signs):
    charges = flavor_signs(*signs)
    rows = {}
    for field in fields:
        color, weak, q, _ = sm[field]
        x = charges[field]
        dim = color * weak
        rows[field] = (
            weak * x if color == 3 else 0,
            color * x if weak == 2 else 0,
            dim * q**2 * x,
            dim * q * x**2,
            dim * x**3,
            dim * x,
        )
    totals = tuple(GENERATIONS * sum(column) for column in zip(*rows.values()))
    quark, lepton = signs
    unit_weak = 3 * quark + lepton
    instanton_x = GENERATIONS * unit_weak
    cubic = 0 if "N^c" in fields else GENERATIONS * lepton
    assert totals == (0, instanton_x, -18 * instanton_x, 0, cubic, cubic)
    assert sum(sm[f][0] * sm[f][1] * sm[f][2] ** 3 for f in fields) == 0
    assert sum(sm[f][0] * sm[f][1] * sm[f][2] for f in fields) == 0
    assert sum(sm[f][1] * sm[f][3] for f in fields) == 0
    assert sum(sm[f][1] * sm[f][2] for f in fields if sm[f][0] == 3) == 0
    doublets = GENERATIONS * sum(sm[f][0] for f in fields if sm[f][1] == 2)
    hypercharge_weak = GENERATIONS * sum(
        sm[f][0] * sm[f][2] for f in fields if sm[f][1] == 2
    )
    assert (doublets, hypercharge_weak) == (12, 0)

    # In the integral (h1,h2) basis both third-line characters are -1.
    # The (T,K) basis has characters (1,0) and determinant +1.
    active = (0, -1, 1)
    inert = (1, -1, 0)
    assert (active[0] * inert[1] - active[1] * inert[0]) == 1
    cartan = {}
    for name, weights in (("h1,h2", (-1, -1)), ("T,K", (active[2], inert[2]))):
        linear = lambda total: [total * w for w in weights]
        cubic_entries = [cubic * a * b * c for a, b, c in product(weights, repeat=3)]
        cartan[name] = {
            "CC": linear(totals[0]), "WW": linear(totals[1]),
            "qq": linear(totals[2]), "grav": linear(totals[5]),
            "q-2-Cartan": [totals[3] * a * b for a, b in product(weights, repeat=2)],
            "3-Cartan": cubic_entries,
        }

    # Full triplets contribute all three weights to any linear trace.
    triplet_weights = ((1, 0), (0, 1), (-1, -1))
    assert tuple(map(sum, zip(*triplet_weights))) == (0, 0)
    uv_cubic = sum(sm[f][0] * sm[f][1] * charges[f] for f in fields)
    assert uv_cubic == cubic // GENERATIONS
    assert tuple(
        uv_cubic * sum(w[i] * w[j] * w[k] for w in triplet_weights)
        for i, j, k in ((0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1))
    ) == (0, -uv_cubic, -uv_cubic, 0)

    allowed = [n for n in range(1, abs(instanton_x) + 1) if instanton_x % n == 0]
    dim6_forbidden = [n for n in allowed if unit_weak % n != 0]
    same_sign = quark == lepton
    assert allowed == ([1, 2, 3, 4, 6, 12] if same_sign else [1, 2, 3, 6])
    assert dim6_forbidden == ([3, 6, 12] if same_sign else [3, 6])
    higher = {"9": 3 * (quark + lepton), "10": 3 * (quark - lepton),
              "11": 3 * (quark + lepton), "16": 3 * (quark - lepton)}
    assert all(higher["16" if same_sign else "11"] % n == 0 for n in allowed)
    return {
        "one_mode_rows": rows, "three_mode_totals": totals, "Cartan": cartan,
        "UV_FFF": uv_cubic, "ordinary_weak_Delta_X": instanton_x,
        "weak_doublets": doublets, "weak_Delta_q": hypercharge_weak,
        "weak_test_orders": allowed, "dim6_forbidden_orders": dim6_forbidden,
        "higher_operator_orders": {d: [n for n in allowed if x % n == 0]
                                   for d, x in higher.items()},
    }


def operator_checks(uv):
    # Slots tagged with distinct mode indices are independent Grassmann variables.
    # Component tuples are (field, color, weak, spin, mode), numbered from zero.
    coefficient = uv["grassmann_coefficient"]
    uuqlll = (
        ("U0", 0, 0, 0, 0), ("U1", 1, 0, 1, 1), ("Q0", 2, 1, 0, 0),
        ("L0", 0, 0, 1, 0), ("L1", 0, 0, 0, 1), ("L2", 0, 1, 1, 2),
    )
    dddlbar3hbar = (
        ("D0", 0, 0, 0, 0), ("D1", 1, 0, 1, 1), ("D2", 2, 0, 0, 2),
        ("Lbar0", 0, 0, 1, 0), ("Lbar1", 0, 1, 0, 1), ("Lbar2", 0, 0, 1, 2),
    )
    qqqlll = (
        ("Q", 0, 0, 0, 0), ("Q", 1, 1, 1, 0), ("Q", 2, 0, 0, 0),
        ("L", 0, 1, 1, 0), ("L", 0, 0, 0, 0), ("L", 0, 0, 1, 0),
    )
    spin = ((0, 1), (2, 3), (4, 5))
    h = ("H", 0, 1, 0, 0)
    hbar = ("Hbar", 0, 1, 0, 0)
    dim6 = coefficient(qqqlll[:4], spin[:2], ((0, 1), (2, 3)))
    dim9 = coefficient(uuqlll, spin, ((2, 3), (4, 5)))
    dim10 = coefficient(dddlbar3hbar, spin, ((3, 4), (5, 6)), bosons=(hbar,))
    dim11 = coefficient(qqqlll, spin, ((0, 1), (2, 3), (4, 6), (5, 7)), bosons=(h, h))
    # Two antineutral Weyl bilinears in disjoint modes multiply the QQQL term.
    epsilon = uv["epsilon"]
    bilinear = sum(epsilon(order) ** 2 for order in ((0, 1), (1, 0)))
    dim16 = dim6 * bilinear**2
    computed = (dim6, dim9, dim10, dim11, dim16)
    assert computed == (4, -1, 1, 8, 16), computed
    return {"6": dim6, "9": dim9, "10": dim10, "11": dim11, "16": dim16}


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are evaluated.")
    flux, uv = (load_certificate(name, digest) for name, digest in SOURCES.items())
    source = load_certificate(flux["SOURCE"].name, flux["SOURCE_HASH"])
    metric, inverse, star = flux["check_native_metric"](source)
    witness = flux["check_counterexample"](source, metric, inverse, star)
    with redirect_stdout(StringIO()):
        uv["check_dimension_six"]()
    cases = {}
    for sterile in (False, True):
        fields = uv["WEYL"] if sterile else uv["WEYL"][:-1]
        for signs in uv["SIGNS"]:
            label = ",".join(f"{sign:+d}" for sign in signs)
            cases[f"SM{16 if sterile else 15}({label})"] = light_tables(
                uv["SM"], uv["flavor_signs"], fields, signs
            )
    print(json.dumps({"columns": TRACE_COLUMNS, "flux_witness": witness, "cases": cases,
                      "ordered_Grassmann_coefficients": operator_checks(uv)}, sort_keys=True))


if __name__ == "__main__":
    main()
