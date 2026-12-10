"""Check the retained nominal and robust roots and the exact TV transfer."""

import json
import re
import sys
from fractions import Fraction
from pathlib import Path


def nominal_lower(path):
    metadata, *rows = map(json.loads, path.read_text().splitlines())
    assert metadata == {
        "caps": [14] * 6,
        "geometryStates": 1291109,
        "states": 19366635,
        "horizon": 278,
    }
    final = rows[-1]
    scale = 2**26
    horizon = 278
    assert final["h"] == horizon and final["initial"] == 60388488
    error = 5 * horizon + 1
    assert final["error"] == error and final["denominator"] == 2 * scale
    censored_numerator = scale - final["initial"] - error
    assert censored_numerator == final["riskLo"]
    censoring_charge = 6 * Fraction(3**14, 3**14 + 7**14)
    return Fraction(censored_numerator, 2 * scale) - censoring_charge


def controller_upper(path):
    rows = re.findall(
        r"^robust 237649/5000000000 h 279 grid risk "
        r"\[(\d+),(\d+)\]/1000000000000$",
        path.read_text(),
        re.MULTILINE,
    )
    assert rows == [("49999999368", "49999999647")]
    return Fraction(int(rows[0][1]), 10**12)


def main():
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("With assertions enabled, supply full.jsonl and the controller capture.")
    lower = nominal_lower(Path(sys.argv[1]))
    upper = controller_upper(Path(sys.argv[2]))
    threshold = Fraction(1, 20)
    assert lower == Fraction(2276575517214829069, 45515100937101770752)
    assert 0 < upper < threshold < lower

    base_radius = Fraction(237649, 5000000000)
    delta = Fraction(3, 200000000000)
    radius = base_radius + delta
    assert radius == Fraction(9505963, 200000000000)
    minimum_mass = Fraction(6, 125) - base_radius
    assert minimum_mass > 0
    a = 279 * 2 * delta**2 / minimum_mass
    chi_squared_cap = Fraction(26185, 10**22)
    assert 0 < a < 1 and a / (1 - a) < chi_squared_cap
    shift_cap = Fraction(3527, 10**13)
    assert Fraction(19, 400) * chi_squared_cap < shift_cap**2
    bound = upper + shift_cap
    assert bound == Fraction(499999999997, 10**13) < threshold

    print(f"nominal 278 lower >= {lower}")
    print(f"robust 279 upper < {bound} for TV <= {radius} (47.529815 ppm)")


if __name__ == "__main__":
    main()
