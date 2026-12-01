"""Certify the weak-singlet indices for the nine address-center characters."""

from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


BASELINE = "f8a7cf84"
SOURCE = Path(__file__).with_name("ch39-squared-tower-five-representations.py")
SOURCE_SHA256 = "f861ae447806dc8eb022a3c9002137934c32524bd8a970a9f0c256468356f397"
HEIGHT_CUTS = {78596: 1013899015734, 91038: 1155867069536, 99596: 1252427438599}
CHARACTERS = tuple(product((-1, 0, 1), repeat=2))


def certify_line(scanner, data, angles, power, character, turn, degree):
    shifted = tuple(power * angle + coordinate * turn / 3
                    for angle, coordinate in zip(angles, character, strict=True))
    result = scanner["certify"](data, shifted)
    assert result["status"] == "invertible", (power, character, result)
    assert result["I"] == result["negative"] - 518 == 518 - result["positive"]
    # On an angle box the Schur perturbation is at most power * degree * radius.
    schur_ticks = result["schur_ticks"]
    radius_ticks = schur_ticks // (2 * power * degree)
    assert radius_ticks > 0
    return {"index": result["I"], "schur_gap_strict_lower_e12": schur_ticks,
            "wilson_gap_strict_lower_e12": result["wilson_ticks"],
            "magnetic_angle_box_radius_radians_e12": radius_ticks}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    if sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError(f"Unexpected SHA-256 for {SOURCE}")
    baseline = run_path(str(SOURCE))
    arb, ctx = baseline["arb"], baseline["ctx"]
    emit = baseline["emit"]
    load = baseline["load"]
    hardy_z = load("four-high-magnetic-targets")["hardy_z"]
    scanner = load("free-reference-candidate-magnetic-index")
    ctx.threads = 1
    ctx.prec = 128
    turn = 2 * arb.pi()
    emit({"kind": "inputs", "baseline": BASELINE, "baseline_sha256": SOURCE_SHA256,
          "height_cut_denominator": baseline["HEIGHT_SCALE"], "lattice": [13] * 4,
          "magnetic_h": 1, "mass": "139/40", "precision_bits": ctx.prec})
    data = scanner["prepare"]()
    degrees = Counter()
    for start, end, _, p, q in data[3]:
        degrees[start] += abs(p) + abs(q)
        degrees[end] += abs(p) + abs(q)
    degree = max(degrees.values())
    assert degree == 18

    def theta(chord_squared):
        return (1 - arb(chord_squared) / 1734).acos()

    slopes = tuple(theta(chord) - theta(244) for chord in (724, 804))
    for zero, tick in HEIGHT_CUTS.items():
        height, proof = baseline["height_certificate"](zero, hardy_z)
        assert proof["cut_ticks"] == [tick, tick + 1]
        angles = tuple(slope * height for slope in slopes)
        electron = certify_line(scanner, data, angles, 3, (0, 0), turn, degree)
        assert electron["index"] == baseline["EXPECTED"][zero][2]
        emit({"kind": "height", "zero": zero, "height": proof, "e_c": electron})
        rows = []
        for character in CHARACTERS:
            opposite = tuple(-coordinate for coordinate in character)
            up = certify_line(scanner, data, angles, 2, character, turn, degree)
            down = certify_line(scanner, data, angles, 1, opposite, turn, degree)
            row = {"kind": "character", "zero": zero, "character": character,
                   "u_c_per_color": up, "d_c_per_color": down}
            rows.append(row)
            emit(row)

        pairs = [(row["u_c_per_color"]["index"], row["d_c_per_color"]["index"]) for row in rows]
        assert pairs[CHARACTERS.index((0, 0))] == (0, 3)
        assert (3, 3) not in pairs
        if zero == 91038:
            assert pairs[CHARACTERS.index((-1, -1))] == (3, 0)
        lines = [electron] + [row[key] for row in rows for key in ("u_c_per_color", "d_c_per_color")]
        emit({"kind": "summary", "zero": zero, "characters_checked": len(rows),
              "characters_with_both_quark_singlet_indices_three": pairs.count((3, 3)),
              "e_c_index": electron["index"], "max_address_degree": degree,
              **{key: min(line[key] for line in lines) for key in (
                  "schur_gap_strict_lower_e12", "wilson_gap_strict_lower_e12",
                  "magnetic_angle_box_radius_radians_e12")}})


if __name__ == "__main__":
    main()
