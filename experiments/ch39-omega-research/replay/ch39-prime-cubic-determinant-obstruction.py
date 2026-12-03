"""Replay the magnetic translation and the pinned finite selector checks."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-prime-cubic-flux-selector.json": "70c2ee882f43e54413642c8599874b32c9697148205c7bd6df4b8d6ad4af7f70",
    "ch39-flux-origin-integral.json": "3360b2cdcb9128e94195c5bf699b9a6269f4208a7943ff5ceeff30f4910268fd",
    "ch39-vortex-flux-selection.md": "cb3ca49a5b7c55635364e8226ddfeccc497ae0398bc4606a08d862254cd3c69c",
    "ch39-central-weak-vortex.md": "3821c4356c1647a8c0970d44a4162ddc24c66eab9e2df265cd249c10b9efa2aa",
    "ch39-broken-weak-higgs-five-kernels.md": "b28cfcf11c3351e3ee43d3b2d749b5b3dfa7c61bd94db273b1f0259f7709c581",
    "ch39-weak-higgs-six-ray-yukawa.md": "5884e114e28f60553032faab4fd487ef5d9866cf43cee76a82998136b1235002",
    "ch39-three-condensate-vortex-gravity.md": "e043e35171d01322a510feb5ddbd29ca9714aca0aed1bba7cedb37c96504c0dc",
}


def contract(two_form, vector):
    result = [0, 0, 0, 0]
    for (i, j), coefficient in two_form.items():
        result[i] -= coefficient * vector[j]
        result[j] += coefficient * vector[i]
    return result


def main():
    inputs = {}
    for name, digest in MODEL_INPUTS.items():
        data = Path(__file__).with_name(name).read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"pinned source changed: {name}")
        inputs[name] = data

    blocks = [
        ("Q", 1, Fraction(1, 2), 6),
        ("L", 1, Fraction(-3, 2), 2),
        ("u^c", -1, -2, 3),
        ("d^c", -1, 1, 3),
        ("e^c", -1, 3, 1),
        ("flavor scalar (each of 3)", 3, 0, 1),
    ]
    checks = {}
    for name, charge, mixed, rank in blocks:
        # Coefficients at N^0 and N^1 in the central two-form.
        constant = {(0, 1): charge, (0, 2): mixed}
        linear = {(2, 3): charge}
        translation = [0, -Fraction(mixed, charge), 1, 0]
        assert contract(constant, translation) == [0, 0, 0, 0]
        assert contract(linear, translation) == [0, 0, 0, charge]
        # Check the sign of the translation required to hold the weak twist fixed.
        assert contract({(0, 2): 1}, [0, 0, 1, 0]) == [-1, 0, 0, 0]
        checks[name] = {"charge": charge, "m": str(mixed), "rank": rank,
                        "t2_over_t3": str(translation[1])}

    selector = json.loads(inputs["ch39-prime-cubic-flux-selector.json"])
    heat = json.loads(inputs["ch39-flux-origin-integral.json"])
    assert (selector["prime"], selector["height"], selector["positive_zeros"]) == (19, 2048, 1561)
    assert (heat["prime"], heat["height"], heat["zeros"]) == (19, 2048, 1561)
    relaxed = selector["finite"]["relaxed"]
    one, three = ([-bound for bound in reversed(relaxed[key])] for key in ("flux_1", "flux_3"))
    assert three[1] > three[0] > one[1] > one[0] > 0
    # Exact character support is proved in the note. The two frequencies are degrees 3/N.
    assert [(n, 3 // n) for n in range(1, 4) if 3 % n == 0] == [(1, 3), (3, 1)]
    at_beta_one, = [row for row in heat["thresholds"] if row["inverse_temperature"] == "1"]
    assert at_beta_one["strict_threshold_times_10000"] == [4580375, 4580378]
    return {
        "pinned_source": MODEL_PIN,
        "certification": "exact rational contractions and checks of pinned interval data",
        "blocks": checks,
        "prime": selector["prime"],
        "positive_zeros": selector["positive_zeros"],
        "height": selector["height"],
        "amplitude_intervals_in_units_of_1e-9": {"flux_1": one, "flux_3": three},
        "beta_1_threshold_in_units_of_1e-4": at_beta_one["strict_threshold_times_10000"],
        "bare_classical_energy_gap_flux_3_minus_1": 9 * (3 - 1),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    print(json.dumps(main(), indent=2))
