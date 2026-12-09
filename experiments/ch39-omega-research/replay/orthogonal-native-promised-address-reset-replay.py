from contextlib import redirect_stdout
from io import StringIO
from itertools import product
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    gate_model = run_path(str(Path(__file__).with_name(
        "orthogonal-native-coherent-record-reset-replay.py"
    )))
apply_pulse = gate_model["apply_pulse"]
execute = gate_model["execute"]


def distance(left, right):
    return sum(a != b for a, b in zip(left, right))


def main():
    gate_model["verify_native_actions"]()
    for original in product((0, 1), repeat=3):
        for other in product((0, 1), repeat=3):
            for pulse in ((0, 1, 1), (0, 1, -1)):
                assert distance(apply_pulse(original, pulse), apply_pulse(other, pulse)) >= (
                    distance(original, other) - 1
                )

    selected = 12
    reference = (0, *((index % 2) for index in range(1, selected + 1)))
    signal = tuple(bit ^ 1 for bit in reference)
    word = tuple((0, index, -1) for index in range(1, selected + 1))
    for index, pulse in enumerate(word):
        first, second, _ = pulse
        assert (reference[first], reference[second]) in ((0, 1), (1, 0))
        assert (signal[first], signal[second]) in ((0, 1), (1, 0))
        reference = apply_pulse(reference, pulse)
        signal = apply_pulse(signal, pulse)
        assert distance(reference, signal) == selected - index
    assert reference == (0, *(1 for _ in range(selected)))
    assert signal == (1, *reference[1:])

    calibration = tuple((index, index + 1, -1)
                        for index in range(1, selected, 2) for _ in range(2))
    assert len(calibration) == len(word)
    for arm in (0, 1):
        start = (arm, *((index % 2) for index in range(1, selected + 1)))
        assert execute(start, calibration, check_clocks=True) == (arm, *reference[1:])
    print("PASS: the two address words align at the twelve-pulse distance bound with active matched calibration.")


if __name__ == "__main__":
    main()
