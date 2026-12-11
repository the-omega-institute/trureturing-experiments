"""Replay the proper-clock profile and integrated limits in a model clock."""

from hashlib import sha256
from math import exp, factorial, log, log1p
from pathlib import Path
import sys

SCALE = 2.0
SPEED = 1.5
PHASE = 9.0


def profile(amplitude, distance):
    """Evaluate the model ratio after cancelling its common exponential."""
    endpoint = SPEED * amplitude
    relative_shift = amplitude**2 * distance / (SCALE * endpoint)
    if relative_shift >= 1:
        return 0.0
    displacement = endpoint * (1 - relative_shift)
    log_ratio = (
        7 * log1p(-relative_shift)
        - PHASE * relative_shift / displacement
        + log(log(1 / endpoint) / log(1 / displacement))
    )
    return exp(log_ratio)


def verify_rescaled_readouts():
    rate = PHASE / (SCALE * SPEED**2)
    spacing = 0.002
    nodes = [(index + 0.5) * spacing for index in range(5000)]
    all_errors = []
    for amplitude in (0.008, 0.002, 0.0005):
        values = [profile(amplitude, point) for point in nodes]
        assert profile(amplitude, 0) == 1
        assert profile(amplitude, 2 * SCALE * SPEED / amplitude) == 0
        assert all(0 <= value <= exp(-rate * point) for point, value in zip(nodes, values, strict=True))
        readouts = [
            (spacing * sum(value**power for value in values), 1 / (power * rate))
            for power in (1, 2, 3)
        ]
        readouts.extend(
            (
                spacing * sum(point**order * value for point, value in zip(nodes, values, strict=True)),
                factorial(order) / rate**(order + 1),
            )
            for order in (1, 2)
        )
        all_errors.append(max(abs(actual / expected - 1) for actual, expected in readouts))
    assert all_errors[0] > all_errors[1] > all_errors[2]
    assert all_errors[-1] < 0.006
    print("Maximum relative errors:", ", ".join(f"{error:.6f}" for error in all_errors))


def main():
    root = Path(__file__).resolve().parent.parent
    sources = {
        "radiation-proper-clock-prefactor": "801964ede311ebd2a008e9c3ede7ee4d7670830e4a70b55212a2c38bdf80893f",
        "radiation-proper-clock-reconstruction": "d2c066cc4d9cffc5dd2dc2c2871e270bd6839770d8fe23e3077eeb3f644415c8",
    }
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / "README.md" for slug in sources]
    for path, digest in zip(paths, sources.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_rescaled_readouts()


if __name__ == "__main__":
    main()
