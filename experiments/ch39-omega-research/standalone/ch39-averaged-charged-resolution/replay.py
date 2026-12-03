"""Directed numerical checks for the analytic cutoff-mixture support proof."""
import argparse
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from types import ModuleType
from urllib.request import urlopen

from flint import arb, ctx

PIN = "7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898"
SOURCE = (
    "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/"
    f"{PIN}/experiments/ch39-omega-research/replay/"
)
PINS = {
    "ch39-locking-scalar-spectrum.py":
        "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1",
    "ch39-locking-vector-spectrum.py":
        "65a4b48c33fe8948d00061838a210c84020d4d659a041362750600e56909bf40",
}


def load_source(name, directory):
    if directory is None:
        with urlopen(SOURCE + name, timeout=15) as response:
            data = response.read()
    else:
        data = (directory / name).read_bytes()
    if sha256(data).hexdigest() != PINS[name]:
        raise ValueError(f"source hash mismatch for {name}")
    module = ModuleType(name.removesuffix(".py"))
    exec(compile(data, name, "exec"), vars(module))
    return module


def check_spectrum(directory):
    scalar = load_source("ch39-locking-scalar-spectrum.py", directory)
    counts, indices = scalar.spectrum()
    assert counts == {
        (1, 0): 112, (1, -2): 66, (1, -4): 49, (1, -10, 12): 24,
        (1, -6): 96, (1, -10): 14, (1, -12): 14, (1, -48): 1,
    }
    assert indices[1, -12][0] > 0
    assert tuple(indices[1, -48]) == (0, 0, 0)
    orbit = (5**2 - 1) + (10**2 - 1) - (3**2 + 2**2 - 1)
    scalars = sum((len(poly) - 1)*count for poly, count in counts.items()) - orbit + 10
    squared_mass_sum = sum(-poly[1]*count for poly, count in counts.items()) + 6
    assert (scalars, squared_mass_sum) == (299, 1506)

    vector = load_source("ch39-locking-vector-spectrum.py", directory)
    vector.verify()
    weights = (-2, -2, -2, 3, 3)
    wedge_weights = [weights[i] + weights[j] for i, j in combinations(range(5), 2)]
    charged = [
        sum(2 for a, b in combinations(space, 2) if a != b)
        for space in (weights, wedge_weights)
    ]
    polarizations = 3 * sum(charged)
    negative_half_count = (2 * 45 + 4 * 30) // 2
    constant = negative_half_count - (3**2 + 2**2 - 1)
    assert charged == [12, 54] and polarizations == 198 and constant == 93
    print(f"Scalars: {scalars}, squared mass sum/v^2: {squared_mass_sum}, "
          "positive hypercharge index at 12v^2.")
    print(f"Broken hypercharged generators: {charged}, retained polarizations: "
          f"{polarizations}, negative constant: -{constant}.")
    return int(scalars), int(squared_mass_sum), polarizations, constant


def check_support(scalars, mass_sum, polarizations, constant):
    ctx.prec = 160
    alpha_count = arb(mass_sum) / 12
    alpha = alpha_count / scalars
    assert 0 < alpha < 1
    assert 0 < scalars - alpha_count < 2 * constant
    assert scalars + polarizations - 2 * constant > 0

    def volume(x):
        return x**2 * (scalars * (alpha / x).expint(3)
                       + polarizations * (1 / x).expint(3) - constant)

    lower = arb("0.956647422802450")
    upper = arb("0.956647422802453")
    assert volume(lower) < 0 < volume(upper)
    x = lower.union(upper)
    g = (-1 / x).exp()
    # The integral definition makes E1 strictly decreasing in its argument.
    j = (1 / lower).expint(1).union((1 / upper).expint(1))
    ratio = scalars * ((1 - alpha) / x).exp() + polarizations - 2 * constant * (1 / x).exp()
    slope_g = x**3 * ratio
    slope_j = x**2 * ratio
    one = arb(1)
    assert arb("0.351580282405262") < g < arb("0.351580282405265")
    assert arb("0.203440632067120") < j < arb("0.203440632067123")
    assert arb("190.29966715389") < slope_g < arb("190.29966715390")
    assert arb("198.92351415782") < slope_j < arb("198.92351415784")
    assert one.expint(1) > arb("0.21938")
    assert 190 * (arb(9) / 25) - 191 * arb("0.352") > 1
    assert (-one).exp() > arb(9) / 25
    assert volume(one) > 0

    for name, value in (
        ("V(lower)", volume(lower)), ("V(upper)", volume(upper)),
        ("g(x0)", g), ("E1(1/x0)", j), ("slope g", slope_g),
        ("slope E1", slope_j), ("g(1)", (-one).exp()),
        ("E1(1)", one.expint(1)),
    ):
        print(f"{name} = {value.str(20)}")
    print("Verified strict global slack > 1 for the slope-190, response-0.36 line.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="read the two hash-checked inputs from this directory")
    args = parser.parse_args()
    print(f"Fixed experimental source: {PIN}")
    check_support(*check_spectrum(args.pins))


if __name__ == "__main__":
    main()
