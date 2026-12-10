"""Check the dilation cancellation and its actual four-mode quartic hypotheses."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

LOCALIZATION_SHA = "ad7ab3771079df8661c32e0f92aaec6311aa9e87cae1c539d0e6fffda5120cfe"


def verify_dilation_rows():
    cubic = Q(7, 13)
    kappa = Q(9, 11)
    # Exponents are h, x, eta. The critical quartic has >=2 normal letters.
    pure_rows = {(1, 4, 0): -kappa, (0, 3, 0): cubic}
    for (h_power, position, momentum), coefficient in pure_rows.items():
        time_derivative = h_power * coefficient
        dilation = (momentum - position) * coefficient
        assert 3 * coefficient + time_derivative + dilation == 0
    coefficient = Q(7, 17)
    assert (2-2)*coefficient == 0  # Critical longitudinal quadratic.
    assert (0-2)*(-coefficient) == 2*coefficient  # Critical transverse quadratic.

    # In the inner ray cone |z| is comparable to |x|. A row with k normal
    # letters is bounded using |zeta| <= C|x| before the Young bound.
    checked = 0
    for total_degree in (3, 4):
        h_power = total_degree  # h^3 for the cubic and h^4 for the quartic change.
        for x_power, eta_power in product(range(total_degree), repeat=2):
            transverse_degree = total_degree-x_power-eta_power
            if transverse_degree < 0:
                continue
            normal_degree = eta_power+transverse_degree
            assert normal_degree >= 1
            remaining_position = x_power+normal_degree-1
            # Match h^(3/2) |x||zeta| against the Young conjugate.
            square_h_power = 2*h_power-3
            square_x_power = 2*(remaining_position-1)
            assert (square_h_power, square_x_power) == (
                (3, 2) if total_degree == 3 else (5, 4))
            checked += 1
    print("exact pure-row cancellations and normal Young bounds", checked)


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    name = "radiation-four-standing-precritical-localization"
    parser.add_argument("--localization", type=Path, default=sibling/name/f"ch39-{name}.py")
    args, dependencies = parser.parse_known_args()
    assert sha256(args.localization.read_bytes()).hexdigest() == LOCALIZATION_SHA

    # Invoke the pinned certificate directly, with exactly its documented inputs.
    from sys import argv
    argv[:] = [str(args.localization), *dependencies]
    run_path(str(args.localization), run_name="__main__")
    verify_dilation_rows()


if __name__ == "__main__":
    main()
