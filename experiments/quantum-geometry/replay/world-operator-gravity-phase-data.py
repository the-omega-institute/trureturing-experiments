"""Reconstruct Overstreet et al., Science (2022), Fig. 2C, from Fig2.tab v2.0.

Download https://dataverse.harvard.edu/api/access/datafile/5257879 and pass its
local path. Published definitions and rounded reference values are from
https://doi.org/10.1126/science.abl7152 (Fig. 2 and main text, p. 228).
"""

import argparse
import csv
import hashlib
from collections import defaultdict
from math import atan2, cos, hypot, isclose, sin, sqrt
from pathlib import Path


FIG2_SHA256 = "f8b3145d6834ed94330853a70a6f6e377828f5aab0487e11a09e7acb50dc6cb4"


def reconstruct(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != FIG2_SHA256:
        raise ValueError("Expected Harvard Dataverse Fig2.tab v2.0, file 5257879.")
    groups = defaultdict(list)
    with path.open(encoding="utf-8-sig", newline="") as file:
        rows = csv.reader(file, delimiter="\t")
        next(rows)
        for row in rows:
            position, run, large, sigma_large, upper, sigma_upper, lower, sigma_lower = row
            large, sigma_large = float(large), float(sigma_large)
            upper, sigma_upper = float(upper), float(sigma_upper)
            lower, sigma_lower = float(lower), float(sigma_lower)
            # The deposit has already scaled both short-arm measurements by 52/4.
            beyond_midpoint = large - (upper + lower) / 2
            sigma = hypot(sigma_large, sigma_upper / 2, sigma_lower / 2)
            groups[float(position)].append((int(run), beyond_midpoint, sigma))
    return groups


def mean_and_error(measurements):
    weight = sum(1 / sigma**2 for _, _, sigma in measurements)
    mean = sum(phase / sigma**2 for _, phase, sigma in measurements) / weight
    return mean, 1 / sqrt(weight)


def main(path):
    print("Errors assume uncorrelated reported phase estimates and independent runs.")
    print("Rx (m)       runs     beyond midpoint (mrad)   standard error (mrad)")
    groups = reconstruct(path)
    rounded = {}
    for position, measurements in sorted(groups.items()):
        mean, error = mean_and_error(measurements)
        print(f"{position: .9f}  {len(measurements):3d}           {1000*mean:9.3f}          {1000*error:9.3f}")
        rounded[round(100*position)] = round(1000*mean), round(1000*error)
        # In the illustrative port law (1+q*cos(phase+scan))/2 the fitted phase
        # is the argument of q*exp(i*phase) for every positive visibility q.
        for _, phase, _ in measurements:
            contrasts = (0.25, 0.75)
            coefficients = [(q*cos(phase), q*sin(phase)) for q in contrasts]
            for q, (x, y) in zip(contrasts, coefficients):
                if not (isclose(atan2(y, x), phase, abs_tol=1e-14)
                        and isclose(hypot(x, y), q, abs_tol=1e-14)):
                    raise ArithmeticError("Phase and visibility reconstruction failed.")
    if rounded[4] != (-125, 24) or rounded[9] != (-182, 28):
        raise ArithmeticError("Weighted estimates do not match the paper's two quoted points.")
    print("The table gives position, run, three phase estimates and their standard errors.")
    print("Positive fringe visibilities 1/4 and 3/4 produce the same fitted phase.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fig2", type=Path, help="downloaded Fig2.tab from file 5257879")
    main(parser.parse_args().fig2)
