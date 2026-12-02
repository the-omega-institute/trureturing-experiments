"""Find the lowest total moment degree identifying every partition law in a fixed native (6,6,6) schedule.

Once per batch draw one unknown partition of the six labeled clocks. Reset the
known frame and independently redraw all block heights and offsets each trial.
A calibrated positive modulation epsilon multiplies each centered success
probability. A centered product of d independent trial outputs conditional on
the partition measures the corresponding mixture moment times epsilon**d.
"""

from importlib import import_module
from itertools import product

from flint import ctx

repeated = import_module("repeated-orthogonality-partition-law")


def main():
    ctx.prec = 384
    coordinates, _ = repeated.partition_coordinates(repeated.three.partitions(6))
    for degree, expected_count, expected_rank in ((9, 190, 190), (10, 226, 203)):
        exponents = [orders for orders in product(range(7), repeat=3)
                     if sum(orders) <= degree]
        assert len(exponents) == expected_count
        rank, logdet = repeated.certified_rank(coordinates, exponents)
        assert rank == expected_rank
        print("Six uses of each of the three settings, total degree", degree,
              "monomials", len(exponents), "rank", rank,
              "log10 Gram determinant", logdet)


if __name__ == "__main__":
    main()
