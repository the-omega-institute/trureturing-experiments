#!/usr/bin/env python3
"""Certify the explicit unit-support seed for every listed C2 window and target."""
import argparse
import json
from pathlib import Path

from flint import acb, arb
import verify_cycle10 as replay


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prec",type=int,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    replay.initial_state(args.prec)
    constants, heights = replay.jet_constants(), replay.isolated(1069)
    rows = []
    for index in (1,3,4,5):
        z = replay.points(index)[0]
        basis = replay.ShiftedBasis([z],arb(1)/2,"unweighted",constants)
        basis.prepare_targets()
        for window, count in zip(replay.WINDOWS,replay.COUNTS):
            product = replay.cosine_product(heights[:count],z)
            coefficients,mass,jet,residual,_ = basis.solve(arb(1),[[1/product]])
            killer_residual = residual*abs(product)
            assert killer_residual < arb("1e-50")
            row = dict(case=index,R=window,K=count,seed_coefficients=coefficients[0],
                       L1_upper=mass[0],jet_upper=jet[0],
                       signed_residual=arb(0,killer_residual.upper()))
            rows.append(row)
            replay.print_row("C2 seed",row)
    args.output.write_text(json.dumps(replay.encode(rows),indent=2)+"\n")


if __name__ == "__main__":
    main()
