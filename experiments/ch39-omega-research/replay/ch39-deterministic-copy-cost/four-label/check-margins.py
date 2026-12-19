from fractions import Fraction as Q
from pathlib import Path
import argparse
import json
import sys

parser = argparse.ArgumentParser()
parser.add_argument("packet", type=Path)
args = parser.parse_args()
sys.path.insert(0, str(args.packet))
import verify

packet = json.loads((args.packet / "certificate.json").read_text())
original_check = verify.positive_definite
margin = Q(1, 10**20)
margin_units = margin * verify.MATRIX_GRID
assert margin_units.denominator == 1

def shifted_check(dim, scaled_entry, label):
    def entry(i, j):
        return scaled_entry(i, j) - int(margin_units) * int(i == j)
    original_check(dim, entry, label)

verify.positive_definite = shifted_check
dual = verify.verify_dual(packet["dual"])
primal = verify.verify_primal(packet["primal"])
print(json.dumps({"scaled_positive_definite_margin": str(margin),
                  "dual": dual, "primal": primal}, indent=2))
