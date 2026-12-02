"""Recompute the original top-feedback matching on the full outward-rounded positive window."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from flint import ctx

def main():
    root=Path(__file__).resolve().parent
    ctx.prec,ctx.threads=160,1
    proof=run_path(str(root/"ch39-berend-c3-minimum-count-temperature.py"))
    prior_file=root/proof["SOURCE"]
    proof["require"](sha256(prior_file.read_bytes()).hexdigest()==proof["SOURCE_SHA"],
                     "source of original two-loop flow changed")
    prior=run_path(str(prior_file))
    _,template=prior["sources"]()
    flow=prior["make_flow"](template)
    angles=(Fraction(2_281_899,1_000_000),Fraction(2_281_901,1_000_000))
    proof["certify_pass"](flow,Fraction(29,15),angles)


if __name__=="__main__":
    main()
