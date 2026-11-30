"""用有限素数相位和端点计数重建匿名输入的全部四十八个整数。"""
import csv
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent


def verify():
    helper = run_path(str(ROOT / "ch39-prime-only-thousand-gauge.py"))
    ctx.prec = 384
    bracket = helper["bracket"]
    ref = bracket(35)
    def reference(n):
        assert n == 35
        return acb(arb(1)/2, ref)
    with patch.object(acb,"zeta_zero",reference), patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        shell = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
    with patch.object(acb,"zeta_zero",side_effect=AssertionError), patch.object(acb,"zeta_zeros",side_effect=AssertionError):
        reference_d = shell["logdet"](0,{})
        rows, margins, radii = [], [], []
        for n in range(12189,12205):
            h = bracket(n)
            radii.append(h.rad().upper())
            matrix = shell["matrix"](0,shell["phases"](h))
            determinant, inverse = matrix.det(),matrix.inv()
            assert determinant.imag.contains(0) and determinant.real > 0
            assert all(inverse[i,i].imag.contains(0) and inverse[i,i].real>0 for i in (0,1))
            values = (determinant.real.log()-reference_d, 1/inverse[0,0].real, 1/inverse[1,1].real)
            codes = []
            for value in values:
                code = (2**26*value + arb(1)/2).floor().unique_fmpz()
                assert code is not None
                codes.append(int(code))
                margin = 2**-27 - abs(value - arb(int(code))/2**26)
                assert margin > 0
                margins.append(margin.lower())
            rows.append(tuple(codes))
    frozen = (ROOT / "ch39-three-readout-holdout16-inputs.tsv").read_bytes()
    assert sha256(frozen).hexdigest() == "b49241c9ab5744c2f9c557d68a5fbeb82ba851a7f284f4b2eb0f20c3b7f74a0c"
    reader = csv.reader(frozen.decode().splitlines(),delimiter="\t")
    assert next(reader)==["D_code","p0_code","p1_code"]
    assert sorted(rows)==[tuple(map(int,row)) for row in reader]
    print("相同的量化整数个数、到最近取整边界的最小已证距离、最大高度盒半径",
          len(margins), min(margins).str(12), max(radii).str(10),flush=True)


if __name__ == "__main__":
    verify()
