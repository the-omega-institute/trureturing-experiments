"""三锚半迹的三个删项反例，沿原双钟、十三格与单位局域汤川顶角复算。"""
import csv
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
fiber = run_path(str(ROOT / "ch39-two-readout-fiber.py"))


def characters(alpha, beta, axis):
    sa, ca = alpha.sin_cos()
    sb, cb = beta.sin_cos()
    return ca, cb, ca*cb + axis*sa*sb


def reflected(alpha, beta, axis, omitted):
    if omitted == 2:
        return -alpha, beta
    if omitted == 1:
        center = acb(alpha.cos(), axis*alpha.sin()).arg()
        return alpha, 2*center-beta
    center = acb(beta.cos(), axis*beta.sin()).arg()
    return 2*center-alpha, beta


def verify():
    ctx.prec = 288
    data = (ROOT / "ch39-yukawa-strength-holdout16-results.tsv").read_bytes()
    assert sha256(data).hexdigest() == "ee89a141ba60bd45ab482a531a8e6553846f8bd73cef9038f1cd2e75ebececcf"
    rows = {int(row["index"]): row for row in csv.DictReader(data.decode().splitlines(), delimiter="\t")}
    axis = (arb(8741547)/12563572).sqrt()
    for omitted, n in ((2,12177), (1,12182), (0,12187)):
        row = rows[n]
        lo, hi = (fiber["grid"]["real"](Fraction(row[k])) for k in ("height_lo","height_hi"))
        angles = tuple(fiber["shell"][k]*lo.union(hi) for k in ("a","b"))
        second = reflected(*angles, axis, omitted)
        original_c, other_c = (characters(*pair, axis) for pair in (angles, second))
        for i, (x,y) in enumerate(zip(original_c,other_c)):
            if i == omitted:
                assert abs(x-y) > arb(".005")
            else:
                assert (x-y).contains(0) and abs(x-y) < arb("1e-35")
        h, f, j, _ = fiber["matter"](second)
        first = arb(row["J_lo"]).union(arb(row["J_hi"]))
        if omitted == 2:
            assert first > arb(".58") and h != f and j.is_zero()
        else:
            assert first.is_zero() and h == f and j > arb(".01")
        print("删去半迹、零点编号、余下两项半迹、连续伙伴动量、前后强度、删项差",
              ("x","y","z")[omitted],n,[v.str(12) for i,v in enumerate(original_c) if i != omitted],
              h,f,first.str(12),j.str(13), (other_c[omitted]-original_c[omitted]).str(12),flush=True)


if __name__ == "__main__":
    verify()
