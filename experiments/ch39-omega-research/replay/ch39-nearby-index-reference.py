"""复算指定邻号的二进高度差，并可重放两圈规范交点与目标磁惯性。"""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
HEIGHTS = "ch39-prime-two-zero-heights.u96be"
HEIGHTS_SHA256 = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
TARGET = 48067
REFERENCE = TARGET + 1


def square_free_part(n):
    for divisor in range(2, isqrt(n) + 1):
        while n % (divisor * divisor) == 0:
            n //= divisor * divisor
    return n


def integer_checks():
    fields = tuple(square_free_part(d * (3468 - d)) for d in (244, 724, 804))
    assert len(set(fields)) == 3 and min(fields) > 1
    print("三条弧的虚二次平方类", *fields, flush=True)
    data = (ROOT / HEIGHTS).read_bytes()
    assert len(data) == 72152 * 12 and sha256(data).hexdigest() == HEIGHTS_SHA256
    words = [int.from_bytes(data[12 * (index - 1):12 * index], "big")
             for index in (TARGET, REFERENCE)]
    difference = words[1] - words[0]
    lo, hi = (Fraction(difference + delta, 2**80) for delta in (-1, 1))
    assert Fraction("0.326115206") < lo < hi < Fraction("0.326115208")
    print("二进实高差的闭区间", str(lo), str(hi), flush=True)
    return data


def interval_checks(data):
    import os

    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                     "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[variable] = "1"
    from flint import arb, ctx

    adjacent = run_path(str(ROOT / "ch39-consecutive-actual-gauge-48067.py"))
    square = adjacent["square"]
    with ctx.workprec(384):
        target_height, ref_height = [adjacent["indexed_height"](data, n)
                                     for n in (TARGET, REFERENCE)]
        model, reference = square["geometry"](ref_height)
        target_phases = model["phases"](target_height)
        target_angles = [target_phases[key].arg() for key in square["keys"]]
        assert any(all(0 < sign * angle < arb.pi() / 16 for angle in target_angles)
                   for sign in (-1, 1))
        displacement = [(model["phases"](ref_height)[key] / target_phases[key]).arg()
                        for key in square["keys"]]
        distance = max(abs(angle) for angle in displacement)
        assert arb(".152") < distance < arb(".153")
        print("目标双角", [angle.str(15) for angle in target_angles], flush=True)
        print("邻号双角相对位移", [angle.str(15) for angle in displacement], flush=True)

    with ctx.workprec(160):
        target = square["charged"]["phase_spectra"](model, target_phases, radius_text="1e-12")
        tables = [ref + 12 * levels for ref, levels in zip(reference, target, strict=True)]
        assert len(tables) == 5 and all(len(row) == 117 for row in tables)
        wbox, lbox = square["root_region"](tables)
        excluded, contained = square["decade"]["classify"](tables, (wbox, lbox))
        assert contained > 0
        energy = 1000 * lbox.exp()
        print("唯一根的 w 下界和上界", wbox.lower().str(20), wbox.upper().str(20), flush=True)
        print("唯一根的能标下界和上界（GeV）", energy.lower().str(20), energy.upper().str(20),
              "排除和归入参数盒", excluded, contained, flush=True)

    area = run_path(str(ROOT / "ch39-joint-gauge-chiral-index-area.py"))
    with ctx.workprec(128):
        magnetic = area["certificate_data"]()
        margins = [area["positive_directions"](*area["lower_matrix"](magnetic, 0, 0, 8, sign), 518)
                   for sign in (-1, 1)]
        spare = Fraction(1, 256) - Fraction(1, 10**6) - Fraction(1036 + 80, area["SCALE"])
        assert min(margins) > 0 and spare > Fraction(28, 10000)
        print("目标净指数 0，Schur 谱隙下界", str(spare),
              "双侧合同下界", *(str(value) for value in margins), flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--interval", action="store_true", help="复算零点、两圈规范根与 Wilson 惯性")
    args = parser.parse_args()
    heights = integer_checks()
    if args.interval:
        interval_checks(heights)
