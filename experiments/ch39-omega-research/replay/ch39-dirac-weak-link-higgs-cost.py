"""同一弱闭路在配平三线缺口时给周期 Higgs 二重态带来的平方质量。"""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx

torus = run_path(str(Path(__file__).with_name("ch39-dirac-four-torus-current.py")))
weak = torus["weak"]
phases = torus["phases"]


def verify():
    ctx.prec = 256
    dirac = weak["dirac"]
    data = [(w, phases["spectral_bounds"](q))
            for q, w in zip(dirac["ledger"]["CHARGES"], dirac["weights"])]
    positive = [(w, bounds) for w, bounds in data if w > 0]
    negative = [(w, bounds) for w, bounds in data if w < 0]
    assert all(b > a for _, (_, hi) in positive for _, (lo, _) in negative
               for b, a in zip(hi, lo))
    base = weak["target"]-phases["bound"](positive, negative)

    def remaining(mean_shift):
        extra = sum(w*sum((1+mean_shift/b).log() for b in hi) for w, (_, hi) in positive)
        return base-extra/(333*arb.pi())

    for length, shift in ((None, "35.56"), (6, "34.20"), (8, "35.56")):
        error = arb(0) if length is None else torus["error_bounds"](length)[0]
        gap = remaining(arb(shift))-error
        print("相对边长、Higgs 平方质量上限、三线剩余下界", length, shift, gap.str(12))
        assert gap > 0


if __name__ == "__main__":
    verify()
