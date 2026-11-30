"""由有限素数相位及端点零点计数，独立复核第一个千枚窗口的全部六个正例。"""
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

here = Path(__file__).parent
hardy = run_path(str(here / "ch39-prime-hardy-gram-gauge.py"))
indices = (10262, 10396, 10459, 10594, 10657, 10792)


def verify():
    ctx.prec = 384
    heights = {index: hardy["bracket"](index) for index in (35, *indices)}

    def prime_zero(index):
        return acb(arb(1)/2, heights[index])

    with patch.object(acb, "zeta_zero", prime_zero), patch.object(acb, "zeta_zeros",
            side_effect=AssertionError("本复算不读取预制的纵坐标表")):
        decade = run_path(str(here / "ch39-charged-unification-decade.py"))
        charged = decade["charged"]
        native = charged["equal"]["native"]
        native["refresh_geometry"]()
        model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
        def levels(index):
            return charged["phase_spectra"](model, model["phases"](heights[index]), radius_text="1e-12")
        reference = levels(35)
        for index in indices:
            tables = [a + 12*b for a, b in zip(reference, levels(index))]
            roots = []
            def certify_small(masses, w, ell):
                seed = (w.mid().str(16, radius=False), ell.mid().str(16, radius=False))
                box = decade["branches"]["root_box"](masses, *seed, 117)
                enclosed = decade["branches"]["root_box"](masses, *seed, 117, refine=True)
                roots.append((enclosed[0], 1000*enclosed[1].exp()))
                return box
            _, covered = decade["classify"](tables, None, certify_small=certify_small)
            assert covered and len(roots) == 1
            w, scale = roots[0]
            assert scale.rad() < arb("1e7")
            print(index, "唯一交点的参数及能标（GeV）", w.str(12), scale.str(13), flush=True)


if __name__ == "__main__":
    verify()
