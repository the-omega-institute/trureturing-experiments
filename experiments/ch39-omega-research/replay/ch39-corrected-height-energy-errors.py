"""比较留出窗口中同一编号的交点能标，对每种估计重新认证全窗与根盒。"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

height = run_path(str(Path(__file__).with_name("ch39-first-prime-height-correction.py")))
charged, decade = height["charged"], height["decade"]
indices = (11062, 11198, 11325, 11397, 11461, 11661, 11733, 11797, 11870, 11998)


def scale_at(model, reference, t):
    target = charged["phase_spectra"](model, model["phases"](t), radius_text="1e-12")
    tables = [a + 12*b for a, b in zip(reference, target)]
    scales = []

    def certify(levels, w, ell):
        seed = (w.mid().str(16, radius=False), ell.mid().str(16, radius=False))
        box = decade["branches"]["root_box"](levels, *seed, 117)
        _, length = decade["branches"]["root_box"](levels, *seed, 117, refine=True)
        scales.append(1000*length.exp())
        return box

    _, covered = decade["classify"](tables, None, certify_small=certify)
    assert bool(covered) == bool(scales) and len(scales) <= 1
    return scales[0] if scales else None


def compare(h):
    ctx.prec = 384
    model = charged["equal"]["shell"]()[0]
    reference = charged["spectra"](model, 35, radius_text="1e-12")
    t = acb.zeta_zero(h).imag
    g = height["control"]["smooth"](h)
    estimate = height["corrected"](h, height["leading"])
    actual, smooth, corrected = (scale_at(model, reference, x) for x in (t, g, estimate))
    assert actual is not None and corrected is not None
    assert (smooth is None) == (h in (11461, 11870))
    rel = 100*(corrected/actual - 1)
    print(h, "实际能标", (actual/arb("1e15")).str(9), "修正能标",
          (corrected/arb("1e15")).str(9), "修正、平滑相对误差（%）", rel.str(7),
          (100*(smooth/actual - 1)).str(7) if smooth is not None else "无根", flush=True)


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    with ProcessPoolExecutor(max_workers=parser.parse_args().workers) as pool:
        list(pool.map(compare, indices))
