"""在第 68–2000 枚中取离第 36 枚双钟最近的十枚，整窗认证各自根数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

decade = run_path(str(Path(__file__).with_name("ch39-charged-unification-decade.py")))
branches, charged = decade["branches"], decade["charged"]


def verify():
    model, _, _ = decade["equal"]["shell"]()
    ctx.prec = 80
    anchor = acb.zeta_zero(36).imag
    candidates = {1342,1649,1044,1550,1138,1863,236,92,760,1964}
    inside, outside = [], []
    for n in range(68,2001):
        displacement = model["phases"](acb.zeta_zero(n).imag-anchor)
        chords = [abs(v-1) for v in displacement.values()]
        bounds = max(v.lower() for v in chords).union(max(v.upper() for v in chords))
        (inside if n in candidates else outside).append(bounds)
    assert max(v.upper() for v in inside) < min(v.lower() for v in outside)
    centers = {236:("-.402443070","28.28389831"), 1138:("-.425272032","28.56983308"),
               1342:("-.443762234","28.77764667"), 1649:("-.419100887","28.49569335")}
    ctx.prec = 384
    ref = charged["spectra"](model,35)
    for h in sorted(candidates):
        target = charged["spectra"](model,h)
        tables = [r+12*t for r,t in zip(ref,target)]
        known = branches["root_box"](tables,*centers[h],117) if h in centers else None
        if known:
            w, ell = known
            assert arb("-.45") < w < arb("-.40") and arb("1e15") < 1000*ell.exp() < arb("1e16")
        _, contained = decade["classify"](tables,known)
        assert bool(contained) == (h in centers)
        print(h, "整个高能窗唯一交点 GeV" if known else "整个高能窗无解",
              (1000*known[1].exp()).str(9) if known else "", flush=True)


if __name__ == "__main__":
    verify()
