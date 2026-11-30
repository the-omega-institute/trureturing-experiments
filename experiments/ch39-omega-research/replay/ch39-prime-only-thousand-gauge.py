"""在第 12001–13000 枚上由有限素数相位围住每个高度，再逐枚认证全高能窗。"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

here = Path(__file__).parent
hardy = run_path(str(here / "ch39-prime-hardy-gram-gauge.py"))


prime_z = partial(hardy["hardy"], order=48)
prime_sign = partial(hardy["sign"], order=48)


def count(t):
    n = t.zeta_nzeros().unique_fmpz()
    if n is None:
        raise ArithmeticError("端点零点计数未分离")
    return int(n)


def bracket(index):
    left_gram, right_gram = index-2, index-1
    left = arb.gram_point(left_gram).mid()
    right = arb.gram_point(right_gram).mid()
    while count(left) >= index:
        left_gram -= 1
        left = arb.gram_point(left_gram).mid()
    while count(right) < index:
        right_gram += 1
        right = arb.gram_point(right_gram).mid()
    while (count(left), count(right)) != (index-1, index):
        middle = ((left+right)/2).mid()
        if count(middle) < index:
            left = middle
        else:
            right = middle
    # 计数给出编号，有限和的变号保证唯一零点落在临界线上。
    za, zb = prime_z(left), prime_z(right)
    assert za*zb < 0
    a, b = left, right
    radius = arb("2e-21")
    for _ in range(12):
        # 割线只提议中心。以小盒两端的反号和已隔离的编号认证成功。
        if (zb-za).contains(0):
            break
        x = (b-zb*(b-a)/(zb-za)).mid()
        if not left < x < right:
            break
        if abs(x-b) < radius:
            lo, hi = x-radius, x+radius
            if left < lo < hi < right and prime_z(lo)*prime_z(hi) < 0:
                return lo.union(hi)
        a, za, b, zb = b, zb, x, prime_z(x)
    sa = prime_sign(left)
    while right-left > 2*radius:
        middle = ((left+right)/2).mid()
        if prime_sign(middle) == sa:
            left = middle
        else:
            right = middle
    return left.union(right)


def batch(bounds):
    ctx.prec = 384
    ref = bracket(35)
    def reference_only(index):
        assert index == 35
        return acb(arb(1)/2, ref)
    with patch.object(acb, "zeta_zero", reference_only), patch.object(acb, "zeta_zeros",
            side_effect=AssertionError("不读取目标零点表")):
        decade = run_path(str(here / "ch39-charged-unification-decade.py"))
        charged = decade["charged"]
        native = charged["equal"]["native"]
        native["refresh_geometry"]()
        model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
        def levels(t):
            return charged["phase_spectra"](model, model["phases"](t))
        reference = levels(ref)
        hits = []
        for index in range(*bounds):
            t = bracket(index)
            assert t.rad() < arb("2.01e-21")
            tables = [a + 12*b for a, b in zip(reference, levels(t))]
            def certify(masses, w, ell):
                seed = (w.mid().str(16, radius=False), ell.mid().str(16, radius=False))
                return decade["branches"]["root_box"](masses, *seed, 117)
            _, inside = decade["classify"](tables, None, certify_small=certify)
            if inside:
                hits.append(index)
        return hits


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    with ProcessPoolExecutor(max_workers=parser.parse_args().workers) as pool:
        chunks = [(start, start+20) for start in range(12001, 13001, 20)]
        hits = [n for block in pool.map(batch, chunks) for n in block]
    print("一千个素数侧认证高度的高能交点", len(hits), hits, flush=True)
