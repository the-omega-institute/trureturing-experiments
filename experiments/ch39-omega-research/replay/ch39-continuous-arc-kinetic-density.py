"""原连续弧上任意共享局域动能测度的第四质量界。"""
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

root = Path(__file__).resolve().parent
rank = run_path(str(root/"ch39-three-site-kinetic-rank.py"))
model = rank["g"]


def verify():
    inner = rank["J"]
    outside = [i for i in range(len(model["V"])) if i not in inner]
    index = {i: k for k, i in enumerate(outside)}
    result = acb_mat(len(outside), len(outside))
    for i, k in index.items():
        result[k, k] = model["V"][i]
    clocks = 0
    for i, j, d, _ in model["edges"]:
        if d in (724, 804):
            assert i in index and j in inner
            clocks += 1
            continue
        for v in (i, j):
            if v in index:
                k = index[v]
                result[k,k] += 1
        if i in index and j in index:
            result[index[i],index[j]] -= 1
            result[index[j],index[i]] -= 1
    assert len(outside) == 16 and clocks == 12
    diagonal = [result[i,i].real for i in range(len(outside))]
    assert all(x > 0 for x in diagonal)
    c = arb(".49997")
    assert rank["p"]["negative_inertia"](result, diagonal, c) == 0
    assert (512*c).sqrt() > arb("15.999")
    arc = run_path(str(root/"ch39-continuum-arc-two-loop.py"))
    shell, _, _ = arc["equal"]["shell"]()
    flow = arc["equal"]["flow"]
    shifts = flow["mass_shifts"](flow["hull"]("-.251","-.249"), omit_down=True)
    for n in range(35,44):
        phases = shell["phases"](arc["acb"].zeta_zero(n).imag)
        top = arc["light_levels"](shell, phases)[-1].sqrt()
        for species, cap in zip((0,1,2,4), ("3.5",".9","8","3.5")):
            assert top*shifts[species].exp() < arb(cap)
    print("去三内站后任意联络的静态比较系数", c.str(7),
          "关闭右下型时第四质量的下界", (512*c).sqrt().str(14))
    for cap in ("3.5",".9","8","3.5"):
        print("局域动能测度相对右下型所需的倍率下界", (512*c/arb(cap)**2).str(12))


if __name__ == "__main__":
    verify()
