"""三内站外的刚度比较及关闭右下型标量时的动能方向数下界。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

root = Path(__file__).resolve().parent
p = run_path(str(root / "ch39-refined-first-mass.py"))
ctx.prec = 256
g = p["model"]
J = {6, 7, 8}
lower = {1: ".8634", -4: ".4288", 6: ".5615", -3: ".4896"}

def exterior(scale, far, charge):
    """去掉接三内站的钟边及其游离中继，把剩余能量限制于三内站零值。"""
    original = [i for i in range(19) if i not in J]
    index = {i: k for k, i in enumerate(original)}
    A = acb_mat(22, 22)
    for i in original:
        A[index[i], index[i]] = g["V"][i]
    relay = len(original)
    for i, j, d, rotation in g["edges"]:
        if d in (724, 804):
            assert i in index and j in J
            continue
        steps = p["steps"](scale, d, d in far)
        middle = range(relay, relay + len(steps) - 1)
        relay += len(middle)
        path = (index.get(i), *middle, index.get(j))
        phase = rotation**charge
        for a, b, h in zip(path, path[1:], steps):
            if a is not None:
                A[a, a] += 1/h
            if b is not None:
                A[b, b] += 1/h
            if a is not None and b is not None:
                A[a, b] -= phase/h
                A[b, a] -= phase.conjugate()/h
            phase = acb(1)
    assert relay == A.nrows()
    return A

def inertia(A):
    return p["negative_inertia"](A, [arb(1)]*A.nrows(), arb(0))

def verify():
    for scale in (37257, 78597):
        for far in ((), (632,)):
            down = exterior(scale, far, 2)
            assert inertia(down) == 0
            for charge, bound in lower.items():
                assert inertia(exterior(scale, far, charge)-acb(arb(bound))*down) == 0

    flow = run_path(str(root / "ch39-affine-scale-two-loop.py"))
    w = flow["hull"]("-.251", "-.249")
    caps = ("3.5", ".9", "8", "3.5")
    light, _ = flow["actual_grids"](range(36, 44))
    shifts = flow["mass_shifts"](w, omit_down=True)
    base = 32*max(v.upper() for v in light).exp()
    for (charge, bound), tag, cap, floor in zip(lower.items(), (0, 1, 2, 4), caps,
                                               ("72.17", "542.08", "8.984", "40.92")):
        assert base*shifts[tag].exp() < arb(cap)
        ratio = 1024*Fraction(bound)/Fraction(cap)**2
        assert ratio >= Fraction(floor)
        print("六倍超荷", charge, "第四质量的共同动能下界", (32*arb(bound).sqrt()).str(12),
              "六个方向的动能比下界", str(ratio), flush=True)


if __name__ == "__main__":
    verify()
