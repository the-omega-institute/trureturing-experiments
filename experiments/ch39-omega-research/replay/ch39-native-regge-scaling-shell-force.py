"""两座等铰链谱四球的高斯权比及其对外格距的导数，精确符号适用于所有正尺度。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import arb, fmpz_poly

ROOT = Path(__file__).resolve().parent
if not (ROOT / "ch39-quaternion-low-masses.txt").is_file():
    run_path(str(ROOT / "ch39-quaternion-scalar-levels.py"), run_name="__main__")
previous = run_path(str(ROOT/"ch39-regge-equal-orders.py"))
first = ((0,1,2,4,6),(0,1,2,4,7),(0,1,2,7,9))
second = ((0,1,2,4,7),(0,1,2,4,8),(0,1,2,7,8))


def geometry():
    polys = []
    for path in (first,second):
        cells = previous["first"]
        for vertex,face in enumerate(path,8):
            cells = previous["moves"]["one_five"](cells,frozenset(face),vertex)
        orders = Counter(previous["moves"]["hinges"](cells).values())
        assert len(cells) == 28 and orders == {3:37,4:24,5:9,7:4}
        polys.append(previous["polynomial"](cells))
    a,b = polys
    common = a.gcd(b)
    p,r = a//common,b//common
    diff = p-r
    force = p*r.derivative()-p.derivative()*r
    x = fmpz_poly([0,1])
    assert [v.degree() for v in (common,p,r,diff,force)] == [5,23,23,17,39]
    assert diff.leading_coefficient() == 36 and force.leading_coefficient() == 216
    assert all(c>0 for poly in (p,r,diff,force) for c in poly.coeffs())
    assert all(c>=0 for poly in (36*r-x**6*diff,216*p*r-x**7*force) for c in poly.coeffs())
    print("铰链阶数直方图",dict(sorted(orders.items())),"W 常数与最高系数",force[0],force[39])
    return p,r,force


def shell_values(p, r, force, s):
    source = previous["sibling"]
    evaluate = source["evaluate"]
    def value(x):
        return (evaluate(p-r,x)/evaluate(r,x)).log1p()/2
    ratio, slope = arb(0),arb(0)
    assert len(source["gauge"]["xs"]) == 18
    for e in source["gauge"]["xs"]:
        low = s*(e.lower()/(1+source["beta"]*(e.lower()+10))).lower()
        high = s*(e.upper()/source["G"]).upper()
        ratio += value(high).lower().union(value(low).upper())
        samples = []
        for i in range(64):
            x = (low+(high-low)*i/64).union(low+(high-low)*(i+1)/64)
            samples.append(x*evaluate(force,x)/(evaluate(p,x)*evaluate(r,x)))
        slope += min(v.lower() for v in samples).union(max(v.upper() for v in samples))
    d = source["original_d"]
    tail = (arb(20)/9000**6+270*(3/d)**6*arb(12)/11)/s**6
    return ratio+arb(0).union(18*tail),slope+arb(0).union(216*tail)


def verify():
    old_p, old_r = previous["p"], previous["r"]
    old_force = old_p*old_r.derivative()-old_p.derivative()*old_r
    assert old_force[0] < 0 < old_force.leading_coefficient()
    p,r,w = geometry()
    one, slope = shell_values(p,r,w,1)
    four, _ = shell_values(p,r,w,4)
    assert arb(".0014487") < one < arb(".0015605")
    assert arb(".0058090") < slope < arb(".0061948")
    assert arb(".000026736") < four < arb(".000031295") < one
    for label,v in (("aM*=1 的整塔对数权比",one),("负对数格距导数",slope),
                    ("格距加倍后的整塔对数权比",four)):
        print(label, v.lower().str(15), v.upper().str(15))


if __name__ == "__main__":
    verify()
