"""固定最少整数谱之后，在两个标定点上的曲率和另外两枚零点的斜率。"""

from pathlib import Path
from runpy import run_path

from flint import arb

root = Path(__file__).with_name("ch39-five-link-gaussian-holdout.py")
source = run_path(str(root))
anchors = run_path(str(root.with_name("ch39-two-zero-clock-torque-jump.py")))


def verify():
    masses = [arb(".00000252018746129","1.1e-11"),arb(".51337302822341","1.1e-11")]
    counts = (92243,-230889)
    for n, two_moving in ((54382,False),(6448,True),(19583,True),(39,True)):
        if n != 39:
            anchors["branch"](n,(1,1) if two_moving else (1,0))
        slope, curvature = source["field_derivatives"](16,n,masses,counts,True)
        base = source["background"](16,n,two_moving)
        slope += base[1]
        curvature += 2*base[2]
        p2 = source["local"]["torque"](n)[3]
        threshold = 32-curvature/(2*p2)
        if n in (54382,6448):
            assert slope.contains(0) and curvature < 0
            lo = 833 if n == 54382 else 891
            assert lo < threshold < lo+1
        elif n == 19583:
            assert arb(".01675168") < slope < arb(".01675173")
        else:
            assert arb("-.253591") < slope < arb("-.253589")
        print(n,"固定场谱斜率、曲率、正曲率的刚度门槛",
              slope.str(10),curvature.str(12),(32-curvature/(2*p2)).str(12),flush=True)


if __name__ == "__main__":
    verify()
