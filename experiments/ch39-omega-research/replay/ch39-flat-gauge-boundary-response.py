"""同一选轴谱的规范响应在周期、删常模与反周期边界间的比较。"""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx

flat = run_path(str(Path(__file__).with_name("ch39-flat-gauge-cost-of-axis-spectrum.py")))


def verify():
    ctx.prec = 160
    masses = [arb(".00000252018746129","1.1e-11"),arb(".51337302822341","1.1e-11")]
    counts = (92243,-230889)
    cases = [
        ("周期扣除常动量", (0,0,0,0), (-97,-60,-76,-84)),
        ("第一向反周期", (1,0,0,0), (148,16,-39,-60)),
        ("四向反周期", (1,1,1,1), (-8,-11,-51,-68)),
    ]
    for mode, twist, floors in cases:
        ratios = []
        for wave in range(1,5):
            values, _, wilson = flat["responses"](16,wave,masses,twist, omit_constant=True)
            diff = sum(w*v for v,w in zip(values,counts))/wilson
            ratios.append(diff)
        assert all(lo < val < lo+1 for lo,val in zip(floors,ratios))
        print(mode,"四个归一规范响应",[x.str(8) for x in ratios],flush=True)


if __name__ == "__main__":
    verify()
