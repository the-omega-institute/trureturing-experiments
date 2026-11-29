"""从真实零点的轻核站块读取无损跟踪需要的跨站作用下界。"""
from pathlib import Path
from runpy import run_path
from flint import arb, ctx


def verify():
    source = run_path(str(Path(__file__).with_name("ch39-cyclic-light-transport-volume.py")))
    ctx.prec = 192
    previous = source["enclose_window"](2346312)
    angle = arb(0)
    for step in range(1, 33):
        current = source["enclose_window"](2346312 + step)
        loss = source["mean_loss"](previous, current)
        assert 0 <= loss < 1
        angle += loss.sqrt().asin()
        previous = current
    assert angle > arb("1.92897")
    tolerant = angle - 63*(arb(1)/100).asin()
    assert tolerant > arb("1.29")
    print("逐窗精确保核与允许万分之一重态概率所需的跨站作用分别超过 1.92897 与 1.29。")



if __name__ == "__main__":
    verify()
