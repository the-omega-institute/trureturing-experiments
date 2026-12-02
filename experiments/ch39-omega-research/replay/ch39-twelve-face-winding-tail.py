"""任意绕数截止下，六个树级因子共同消失所需的高阶总权下界。"""

import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def verify(root):
    def load(topic):
        return run_path(str(root / f"ch39-{topic}.py"))

    shell = load("three-ray-chiral-boundary")
    action = load("mincut-global-winding")
    flavor = load("chiral-neutral-flavor-phase")
    angles = load("mincut-reference-ckm-action")
    ctx.prec = 256
    ref = (arb("-.01046"), arb("-.01046")-angles["reference_angles"](flavor)[0])
    triangle = action["terms"](shell)
    frequencies = ((1, 0), (0, 1), (1, -1))
    faces = sum(len(triangle[k]) for k in frequencies)
    assert faces == 96 and len(triangle[1, -1]) == 12
    assert all(n in (0, 1) for k in frequencies for _, n in triangle[k])
    certs = json.loads((root/"ch39-twelve-face-six-zero-prefix.json").read_text())
    cert, = (c for c in certs["separators"] if c["indices"] == list(range(1, 7)))
    norm = sum(map(abs, cert["readout"]))
    readout = [arb(v)/norm for v in cert["readout"]]
    gradient = [arb(v)/norm for v in cert["stationary"]]
    zeros = acb.zeta_zeros(1, 6)
    heights = [z.imag for z in zeros]
    assert len(heights) == 6 and heights[0] > 14 and all(z.real == arb(1)/2 for z in zeros)
    freq = shell["geo"]["b"] - shell["geo"]["a"]
    offset = shell["soft"]["point"]["study"]["offset"]
    deficits = [arb(23)/25 * arb(2)**-20 / (h**2 + offset) for h in heights]
    low, high = deficits[-1], deficits[0]
    assert 0 < low < high < 1
    comparisons = [(0, arb(i)/10**8, arb(j)/10**8, arb(c)/norm)
                   for i, j, c in cert["comparisons"]]
    # 两个势都取自实际高度。四个方向只通过相邻角的有限比较进入证书。
    step = arb("4e-13")
    for axis in range(2):
        at_low = (gradient[axis+2] + high*gradient[axis])/(high-low)
        at_high = gradient[axis]-at_low
        for background, v in enumerate((at_low, at_high)):
            if v == 0:
                continue
            assert v > 0 or v < 0
            peer = list(ref)
            peer[axis] -= step if v > 0 else -step
            comparisons.append((background, *peer, abs(v)/step))
    assert all(c >= 0 for _, _, _, c in comparisons)
    # 每圈读数模至多一，每个真空比较的模至多 2 乘带钟面数。
    penalty = 1 + 2*faces*sum(c for _, _, _, c in comparisons)
    scores = []
    for q in range(1, 106):
        bare = action["coeff"](triangle, q, arb(0))
        modes = [action["coeff"](triangle, q, deficit) for deficit in (low, high)]
        score = bare[2].real/12 * sum(a*(q*freq*h).cos() for a,h in zip(readout, heights, strict=True))
        for background, x, y, c in comparisons:
            mode = modes[background]
            score += c*(action["energy"](q, mode, *ref)-action["energy"](q, mode, x, y))
        scores.append(score)
    margin = min(scores)
    assert margin > arb(".005")
    tail_floor = margin/(penalty+margin)
    assert tail_floor > arb("7.4320e-24")
    print("有限差分步长、首105列余量和普适尾权下界", step.str(5), margin.str(14), tail_floor.str(14))


if __name__ == "__main__":
    verify(Path(__file__).resolve().parent)
