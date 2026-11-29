"""第39枚在两只钟同时选择非零动量时，检验单链平方项的角力矩。"""

from pathlib import Path
from runpy import run_path

from flint import arb

finite = run_path(str(Path(__file__).with_name("ch39-finite-clock-chain-correction.py")))


def verify():
    local = finite["local"]
    a, b, p, product, _, _ = local["torque"](39)
    axis = local["axis"]
    fifth_angle = 2*abs(p).asin()
    for length in range(15, 29):
        # 整个角区间的第五链单边最优动量为零。
        assert fifth_angle < arb.pi()/length
        phases = [2*j*arb.pi()/length for j in range(length//2+1)]
        target = (1, 0) if length == 15 else (1, 1)
        scores = {}
        for j, u in enumerate(phases):
            for k, v in enumerate(phases):
                sa, sb = u.sin(), v.sin()
                rad = (1-a*a)*sa**2 + (1-b*b)*sb**2 + 2*abs(p)*axis*sa*sb
                scores[j, k] = a*u.cos()+b*v.cos()+rad.nonnegative_part().sqrt()
        best = scores.pop(target)
        assert best > max(v.upper() for v in scores.values())
        if length == 15:
            continue
        u = phases[1]
        s = u.sin()
        rad = ((1-a*a)+(1-b*b)+2*abs(p)*axis)*s**2
        derivative = 2*abs(p)*s*s/rad.sqrt()
        reference = finite["top_half_trace"](a.acos(),length)+b
        gain = 2*(best-reference)
        assert gain > 0 and derivative > 0
        radial = 2*best-3-2*product*(1-axis*axis)
        residual = -2*(gain*4*product*axis+radial*derivative)
        assert arb("-.176") < residual < arb("-.1085")
        print(length, "原角一阶剩余斜率", residual.str(14))


if __name__ == "__main__":
    verify()
