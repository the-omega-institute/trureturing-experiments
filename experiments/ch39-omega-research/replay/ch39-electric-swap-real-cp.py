"""用一个电磁标记和弱交换，将完整共轭配对夸克实迹中的 CP 判别降到六次。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

old = run_path(str(Path(__file__).with_name("ch39-horizontal-swap-quark-cp.py")))
model = old["load"]("two-zero-quark-window")
at = old["load"]("quadratic-gram-source")["at_zero"]
params = old["load"]("shell-commutator-next-zeros")


def certify_words():
    for k in range(1, 6):
        assert all(old["canonical"](word) == old["canonical"](word[::-1])
                   for word in product((0, 1), repeat=k))
    word = (0, 0, 1, 1, 0, 1)
    assert old["canonical"](word) != old["canonical"](word[::-1])
    assert old["canonical"](old["swapped"](word)) == old["canonical"](word[::-1])


def verify():
    ctx.prec = 384
    certify_words()
    adj = model["adj"]
    for n, m in params["PAIRS"]:
        up = at(model, -4, n)*model["K"]*arb(params["UP_SCALE"])
        down = at(model, 2, m)*model["K"]
        a, b = adj(up)*up, adj(down)*down
        first = (a**2*b**2*a*b).trace()
        second = (b**2*a**2*b*a).trace()
        assert second.overlaps(first.conjugate()) and not first.imag.contains(0)
        for order in (4, 6):
            z = acb(0, 2*arb.pi()/order).exp()
            def response(z):
                return (z**2*first+z.conjugate()*second).real/6
            odd = (response(z)-response(z.conjugate()))/2
            amplitude = abs(odd)
            formula = -(z**2-z.conjugate()).imag*first.imag/6
            assert odd.overlaps(formula) and amplitude > 0
            bits = 1
            while arb(2)**-bits >= amplitude:
                bits += 1
            assert arb(2)**-bits < amplitude and amplitude < arb(2)**(1-bits)
            print("上下谱、标记阶、反转半差和最低二进制小数位", n, m, order, odd.str(12), bits)


if __name__ == "__main__":
    verify()
