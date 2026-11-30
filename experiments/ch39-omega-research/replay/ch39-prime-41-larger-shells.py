"""用有限零点和在三个二十五点候选与十九点壳之间分离素数 41。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

here = Path(__file__).resolve().parent
finite = run_path(str(here/"ch39-finite-zero-two-loop-roots.py"))
selection = run_path(str(here/"ch39-prime-bands-minimum-diagonal-shell.py"))


def clock_pairs():
    clocks = []
    for u in (17, 23):
        sites, triples = selection["matches"](u, 25)
        radius_squared = 3*u*u
        def angle(d):
            return (1-arb(d)/(2*radius_squared)).acos()
        for reference, first, second in triples:
            clocks.append((sites, (angle(first)-angle(reference), angle(second)-angle(reference))))
    assert [sites for sites, _ in clocks] == [19, 25, 25, 25]
    return clocks


def verify():
    ctx.prec = 144
    clocks = clock_pairs()
    band = selection["prior"]["bands"]["prime_band"]
    # 最低阶声明针对增添一次指定原子的入带/缺带查询。
    for k in range(1, 9):
        discriminators = []
        for axis in (0, 1):
            supports = [set(band(k*w[axis])) for _, w in clocks]
            positive = supports[0].difference(*supports[1:])
            negative = set.intersection(*supports[1:])-supports[0]
            discriminators.extend((axis+1, atom, True) for atom in positive)
            discriminators.extend((axis+1, atom, False) for atom in negative)
        assert discriminators == ([(2, 41, True)] if k == 8 else [])
    frequencies = [8*w[1] for _, w in clocks]
    assert [set(band(f)) for f in frequencies] == [{41,43}, {43}, {43}, set()]

    order = 6
    start = arb(1)
    delay = arb.pi()/(arb(43)/41).log()
    centers = (start, start+delay)
    cutoff = arb(6000)
    count = int(cutoff.zeta_nzeros().unique_fmpz())
    totals = [[acb(0), acb(0)] for _ in clocks]
    for first in range(1, count+1, 128):
        for zero in acb.zeta_zeros(first, min(128, count-first+1)):
            height = zero.imag
            assert 0 < height < cutoff
            windows = [(finite["window"](height-t, order), finite["window"](height+t, order))
                       for t in centers]
            for freq, row in zip(frequencies, totals):
                phase = acb(0, height*freq).exp()
                for i, (plus, minus) in enumerate(windows):
                    row[i] += plus*phase + minus*phase.conjugate()
    error = sum(finite["omitted"](t, cutoff, order) for t in centers)/2
    threshold = arb("0.0002")
    for (sites, _), freq, row in zip(clocks, frequencies, totals):
        residual = [finite["nonprime"](t, freq, order)-total for t, total in zip(centers, row)]
        rotation = acb(0, -delay*(freq-arb(41).log())).exp()
        measure = abs((residual[0]+rotation*residual[1])/2)+arb(0, error.upper())
        if sites == 19:
            assert measure > arb(".00035") > threshold
        else:
            assert measure < arb(".00006") < threshold
        print("壳点数及有限零点 41 分离模", sites, measure.str(8, more=True))
    print("高度 6000 内正零点数", count, "每个读数模的尾界", error.str(8))


if __name__ == "__main__":
    verify()
