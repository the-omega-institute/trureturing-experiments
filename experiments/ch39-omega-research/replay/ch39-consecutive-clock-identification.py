"""用连续实际零点上的三辐边相位读数检验有限精度下的编号识别。"""
from flint import acb, arb, ctx


def verify():
    ctx.prec = 96
    omega = (1 - arb(804)/1734).acos() - (1 - arb(724)/1734).acos()
    first, last, target = 10855, 12092, 11430
    tolerance = arb(".006")
    # 以最大候选起点向后多取两枚，保证三点窗完整。
    zeros = acb.zeta_zeros(first, last - first + 3)
    values = [acb(0, omega * z.imag).exp() for z in zeros]
    base = values[target-first:target-first+3]
    chord = abs(base[1] - base[0])
    required_gap = (chord - 2*tolerance) / omega
    assert arb(".06228860345") < chord < arb(".06228860346")
    assert arb(".903") < required_gap < arb(".904")
    density = 2*(tolerance/2).asin()/arb.pi()
    assert arb(".00190986") < density < arb(".00190987")
    bounds = [(".00510918", ".00510920"), (".00843070", ".00843072"),
              (".00843070", ".00843072")]
    for length, (lo, hi) in enumerate(bounds, 1):
        distances = {}
        hits = []
        for n in range(first, last+1):
            if n == target:
                hits.append(n)
                continue
            parts = [abs(values[n-first+j] - base[j]) for j in range(length)]
            d = max(x.lower() for x in parts).union(max(x.upper() for x in parts))
            assert d < tolerance or d > tolerance
            if d < tolerance:
                hits.append(n)
            distances[n] = d
        best = min(distances, key=lambda n: float(distances[n]))
        assert all(distances[best] < d for n, d in distances.items() if n != best)
        assert best == 11162 and arb(lo) < distances[best] < arb(hi)
        assert hits == ([11028, 11162, 11430] if length == 1 else [11430])
        print("连续读数个数、命中起点、最近竞争起点、最大弦距",
              length, hits, best, distances[best].str(14))
    # 平移整数个周期，在首个钟的容差窗用零点计数定位候选。
    half = 2*(tolerance/2).asin()/omega
    period = 2*arb.pi()/omega
    height = zeros[target-first].imag
    for turns, expected, endpoint in [(14, 13327, ".003377"), (58, 19478, ".003504")]:
        center = height + turns*period
        a = int((center - half).zeta_nzeros().unique_fmpz())
        b = int((center + half).zeta_nzeros().unique_fmpz())
        assert a+1 == b == expected
        witness = [acb(0, omega*z.imag).exp() for z in acb.zeta_zeros(b, 3)]
        errors = [abs(x-y) for x, y in zip(witness, base, strict=True)]
        assert all(e < arb(endpoint) < tolerance for e in errors)
        print("窗外三连读数起点与三项弦距", b, [e.str(13) for e in errors])
    print("单点极限命中比例与相邻双点所需最低高度间距",
          density.str(15), required_gap.str(15))


if __name__ == "__main__":
    verify()
