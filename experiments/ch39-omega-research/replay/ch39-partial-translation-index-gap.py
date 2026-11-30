"""核对十三格扭角的有限隙界和两阶 Bloch 例子的逐扇区指数。"""
from flint import arb, ctx


def verify():
    ctx.prec = 160
    period = 13
    gap_limit = 2 * (arb.pi() / period).sin()
    assert arb(".47863") < gap_limit < arb(".47864")
    coordinate_steps = [[int(i == j) for i in range(4)] for j in range(4)]
    steps = [*coordinate_steps, [-1] * 4]
    for axis in range(4):
        assert sorted(v[axis] for v in steps) == [-1, 0, 0, 0, 1]

    shift = arb(3) / 4
    contributions = []
    for k in range(period):
        eigenvalue = shift - (2 * arb.pi() * k / period).cos()
        assert not eigenvalue.contains(0)
        contributions.append(int(eigenvalue < 0))
    assert [k for k, index in enumerate(contributions) if index] == [0, 1, 12]
    crossing = shift.acos()
    assert 2 * arb.pi() / period < crossing < 4 * arb.pi() / period
    print("五步中沿各轴恰有正反两步；隙阈值", gap_limit.str(14))
    print("二阶比较例十三个扇区的指数", contributions, "合计", sum(contributions))


if __name__ == "__main__":
    verify()
