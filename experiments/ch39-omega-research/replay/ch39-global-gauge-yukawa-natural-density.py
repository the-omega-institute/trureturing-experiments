"""用最早的逐荷开启日程给两圈规范流作逐分量比较。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
square = run_path(str(ROOT/"ch39-actual-clock-square-roots.py"))
charged = square["charged"]
taylor = square["equal"]["taylor"]
flow = taylor["flow"]
pi = flow["pi"]


def coefficients():
    beta = [-v/(2*pi) for v in flow["sm"]["BETA"]]
    matrix = [[-v/(8*pi**2) for v in row] for row in flow["sm"]["B"]]
    return beta, matrix


def worst_schedule(floors, reference):
    shifts = [arb(0),arb(0),arb(3).log(),(arb(29)/16).log(),arb(0)]
    schedule = {}
    for i, row in enumerate(floors):
        mass_logs = [(x.log()/2-arb(32).log(),12) for x in row]
        mass_logs.extend((x,1) for x in reference[i])
        for level, count in mass_logs:
            # 向下截到二进格，保证阈值有理、可排序且开启早于真实阈值。
            tick = int(((8+level+shifts[i])*2**24).lower().floor().unique_fmpz())
            assert tick > 0
            if tick < 8*2**24:
                counts = schedule.setdefault(tick,[0]*5)
                counts[i] += count
    return sorted(schedule.items())


def lower_advance(values,duration,beta,matrix):
    steps=max(1,int((duration*256).upper().ceil().unique_fmpz()))
    dt=duration/steps
    for _ in range(steps):
        tube=[x-64*dt.upper() for x in values]
        assert all(x>1 for x in tube), tube
        slope=[b+sum(t.min(arb(0))/x for t,x in zip(row,tube))
               for b,row in zip(beta,matrix)]
        assert all(v > -64 for v in slope)
        values=[(x+dt*s).lower() for x,s in zip(values,slope)]
    return values


def certify(floors):
    ctx.prec = 288
    _, reference = square["geometry"](square["acb"].zeta_zero(35).imag)
    schedule = worst_schedule(floors, reference)
    lower_L = 12*arb(10).log()
    upper_L = 13*arb(10).log()
    beta, matrix = coefficients()
    # 在 A_j>3 的轨迹管上标准模型第一支递减，第二、三支递增。
    for i, row in enumerate(matrix):
        low = beta[i] + sum(x.min(arb(0)) for x in row)/3
        high = beta[i] + sum(x.max(arb(0)) for x in row)/3
        assert high < 0 if i==0 else low > 0
    edges = [taylor["advance"](flow["source"][:], L-8, beta, matrix, 64)
             for L in (lower_L,upper_L)]
    values = [x.min(y).lower() for x,y in zip(*edges)]
    # 纯标准模型前缀由原泰勒法认证。后八个时间单位采用逐分量下解。
    last = 0
    for tick, counts in schedule + [(8*2**24,[0]*5)]:
        values = lower_advance(values,arb(tick-last)/2**24,beta,matrix)
        for i, count in enumerate(counts):
            if not count:
                continue
            delta_b, delta_B = flow["species"][i]
            for j in range(3):
                beta[j] -= count*delta_b[j]/(2*pi)
                for k in range(3):
                    matrix[j][k] -= count*delta_B[j][k]/(8*pi**2)
        last=tick
    return values


def verify():
    tower = run_path(str(ROOT / "ch39-all-phase-light-tower-floor.py"))
    bands = tower["verify"]()
    floors = [[lo for lo, _ in bands[q]] for q in charged["charges"]]
    beta, matrix = coefficients()
    assert all(b + sum(x.max(arb(0)) for x in row) < 2
               for b, row in zip(beta, matrix))
    assert all(x < 58 for x in flow["source"]) and 13*arb(10).log() < 30
    assert all(b >= 0 for bs, _ in flow["species"] for b in bs)
    assert all(b >= 0 for _, matrix in flow["species"] for row in matrix for b in row)
    endpoint = certify(floors)
    assert all(value > bound for value, bound in zip(endpoint, (arb("3.90"), arb("5.26"), arb("3.32"))))
    print("全环面每支逆耦合全程在 (1,118)；末端分量下界", *(x.str(12) for x in endpoint))


if __name__ == "__main__":
    verify()
