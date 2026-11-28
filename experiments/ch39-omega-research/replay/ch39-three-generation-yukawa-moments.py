"""三代、零马约拉纳块的径向谱迹：三十六次的严格必要性与正质量反例。"""
from itertools import pairwise
from flint import arb, arb_mat, ctx

# 对十七个中心使用有理小数盒；每个中心附近的一次或两次跳跃见 events。
CENTERS = (
    "0.01065859637743183635594317821897725396783475119603893047902549",
    "0.02564899354627278108298709692893641706404976214038192049802465",
    "0.07446309083903417037095824428173547491318025972018035896788368",
    "0.10763635263054488774063987655858939676565527204452596108666130",
    "0.18928009308250805701094574087497044906532393397247011217988633",
    "0.23664450053760630308704481988025639810938932540580108176578395",
    "0.34125435221562016309038811121030454653700313128888069674147600",
    "0.39707806274270102410193416202762513889987627783618236656240870",
    "0.51196579277983342904075081198212271064766234318958971391038809",
    "0.56944975834038809934396430423173904095563527937064870674707011",
    "0.68045289362382324720142222410592624019089576157077659686470293",
    "0.73225208049301034331999714622650501296088242481025221661205412",
    "0.81682345592149375716317754919619347193686840108975144699471393",
    "0.88058650152946261303582451184209225750322266636924691997485282",
    "0.93175288137785068034078879075863070968693960008202340519825469",
    "0.96930979893461652744145801889281281208083116751487526741895903",
    "0.99227235722314350638255483354950298211062807371713110139380367",
)


def events(centers):
    groups = []
    offset = arb(1)/8192
    for j, c in enumerate(centers, start=1):
        sign = (-1)**j
        if j <= 12:
            groups.append([(c, 3*sign)])
        else:
            groups.append([(c-offset, sign), (c+offset, sign)])
    return groups


def moments(groups, degree):
    # 两个固定端点 0,1 的符号皆为 +1。对正次数，只有右端点贡献 1。
    return 1+sum(w*x**degree for group in groups for x, w in group)


def jacobian(groups):
    return arb_mat([[sum(w*k*x**(k-1) for x, w in group) for group in groups]
                    for k in range(1, 18)])


def verify():
    ctx.prec = 384
    center = [arb(v).mid() for v in CENTERS]
    radius = arb("1e-31")
    box = [v + arb(0, radius) for v in center]
    point, interval = events(center), events(box)
    atoms = [(arb(0), 1), *(item for group in interval for item in group), (arb(1), 1)]
    assert len(atoms) == 24 and all(a[0] < b[0] for a, b in pairwise(atoms))
    assert all(sum(w == k for _, w in atoms) == 6 for k in (-3, -1, 1, 3))
    inverse = jacobian(point).inv()
    c = arb_mat([[inverse[i, j].mid() for j in range(17)] for i in range(17)])
    identity = arb_mat([[int(i == j) for j in range(17)] for i in range(17)])
    residual = c*arb_mat([[moments(point, k)] for k in range(1, 18)])
    derivative = identity-c*jacobian(interval)
    assert all(abs(residual[i, 0]) < radius/2 for i in range(17))
    assert all(sum(abs(derivative[i, j]) for j in range(17)) < arb(1)/2 for i in range(17))
    assert not c.det().contains(0)
    delta = moments(interval, 18)
    assert delta > 0
    print("十七个矩方程共有盒内精确解；两谱的十八次幂和之差", delta.str(15))


if __name__ == "__main__":
    verify()
