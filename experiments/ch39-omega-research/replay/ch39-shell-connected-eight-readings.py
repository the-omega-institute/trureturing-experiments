"""用完整静态逆协方差的有序谱区间计算九味八高度匹配。"""

from functools import cache
from itertools import combinations, product
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

second = run_path(str(Path(__file__).with_name("ch39-shell-covariance-second-order.py")))
prior = second["prior"]
model = second["model"]


@cache
def kernel(scale, zero, far):
    return (*model["density_kernel"](scale, zero, far), second["second_order"](scale, zero, far))


def determinant(rows, augmented):
    # 按三个费米列展开，每一个三阶子式都能逐行提出同一个阈值和双差。
    total = arb(0)
    for indices in combinations(range(len(rows)), 3):
        selected = [rows[i] for i in indices]
        remaining = [row for i, row in enumerate(rows) if i not in indices]
        drift = prod(row[1] for row in selected)
        fermion = arb_mat([row[2] for row in selected]).det()
        other = arb_mat([row[0]+([row[3]] if augmented else []) for row in remaining]).det()
        # 三个费米列从零起算为3、4、5，列下标和为偶数。
        total += (-1)**sum(indices)*drift*fermion*other
    return total


def mass_error(coupling):
    rho = arb("2.7")*coupling**3/(1-arb(".042")*coupling**2)
    return rho/(2*(1-rho))


def approximate_spectrum(coupling, scale, zero, far):
    a, diagonal, k = kernel(scale, zero, far)
    b = a-coupling**2*k
    for i, d in enumerate(diagonal):
        b[i, i] += coupling*d
    spectral = b.eig(multiple=True)
    assert all(v.imag.contains(0) and v.real > 0 for v in spectral)
    return sorted((v.real for v in spectral), key=lambda v:float(v.mid()))


def matching(coupling):
    error = arb(0, mass_error(coupling).upper())

    @cache
    def masses(scale, zero, far):
        return [v.log()/2+error for v in approximate_spectrum(coupling, scale, zero, far)[:10]]

    large_cache = {}
    for small, large in product(*prior["options"]):
        rows = list(model["model"]["matching_rows"](small, large, range(36, 44),
                    prior["crossing"]["prefix_matrices"](), large_cache, masses, factor_fermion=True))
        basis = determinant(rows[:6], False)
        dets = [determinant(rows[:6]+[r], True) for r in rows[6:]]
        yield (small, large), basis, dets


def certify_interval():
    lower, upper = arb("23.5e-9"), arb("24e-9")
    center, width = (upper+lower)/2, (upper-lower)/2
    count = 12
    radius = arb(".001")
    norm_k = arb(".042")
    movement = radius/4+(radius+2*center)*norm_k*radius
    # 去除 D 的标量平移后检验单根隔离，并记录实中心的阈值次序。
    for scale, zero in product((37257, 78597), range(35, 44)):
        _, diagonal, _ = kernel(scale, zero, ())
        vals = approximate_spectrum(center, scale, zero, ())
        spread = max(diagonal)-min(diagonal)
        assert 1 < vals[0] and vals[8] < 16 and vals[9] > 100000
        assert all(v-u > radius*spread+2*radius*(radius+2*center)*norm_k
                   for u, v in zip(vals[:9], vals[1:10]))

    def quadratic_rows(q):
        def masses(scale, zero, far):
            return [v.log()/2 for v in approximate_spectrum(q, scale, zero, far)[:10]]
        return list(model["model"]["matching_rows"]((), (), range(36, 44),
                    prior["crossing"]["prefix_matrices"](), {}, masses, factor_fermion=True))

    samples = [quadratic_rows(center+width*(arb.pi()*(2*j+1)/(2*count)).cos())
               for j in range(count)]
    # 与真实静态对数质量的逐元距离由相对白化误差给出。
    epsilon = mass_error(upper)
    # 同一个复运行界也适用于任意逐个改变对数质量的复方向。
    log_radius = arb(".001")
    complex_movement = arb(".003")
    assert movement < complex_movement
    assert log_radius < complex_movement/(2*(1-complex_movement))
    prior["crossing"]["complex_bound"](complex_movement)
    rg = model["model"]["rg"]
    normalization = 32*arb.pi()**3
    factor_bound = 4*max(rg["d"])/(rg["loop"]*arb(".85")**2*normalization)
    scalar_bound = 36/(arb(".85")*normalization)
    bounds = [scalar_bound]*3+[arb(72)]+[factor_bound]*3+[arb(1000)]
    errors = [v*epsilon/(log_radius-epsilon) for v in bounds]
    errors[3] = 36*epsilon
    table = []
    for i in range(8):
        values = [r[i][0]+[r[i][1]]+r[i][2]+[r[i][3]] for r in samples]
        row = []
        for vals, limit, error in zip(zip(*values), bounds, errors):
            coeffs = [sum(v*(arb.pi()*k*(2*j+1)/(2*count)).cos() for j, v in enumerate(vals))
                      *(2 if k else 1)/count for k in range(count)]
            tail = 2*limit*radius/(radius-width)*(width/(2*(radius-width)))**count
            row.append((coeffs, arb(0, (tail+error).upper())))
        table.append(row)
    base_lower, upper_42, ratios = [], [], []
    for j in range(64):
        theta = arb.pi()*arb(j).union(j+1)/64
        cosines = [(k*theta).cos() for k in range(count)]
        rows = []
        for row in table:
            v = [sum(a*b for a, b in zip(coeffs, cosines))+err for coeffs, err in row]
            rows.append((v[:3], v[3], v[4:7], v[7]))
        base = determinant(rows[:6], False)
        hold = determinant(rows[:7], True)
        base_lower.append(base.lower())
        upper_42.append(hold.upper())
        assert base > 0 and hold < 0
        ratios.append(-(hold/base).upper())
    assert min(ratios) > arb("3.7e-12")
    print("完整静态谱在小窗的基下界、第42枚行列式上界", min(base_lower), max(upper_42),
          min(ratios), flush=True)


def verify():
    certify_interval()
    for numerator in (47, 48):
        output = list(matching(arb(numerator)/(2*10**9)))
        both = [mesh for mesh, _, ds in output if all(v.contains(0) for v in ds)]
        assert len(output) == 32 and not both
        assert output[0][0] == ((), ())
        assert (output[0][2][1] < 0 if numerator == 47 else output[0][2][1] > 0)
        print(numerator, "尚未排除的网格数", len(both),
              "两壳均取近端的基、留出行列式", output[0][1], *output[0][2], flush=True)


if __name__ == "__main__":
    verify()
