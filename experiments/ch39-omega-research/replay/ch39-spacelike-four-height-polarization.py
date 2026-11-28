"""由十九站原矩阵检验四高度的类空 Dirac 真空极化斜率和有限动量误差。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

barrier = run_path(str(Path(__file__).with_name("ch39-four-height-field-trace-barrier.py")))


def slope_kernel(mass_squared, momentum_squared):
    """积分 z²/(M+pz)，其中 z=x(1-x)，0≤x≤1，p>0。"""
    p = momentum_squared
    root = (p / (p + 4 * mass_squared)).sqrt()
    integral = 4 * root.atanh() / (p * (p + 4 * mass_squared)).sqrt()
    return 1 / (6 * p) - mass_squared / p**2 + (mass_squared / p)**2 * integral


def verify():
    ctx.prec = 320
    heights, weights = barrier["four_height_weights"]()
    order = barrier["order"]
    laplacian = order["graph"]["laplacian"]
    coefficients = [a - 2 * b for a, b in zip(order["COLOR_WEAK"], order["HYPERCHARGE"])]
    high = arb(2)**32
    direct_at_zero = arb(0)
    at_zero = arb(0)
    at_one = arb(0)
    scaled_high = arb(0)
    log_moment = arb(0)
    error_bound = arb(0)
    for charge, coefficient in zip(order["CHARGES"], coefficients):
        for height, weight in zip(heights, weights):
            matrix = laplacian(charge, height)
            factor = coefficient * weight
            direct_at_zero += factor * matrix.inv().trace().real / 30
            levels = matrix.eig(algorithm="rump")
            assert len(levels) == 19 and all(x.imag.contains(0) for x in levels)
            for level in levels:
                mass_squared = level.real
                assert 0 < mass_squared < high
                at_zero += factor / (30 * mass_squared)
                at_one += factor * slope_kernel(mass_squared, arb(1))
                scaled_high += factor * high**3 * slope_kernel(mass_squared, high)
                log_moment -= 2 * factor * mass_squared**2 * mass_squared.log()
                error_bound += 4 / high * abs(factor) * mass_squared**3 * (1 + (high / mass_squared).log())
    assert at_zero.overlaps(direct_at_zero)
    assert at_zero > at_one > scaled_high / high**3 > 0
    assert abs(scaled_high - log_moment) < error_bound < log_moment
    assert arb("0.08630321757590") < at_zero < arb("0.08630321757593")
    assert arb("0.06459034023315") < at_one < arb("0.06459034023318")
    assert arb("210.66950810") < log_moment < arb("210.66950811")
    assert arb("210.66955302") < scaled_high < arb("210.66955304")
    assert error_bound < arb("0.021845")
    for name, value in (("零动量斜率", at_zero), ("单位动量平方斜率", at_one),
                        ("高动量缩放斜率", scaled_high), ("二阶对数矩", log_moment),
                        ("有限误差上界", error_bound)):
        print(name, value.str(15))


if __name__ == "__main__":
    verify()
