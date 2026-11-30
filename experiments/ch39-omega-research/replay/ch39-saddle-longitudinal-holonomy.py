"""单场剪切曲率在原纵向切片上的拉回、通量及分歧点密度。"""

from fractions import Fraction as Q


def determinant(row1, row2):
    return row1[0] * row2[1] - row1[1] * row2[0]


def check_slices():
    # 在归一化正交面积坐标中，h 的复导数为 x+iy；原切片上横向坐标恒定。
    for n in (-3, -1, 1, 2):
        for m in (-2, 0, 3):
            horizontal = m - Q(3, n)
            u, v = Q(2), Q(1, 5)
            assert horizontal + Q(3, n) == m
            for x, y in ((0, 0), (1, 0), (Q(1, 2), 2), (2, -1)):
                row1, row2 = (x, -y), (y, x)
                jac = x*x + y*y
                delta_slice = Q(determinant(row1, row2), n*n)
                flux = horizontal + n * delta_slice
                area = u + v * delta_slice
                assert flux == horizontal + Q(jac, n)
                assert area == u + v * Q(jac, n*n)
                if jac == 0:
                    assert flux / area == horizontal / u
            if m == 0:
                assert abs(horizontal / u) == Q(3, abs(n)) / u
                assert abs(horizontal / u) > Q(3, abs(n)) / (u + 3*v/(n*n))
                assert (horizontal + Q(6, n)) * horizontal < 0
    print("度三积分、切片密度与分歧点的面积下界均相符")


def check_branch():
    # h(z)=z³ 时，导数 3z² 给出的局部实面积乘子是 9|z|⁴。
    for x, y in ((0, 0), (Q(2, 3), Q(-1, 5)), (Q(-1, 7), Q(1, 9))):
        real, imag = 3 * (x*x - y*y), 6*x*y
        assert determinant((real, -imag), (imag, real)) == 9 * (x*x + y*y)**2
    print("全分歧局部模型的面积乘子为 9|z|⁴")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请去掉 -O 以检查精确断言。")
    check_slices()
    check_branch()
