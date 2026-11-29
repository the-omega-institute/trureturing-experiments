"""检验整数量子电通量中逐边钟相位的酉变换，以及三循环实结构的重数。"""
from collections import Counter
from itertools import product


def inner(exponents, phases):
    return sum(x*y for x,y in zip(exponents, phases)) % 8


def verify():
    # 三站环的有限 Z/8 规范链，两种可动粒子分别携带荷 +1、−1。
    # 电表象中每条边用其整数表示编号，全部相位用八次根的指数表示。
    phases = (1,3,2)
    states = set()
    for plus,minus in product(range(3), repeat=2):
        for flux in product(range(8), repeat=3):
            if all((flux[i]-flux[i-1]-int(plus==i)+int(minus==i)) % 8 == 0
                   for i in range(3)):
                states.add((plus,minus,flux))
    assert len(states) == 72
    moves = Counter()
    for plus,minus,flux in states:
        for charge,site in ((1,plus),(-1,minus)):
            for direction in (-1,1):
                target = (site+direction) % 3
                edge = site if direction == 1 else target
                moved = list(flux)
                moved[edge] = (moved[edge]-direction*charge) % 8
                next_state = (target,minus,tuple(moved)) if charge==1 else (plus,target,tuple(moved))
                assert next_state in states
                # 酉对角共轭可逐项消去外加输运相位。
                assert (inner(moved, phases)-inner(flux, phases) + direction*charge*phases[edge]) % 8 == 0
                moves[charge,direction] += 1
        loop = tuple((n+1) % 8 for n in flux)
        assert (plus,minus,loop) in states
        assert (inner(loop, phases)-inner(flux, phases)) % 8 == sum(phases) % 8
    assert set(moves.values()) == {len(states)} and len(moves) == 4
    # 在一个三轨道的实正则表示上，实对称循环矩阵由首行 (a,b,b) 决定。
    # 全一向量及和为零的二维子空间逐项给出两种能量。
    for a,b in product(range(-2,3), repeat=2):
        matrix = [[a if i==j else b for j in range(3)] for i in range(3)]
        for vector,energy in (((1,1,1),a+2*b),((1,-1,0),a-b),((0,1,-1),a-b)):
            assert [sum(x*y for x,y in zip(row,vector)) for row in matrix] == [energy*x for x in vector]
    print("有限规范环 72 个物理态的全部 288 个跃迁验证逐边相位消去，面项保留总通量。")
    print("三轨道实对称循环矩阵在两个共轭字符上能量相等。")


if __name__ == "__main__":
    verify()
