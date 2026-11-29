"""以区间正定性检验两个连续动能系数范围内的基态三循环字符。"""
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

coulomb = run_path(str(Path(__file__).with_name("ch39-full-su3-quantum-coulomb.py")))
native = coulomb["native"]
sectors = coulomb["sectors"]
identity = acb_mat([[int(i == j) for j in range(9)] for i in range(9)])


def kinetic_diagonals(height, basis):
    orbital = []
    for charge in coulomb["charges"]:
        lap = native["shell"]["laplacian"](charge, height)
        modes = native["boundary_embedding"](lap)*basis
        applied = lap*modes
        energies = []
        for k in range(3):
            numerator = sum((modes[i,k].conjugate()*applied[i,k]).real for i in range(19))
            energies.append(numerator/sum(abs(modes[i,k])**2 for i in range(19)))
        orbital.append(energies)
    return [[sum(orbital[c][k] for c,k in enumerate(label)) for label in sector]
            for sector in sectors]


def shifted(matrix, diagonal, scale):
    result = acb_mat(matrix)
    for i, value in enumerate(diagonal):
        result[i,i] += scale*value
    return result


def positive(matrix):
    for size in range(1, 10):
        minor = acb_mat([[matrix[i,j] for j in range(size)] for i in range(size)])
        if not minor.det().real > 0:
            return False
    return True


def below_competitors(matrices, winner, vector):
    adjoint = vector.conjugate().transpose()
    energy = (adjoint*matrices[winner]*vector)[0,0].real/(adjoint*vector)[0,0].real
    return all(positive(M-energy*identity) for k,M in enumerate(matrices) if k != winner)


def cover(blocks, diagonals, winner, left, right, depth=0):
    middle = (left+right)/2
    matrix = shifted(blocks[winner], diagonals[winner], middle)
    seed = np.array([[complex(matrix[i,j]) for j in range(9)] for i in range(9)])
    vector = np.linalg.eigh(seed)[1][:,0]
    # 固定二进有理试探向量，球运算重新验证其瑞利商。
    vector = acb_mat([[acb(float(z.real), float(z.imag))] for z in vector])
    for scale in (left, right):
        matrices = [shifted(M,D,scale) for M,D in zip(blocks,diagonals)]
        if not below_competitors(matrices, winner, vector):
            assert depth < 12, (winner, left, right)
            cover(blocks, diagonals, winner, left, middle, depth+1)
            cover(blocks, diagonals, winner, middle, right, depth+1)
            return


def verify():
    ctx.prec = 160
    z = acb(-arb(1)/2, arb(3).sqrt()/2)
    basis = acb_mat([[z**(i*k) for k in range(3)] for i in range(3)])
    expected = "222222222211211111111121122112221"
    pure_index = sectors[0].index((0,0,0))
    pure = acb_mat([[int(i == pure_index)] for i in range(9)])
    for n, char in enumerate(expected, start=2346312):
        height = acb.zeta_zero(n).imag
        blocks = coulomb["full_blocks"](height, basis)
        diagonals = kinetic_diagonals(height, basis)
        cover(blocks, diagonals, int(char), arb(0), arb(1)/1000)
        cover(blocks, diagonals, 0, arb(1)/100, arb(1)/10)
        high = [shifted(M,D,arb(1)/10) for M,D in zip(blocks,diagonals)]
        assert below_competitors(high, 0, pure)
        assert all(value > diagonals[0][pure_index] for D in diagonals[1:] for value in D)
    changes = [2346312+i for i,(a,b) in enumerate(zip(expected,expected[1:])) if a != b]
    assert len(expected) == 33 and len(changes) == 9
    print("0 ≤ t ≤ 1/1000 的基态字符变化区间左编号", changes)
    print("t ≥ 1/100 时，33 枚实际零点处的基态全属字符 0。")


if __name__ == "__main__":
    verify()
