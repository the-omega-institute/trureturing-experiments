"""同一正双动量权重与有下界的四次势使五个匹配参数分别成为严格局部极小。"""
from pathlib import Path
from runpy import run_path

from flint import arb_mat

pair = run_path(str(Path(__file__).with_name("ch39-common-quadratic-vacuum.py")))
q = pair["q"]


def fit():
    heights = (1342,36,1138,1649,236)
    rows = pair["matched_rows"](heights,refine=True)
    coordinates, matrix, target, slopes = [], [], [], []
    width = q(".025")
    for w, parts in rows:
        z = (w+q(".423"))/width
        low, low_prime = pair["force_and_slope"](parts,q(".02"))
        high, high_prime = pair["force_and_slope"](parts,q("8"))
        coordinates.append(z)
        matrix.append([1,z,z**2,z**3,-low])
        target.append([high])
        slopes.append((low_prime,high_prime))
    # V'(w) = c0 + c1 z + c2 z² + c3 z³。最后一个未知量为低动量的共同权重。
    system, rhs = arb_mat(matrix), arb_mat(target)
    return system,rhs,heights,coordinates,slopes


def linear_readout(system, rhs, row):
    # 直接围住指定线性泛函，保留五个拟合参数的相关性。
    center = system.mid().inv()*rhs.mid()
    dual = system.transpose().solve(row.transpose())
    return (row*center+dual.transpose()*(rhs-system*center))[0,0]


def verify():
    system,rhs,heights,coordinates,slopes = fit()
    width = q(".025")
    solution = system.solve(rhs)
    c3, mass = solution[3,0], solution[4,0]
    assert q(".25") < mass < q(".32") and q(".10") < c3 < q(".12")
    print("低动量相对权重在 (.25,.32)，V' 的三次项系数在 (.10,.12)",flush=True)
    for height,z,(low_prime,high_prime) in zip(heights,coordinates,slopes):
        row = arb_mat([[0,1/width,2*z/width,3*z*z/width,-low_prime]])
        curvature = linear_readout(system,rhs,row)-high_prime
        assert q(".9") < curvature < q("1.8"), (height,curvature)
        print(height,"总曲率在 (.9,1.8)",flush=True)


if __name__ == "__main__":
    verify()
