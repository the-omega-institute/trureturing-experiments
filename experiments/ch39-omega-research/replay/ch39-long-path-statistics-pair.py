"""同一质量在单胞相消的两种空间接线对有限周期格的可测角力矩。"""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

source = run_path(str(Path(__file__).with_name("ch39-five-link-gaussian-torque.py")))
local = source["local"]


def pair_responses(length, mass_squared):
    # 两种长路分别将第一或第二个正向跳跃沿 e1,e3 继续两步。
    u,v,dv,w,dw = source["coefficients"]()
    phases = [2*j*arb.pi()/length for j in range(length)]
    co = [phi.cos() for phi in phases]
    si = [phi.sin() for phi in phases]
    result = [arb(0),arb(0),arb(0)]
    for i,j,k,t in product(range(length),repeat=4):
        last = (-i-j-k-t)%length
        for m,(h1,h2) in enumerate(((i,j),((2*i+k)%length,j),(i,(i+j+k)%length))):
            s1, s2, s5 = si[h1]-si[k], si[h2]-si[t], si[last]
            a = 10+mass_squared-2*(u[0]*(co[h1]+co[k])+v[0]*(co[h2]+co[t])+w[0]*co[last])
            da = -2*dw[0]*co[last]
            vec = [2*(u[b]*s1+v[b]*s2+w[b]*s5) for b in (1,2,3)]
            deriv = [2*(dv[b]*s2+dw[b]*s5) for b in (1,2,3)]
            det = a*a-sum(x*x for x in vec)
            assert det > 0
            result[m] += (2*a*da-2*sum(x*y for x,y in zip(vec,deriv)))/det
    return [(r-result[0])/length**4 for r in result[1:]]


def verify():
    mass_squared = arb(1)/10
    columns = [pair_responses(n,mass_squared) for n in (13,16)]
    matrix = arb_mat(columns)
    raw = matrix.solve(arb_mat([[0],[source["required"](16)]]))
    assert -233702 < raw[0,0] < -233701 and -103445 < raw[1,0] < -103444
    assert columns[0][0] > 0 and columns[0][1] < 0
    print("两条三步长路的十三点和十六点每胞响应", [[v.str(13) for v in row] for row in columns])
    print("跨两格的有符号配对数", [v.str(15) for v in raw])


if __name__ == "__main__":
    verify()
