"""无源内部网络静态消元的二端相消，以及十九端点的双窗排除。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx


def two_paths(gain):
    # Both branches contain two unit edges. Vertices 0,1 are retained.
    lap = acb_mat(4,4)
    for i,j,phase in ((0,2,1),(2,1,1),(0,3,1),(3,1,gain)):
        lap[i,i] += 1
        lap[j,j] += 1
        lap[i,j] -= phase
        lap[j,i] -= acb(phase).conjugate()
    def block(rows,columns):
        return acb_mat([[lap[i,j] for j in columns] for i in rows])
    keep,inside = (0,1),(2,3)
    B = block(keep,inside)
    return block(keep,keep)-B*block(inside,inside).inv()*B.conjugate().transpose()


def verify():
    ctx.prec = 224
    geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    _,_,dist,z = next(e for e in geo["edges"] if e[:2]==(0,7))
    assert dist==724
    neutral = two_paths(1)
    assert neutral == acb_mat([[1,-1],[-1,1]])
    for n,q,low,high in ((35,1,".46256734",".46256736"),
                         (11431,1,".38508896",".38508898"),
                         (2346312,3,".34240684",".34240686")):
        clock = geo["phases"](acb.zeta_zero(n).imag)[dist]
        gain = (z*clock)**q
        reduced = two_paths(gain)
        assert all(reduced[j,j].contains(1) and abs(reduced[j,j]-1)<arb("1e-40") for j in (0,1))
        assert (reduced[0,1]+(1+gain)/2).contains(0)
        crossing = abs(reduced[0,1])
        assert arb(low)<crossing<arb(high)
        # The small eigenvalue is retained by the full terminal response.
        assert 1-crossing > arb(".53") and crossing < arb(".685")
        print("实际零点、荷、端点传输模与最低本征值",n,q,crossing.str(12),(1-crossing).str(12))


if __name__=="__main__":
    verify()
