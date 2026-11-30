"""核对左手记法下三个弱单态表示的四次 Chern 特征形式。"""
import sympy as sp


def verify():
    r, s, y = sp.symbols("r s y")
    colors = (r, s, -r-s)
    up = [c-4*y for c in colors]
    down = [c+2*y for c in colors]
    lepton = [6*y]
    assert len(lepton)-len(up)+len(down) == 1
    quartic = (sum(c*c for c in lepton)-sum(c*c for c in up)+sum(c*c for c in down))/2
    assert sp.expand(quartic) == 0
    print("虚表示秩一，三色与超荷曲率的四次形式完全相消")


if __name__ == "__main__":
    verify()
