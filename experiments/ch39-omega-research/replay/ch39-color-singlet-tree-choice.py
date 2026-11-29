"""同一极点两棵保持三循环的输运树，比较全局色单态像的广义基态。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

base = run_path(str(Path(__file__).with_name("ch39-color-singlet-coulomb-spectrum.py")))
shell = base["shell"]


def detour(height):
    sites = shell["geo"]["sites"]
    rotation = [sites.index((y,z,x)) for x,y,z in sites]
    pole = shell["soft"]["pole"]
    edges = {(i,j):length for i,j,length,_ in shell["geo"]["edges"]}
    targets = shell["boundary_sites"]()
    original = set(range(19))-{pole}
    assert all(tuple(sorted((pole,i))) in edges for i in original)
    transport = [acb(1)]*19
    lap = shell["laplacian"](1,height)
    start,via = 8,0
    for _ in range(3):
        assert start in targets and via not in targets and via != pole
        assert edges[tuple(sorted((start,via)))] == 804
        # m[via,start] 的相位将起点的色纤维搬到中间站，末步辐边相位为一。
        transport[start] = -lap[via,start]
        start,via = rotation[start],rotation[via]
    assert (start,via) == (8,0)
    return transport


def certify_path_rank():
    first,last = (acb.zeta_zero(n).imag for n in (2346312,2346344))
    omega = abs(shell["geo"]["phases"].__globals__["b"])
    speed = (arb(3).sqrt()*arb("11.2")/3+arb(9**2+4**2+5**2).sqrt()*omega).upper()
    def cover(index,panels):
        radius = ((last-first)/(2*panels)).upper()
        h = first+(last-first)*(2*index+1)/(2*panels)
        phases = detour(h)
        frames = []
        for charge in base["charges"]:
            frame = base["local"]["light_basis"](h,charge)[1]
            for i in shell["boundary_sites"]():
                factor = phases[i]**charge
                for k in range(3):
                    frame[i,k] *= factor
            frames.append(frame)
        for k in range(3):
            matrix = acb_mat([[f[i,k] for f in frames] for i in range(19)])
            gram = matrix.conjugate().transpose()*matrix
            for j in range(3):
                gram[j,j] -= (arb(".001")+speed*radius)**2
            if any(not acb_mat([[gram[i,j] for j in range(m)] for i in range(m)]).det().real > 0
                   for m in (1,2,3)):
                assert panels < 2**19
                return cover(2*index,2*panels)+cover(2*index+1,2*panels)
        return 1
    return sum(cover(i,1024) for i in range(1024))


def verify():
    ctx.prec = 192
    print("绕行树全带的合并标架最小奇异值大于 0.001，覆盖子区间",certify_path_rank(),flush=True)
    winners = []
    for n in range(2346312,2346345):
        height = acb.zeta_zero(n).imag
        blocks = base["singlet_blocks"](height,detour(height))
        energies = [base["certified_level"](G,H) for G,H in blocks]
        winner = min(range(3),key=lambda k:energies[k].upper())
        assert all(energies[winner] < energies[k] for k in range(3) if k != winner)
        winners.append(winner)
    expected = "112202010111010210021222022212222"
    assert winners == [int(x) for x in expected]
    print("边界绕一步后的基态字符",winners)
    print("端点换字符的区间", [2346312+i for i in range(32) if winners[i]!=winners[i+1]])


if __name__ == "__main__":
    verify()
