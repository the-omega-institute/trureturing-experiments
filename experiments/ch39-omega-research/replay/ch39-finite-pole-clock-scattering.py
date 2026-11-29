"""有限壳共振对 Kirchhoff 闭圈零点频窗的定量耦合门槛。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def mass_bound(shell):
    degrees = [arb(0) for _ in shell["mass"]]
    for i,j,w in shell["edges"]:
        degrees[i] += w/shell["mass"][i]
        degrees[j] += w/shell["mass"][j]
    largest = max(x.lower() for x in degrees).union(max(x.upper() for x in degrees))
    return (2*largest)**2


def verify():
    directory = Path(__file__).parent
    shell = run_path(str(directory / "ch39-three-spoke-visible-spectrum.py"))
    wave = run_path(str(directory / "ch39-kirchhoff-circle-spectrum.py"))
    state,count = wave["circle_spectrum"]()
    pi,eps = arb.pi(),arb(".005")
    bound = mass_bound(shell)
    assert arb("164.4008") < bound < arb("164.4009")
    print("各荷 H=DD* 的统一上界", bound.str(16))

    windows = {11430:("62.4705","62.4706"),11431:("91.1820","91.1822"),
               11432:("53.7932","53.7933")}
    for n,(low,high) in windows.items():
        h = acb.zeta_zero(n).imag
        start = h-eps
        assert count(h,eps) == 0
        _,angles = state(start)
        phases = []
        for angle,_ in angles:
            k = (angle/(2*pi)).floor().unique_fmpz()
            assert k is not None
            phases.append(angle-2*pi*k)
        smallest = min(x.lower() for x in phases).union(min(x.upper() for x in phases))
        assert 0 < smallest < pi
        strength = (2*(start-bound)*(smallest/2).tan()).sqrt()
        assert arb(low) < strength < arb(high)
        print(n, "窗口左端的最小正相位与最小耦合范数",smallest.str(13),strength.str(13))
        # 在这个传播本征态上用一个秩一被动通道，核对阈值可达。
        reaction = strength**2/(2*(start-bound))
        cayley = acb(1,-reaction)/acb(1,reaction)
        assert (cayley*acb(0,smallest).exp()).overlaps(acb(1))


if __name__ == "__main__":
    verify()
