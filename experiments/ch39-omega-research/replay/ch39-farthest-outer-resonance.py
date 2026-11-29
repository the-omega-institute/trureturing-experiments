"""一个局域增益及一对最远外站同时达到三枚零点频窗的共同范数下界。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def eigenangle_sum(unitary):
    # I-U 的厄米部正定时，所有顺序 Schur 枢轴均在右半平面。
    n = unitary.nrows()
    matrix = [[int(i==j)-unitary[i,j] for j in range(n)] for i in range(n)]
    total = n*arb.pi()
    for k in range(n):
        pivot = matrix[k][k]
        assert pivot.real > 0
        total += 2*pivot.arg()
        for i in range(k+1,n):
            multiplier = matrix[i][k]/pivot
            for j in range(k+1,n):
                matrix[i][j] -= multiplier*matrix[k][j]
    return total


def verify():
    directory = Path(__file__).parent
    shell = run_path(str(directory/"ch39-three-spoke-visible-spectrum.py"))
    mass = run_path(str(directory/"ch39-finite-pole-clock-scattering.py"))["mass_bound"](shell)
    wave = run_path(str(directory/"ch39-kirchhoff-circle-spectrum.py"))
    state,_ = wave["circle_spectrum"]()
    pi,eps = arb.pi(),arb(".005")
    t0 = acb.zeta_zero(11431).imag-eps
    phase = pi*(t0+arb(".5"))
    turns = (phase/pi).floor().unique_fmpz()
    assert turns is not None
    phi = phase - pi*turns
    gain2 = 2*(t0-mass)*(phi/2).tan()
    assert arb("91.18210002") < gain2.sqrt() < arb("91.18210004")

    def endpoint(t,selected):
        short,_ = state(t)
        bonds,unitary = wave["propagation_matrix"](short,t)
        k = gain2/(2*(t-mass))
        factor = acb(1,-k)/acb(1,k)
        for j,(a,b) in enumerate(bonds):
            if min(a,b) in selected:
                for i in range(len(bonds)):
                    unitary[i,j] *= factor
        return eigenangle_sum(unitary),2*k.atan()

    def count(n,selected):
        h = acb.zeta_zero(n).imag
        first,eta1 = endpoint(h-eps,selected)
        last,eta2 = endpoint(h+eps,selected)
        v = 36*eps+(first-last+6*len(selected)*(eta1-eta2))/(2*pi)
        result = v.unique_fmpz()
        assert result is not None and result >= 0
        return int(result)

    sites = shell["sites"]
    hits = []
    for a,b in combinations(range(6),2):
        d = sum((x-y)**2 for x,y in zip(sites[a],sites[b],strict=True))
        left,right = (count(n,(a,b)) for n in (11430,11432))
        assert bool(left and right) == (d == 1568)
        if left and right:
            hits.append((a,b))
    assert hits == [(0,5),(1,4),(2,3)]
    print("中央窗校准的同一增益及同时命中三窗的全部外站对",gain2.sqrt().str(15),hits)
    for n,k in [(11427,1),(11428,0),(11429,0),(11433,0),(11434,0),(11435,2),
                (964890,0),(27804036,0)]:
        assert count(n,(0,5)) == k
        print("冻结后检验",n,"窗内模数",k)


if __name__ == "__main__":
    verify()
