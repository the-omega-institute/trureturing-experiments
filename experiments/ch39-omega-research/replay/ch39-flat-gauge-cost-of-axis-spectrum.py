"""固定最小选轴物质谱在平坦参考联络上的横向弱规范二阶响应。"""

from itertools import product

from flint import arb, ctx


def responses(length, wave, masses, twist=(0,0,0,0), omit_constant=False):
    h = 2*arb.pi()/length
    cosine = [(j*h).cos() for j in range(length)]
    sine = [(j*h).sin() for j in range(length)]
    if len(twist) != 4 or any(t not in (0,1) for t in twist):
        raise ValueError("每一向的物质边界选择为周期或反周期")
    phases = [h*j/2 for j in range(2*length)]
    co = [t.cos() for t in phases]
    si = [t.sin() for t in phases]
    if 2*wave % length == 0:
        raise ValueError("本公式使用两个互异的 Fourier 旁带")
    d = 2*(1-cosine[wave])
    values = [arb(0) for _ in masses]
    zero_mode = []
    for x in masses:
        zero_mode.append(arb(0) if any(twist) else 2*(2+d)/(length**4*x))
    for i,j,k,t in product(range(length),repeat=4):
        if omit_constant and not any(twist) and i == j == k == t == 0:
            continue
        i,j,k,t = (2*v+m for v,m in zip((i,j,k,t),twist))
        fifth = (-i-j-k-t)%(2*length)
        energy = 10-2*(co[i]+co[j]+co[k]+co[t]+co[fifth])
        shifted = 10-2*(co[i]+co[(j+2*wave)%(2*length)]+co[k]
                        +co[(t-2*wave)%(2*length)]+co[fifth])
        contact = co[i]+co[k]+d*co[fifth]
        re = si[i]-si[k]+(cosine[wave]-1)*si[fifth]
        im = sine[wave]*si[fifth]
        coupling = re*re+im*im
        assert energy+masses[0] > 0 and shifted+masses[0] > 0
        for index,x in enumerate(masses):
            values[index] += (contact-2*coupling/(x+shifted))/(x+energy)
    return [2*z/length**4 for z in values],zero_mode,d*(2+d)


def verify():
    ctx.prec = 160
    masses = [arb(".00000252018746129","1.1e-11"),arb(".51337302822341","1.1e-11")]
    ratios = []
    for wave in (1,2,3,4):
        values, zero, wilson = responses(16,wave,masses)
        induced = 92243*values[0]-230889*values[1]
        fraction = 92243*zero[0]/induced
        ratios.append(induced/wilson)
        assert arb(".999") < fraction < arb("1.001")
        print(wave,"裸方环二阶读数、物质与裸刚度比、轻场零动量贡献比例",
              wilson.str(12),(induced/wilson).str(12),fraction.str(12),flush=True)

    assert ratios[0]-ratios[-1] > 6778000
    assert all(a>b for a,b in zip(ratios,ratios[1:]))


if __name__ == "__main__":
    verify()
