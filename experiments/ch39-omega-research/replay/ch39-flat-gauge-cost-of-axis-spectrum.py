"""固定最小选轴物质谱在平坦参考联络上的横向弱规范二阶响应。"""

from itertools import product

from flint import arb, ctx


def responses(length, wave, masses):
    h = 2*arb.pi()/length
    cosine = [(j*h).cos() for j in range(length)]
    sine = [(j*h).sin() for j in range(length)]
    if 2*wave % length == 0:
        raise ValueError("本公式使用两个互异的 Fourier 旁带")
    d = 2*(1-cosine[wave])
    values = [arb(0) for _ in masses]
    zero_mode = []
    for x in masses:
        zero_mode.append(2*(2+d)/(length**4*x))
    for i,j,k,t in product(range(length),repeat=4):
        fifth = (-i-j-k-t)%length
        energy = 10-2*(cosine[i]+cosine[j]+cosine[k]+cosine[t]+cosine[fifth])
        shifted = 10-2*(cosine[i]+cosine[(j+wave)%length]+cosine[k]
                        +cosine[(t-wave)%length]+cosine[fifth])
        contact = cosine[i]+cosine[k]+d*cosine[fifth]
        re = sine[i]-sine[k]+(cosine[wave]-1)*sine[fifth]
        im = sine[wave]*sine[fifth]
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
