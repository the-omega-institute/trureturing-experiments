"""截断有符号零点和的双钟反演。总窗权给正余量，41带只需判一个符号。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

inversion = run_path(str(Path(__file__).with_name("ch39-rh-prime-two-clock-inversion.py")))
gw = inversion["gw"]
ranks = ((0,5),(1,3),(0,8),(1,7),(0,9),(1,8))


def arch(T, freq):
    kernel, density, integrate = (gw["window"][k] for k in ("kernel","density","integrate"))
    real = integrate(lambda v,i: density(v,i)*(kernel(freq+v)+kernel(freq-v))*(T*v).cos())
    imag = integrate(lambda v,i: density(v,i)*(kernel(freq-v)-kernel(freq+v))*(T*v).sin())
    return acb(real,imag)


def partial_sums(centers, omega, cutoff):
    count = int(cutoff.zeta_nzeros().unique_fmpz())
    masses = [arb(0) for _ in centers]
    sums = [[acb(0)]*len(ranks) for _ in centers]
    a = gw["window"]["a"]
    for start in range(1,count+1,128):
        for zero in acb.zeta_zeros(start,min(128,count-start+1)):
            t = zero.imag
            assert 0 < t < cutoff
            clocks = [acb(0,t*w).exp() for w in omega]
            phases = [clocks[j]**k for j,k in ranks]
            for i,T in enumerate(centers):
                plus, minus = (a*(t-T)).sinc()**4,(a*(t+T)).sinc()**4
                masses[i] += plus+minus
                for k,z in enumerate(phases):
                    sums[i][k] += plus*z+minus*z.conjugate()
    return count, masses, sums


def angle(z):
    return acb(0,z.arg()).exp()


def recover(T, delay, omega, bands, sums, shifted, tail, shifted_tail):
    residual = [arch(T,k*omega[j])-v for (j,k),v in zip(ranks,sums)]
    errors = [(tail/next(iter(bands[j][k-1].values()))[1]).asin() for j,k in ranks[:5]]
    shift_gap, weak_weight = bands[1][7][41]
    shifted_residual = arch(T+delay,8*omega[1])-shifted[-1]
    isolated = (residual[-1]+acb(0,-delay*shift_gap).exp()*shifted_residual)/2
    weak_error = errors[4]+((tail+shifted_tail)/(2*weak_weight)).asin()
    A = angle(residual[1])**3*angle(residual[0]).conjugate()**2
    U = angle(residual[2])*angle(residual[3]).conjugate()
    measured = angle(residual[4])*angle(isolated).conjugate()
    error_a,error_u = 3*errors[1]+2*errors[0],errors[2]+errors[3]
    error_v = (error_a+error_u)/2
    # V²=U/A。两平方根相隔半周，较弱的41项只用来判别符号。
    tip = acb(0,(U*A.conjugate()).arg()/2).exp()
    alignment = (measured*tip.conjugate()).real
    assert weak_error+error_v < arb.pi()/2 and not alignment.contains(0)
    sign = 1 if alignment > 0 else -1
    tip *= sign
    z1,z2 = U**8*tip.conjugate()**7,A**4*U**5
    return (z1,z2),((7*error_a+9*error_u)/2,4*error_a+5*error_u),weak_error


def verify():
    model = inversion["pair"]["charged"]["equal"]["shell"]()[0]
    bands = inversion["band_table"](model)
    omega = [model["theta"](k)-model["theta"](244) for k in (724,804)]
    ctx.prec = 100
    delay = arb.pi()/(arb(43)/41).log()
    heights = (35,36,8359)
    centers = [acb.zeta_zero(h).imag for h in heights]
    all_centers = centers+[t+delay for t in centers]
    count,masses,sums = partial_sums(all_centers,omega,arb(12000))
    tails = [(gw["window"]["denominator"](t)-m).upper() for t,m in zip(all_centers,masses)]
    assert count == 12519 and all(x > 0 for x in tails)
    for i,(h,t) in enumerate(zip(heights,centers)):
        j = len(centers)+i
        estimates,errors,weak = recover(t,delay,omega,bands,sums[i],sums[j],tails[i],tails[j])
        direct = model["phases"](t)
        assert all(abs(z-direct[k]) < error for z,k,error in zip(estimates,(724,804),errors))
        assert errors[0] < (arb(".01530") if h==8359 else arb(".000858"))
        assert errors[1] < (arb(".01726") if h==8359 else arb(".000968"))
        print(h,count,"尾质量",tails[i].str(7),"41判断角误差",weak.str(6),
              "两钟角误差上界",[x.str(8) for x in errors],flush=True)


if __name__ == "__main__":
    verify()
