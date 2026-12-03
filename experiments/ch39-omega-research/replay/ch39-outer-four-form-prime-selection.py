"""Certify the unique monotone label prior near the stable outer crossing using RH harmonic bounds."""
import json
from math import isqrt
from pathlib import Path

from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent
K=10_000_000
HARMONICS=16
N=2852211511


def certify():
    ctx.prec,ctx.threads=160,1
    prior=json.loads((HERE/"ch39-outer-four-form-stable-crossing.json").read_bytes())
    if prior["ordinal"]!=N:
        raise ValueError("source ordinal")
    angle=arb(prior["angle_nanoturns"])/10**9
    pi=arb.pi()
    gamma=acb.zeta_zero(N).imag
    if not 1000<gamma<2*10**9:
        raise ArithmeticError("RH frequency range")
    phase=pi*angle
    arm=acb(-2*phase.sin()**2,(2*phase).sin())/(arb(29)/21/20000000)
    s=abs(arm)
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    rotations=[arm*z for z in (acb(1),omega,omega.conjugate())]
    def partition(p):
        z=acb(0,gamma*arb(p).log()).exp()
        return sum(m*((z*r).real).exp() for m,r in zip((7,6,6),rotations))/19
    target=partition(2)
    free=partition(5)
    if not free>target:
        raise ArithmeticError("free redistribution witness")
    # Uniform bound on every weighted harmonic Q_j(x)/theta(x), x >= K.
    H=arb(2*10**9*HARMONICS)
    x=arb(K)
    width=arb("0.14")
    a=1+width
    mass=9+(H+2).log()/2
    integral=2*(96+3*(H+2).log())
    error=x.log()**2/(8*pi*x.sqrt())
    shifted=a.sqrt()*(a*x).log()**2/(8*pi*x.sqrt())
    c=((a**(arb(3)/2)+1)*4*mass/(3*width*x.sqrt())
       +(a**(arb(5)/4)+1)*integral/(width*x**(arb(3)/4))
       +(a*a+1)/(width*1000**2)+width+shifted+3*error)/(1-error)
    countK=664579
    deficit=1-x*(1-error)/(x.log()*countK)
    moment=c+(1-c)*deficit
    peak=(7*s.exp()+12*(-s/2).exp())/19
    bess=s.bessel_i(0)
    remainder=2*(s*arb(1).cosh()-HARMONICS-1).exp()/(1-(-arb(1)).exp())
    tail=bess+moment*(peak-bess)+remainder
    if not (0<c<1 and 0<deficit<1 and tail<target):
        raise ArithmeticError("Fourier tail separation")
    sieve=bytearray([1])*(K+1)
    for q in range(2,isqrt(K)+1):
        if sieve[q]:
            sieve[q*q::q]=bytes((K-q*q)//q+1)
    count=0
    total=arb(0)
    finite_cap=None
    at=None
    for p in range(2,K+1):
        if not sieve[p]:
            continue
        count+=1
        total+=partition(p)
        if count>=2:
            upper=(total/count).upper()
            if finite_cap is None or upper>finite_cap:
                at,finite_cap=p,upper
    if count!=countK or not target>finite_cap:
        raise ArithmeticError(("finite prefix competition",at,finite_cap))
    competitor=max(finite_cap,tail.upper())
    energy_gap=(arb(29)/21/20000000**2)*(target/competitor).log()
    return dict(ordinal=N,unique_prior={"2":1},prime_count=count,prime_ceiling=K,harmonics=HARMONICS,
                unrestricted_prime_five_lower=free.lower().str(17),
                weighted_harmonic_cap=c.upper().str(17),unweighted_harmonic_cap=moment.upper().str(17),
                long_prefix_partition_cap=tail.upper().str(17),finite_prefix_partition_cap=finite_cap.str(17),
                largest_finite_upper_at=at,pure_two_partition_lower=target.lower().str(17),
                other_prefix_energy_gap_lower=energy_gap.lower().str(17))


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
