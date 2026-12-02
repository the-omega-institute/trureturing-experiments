"""Repeated binary interference between the path identity and a genuine two-clock triangle."""
from flint import arb
from fractions import Fraction
from math import comb
from flint import arb_mat
from shell_physical_flavor import cp_fourier
C=arb(816)/arb(667443).sqrt()
up=[91523392902452,-91143526741350,-6115759418,-223792]
charm=[97695580352502,78143873795638,6754972068,396001]
def moments(n,contrast,limit):
    # Coefficients of (1 + contrast cos phi)^n, including their normalization.
    p=[arb(1)]
    for _ in range(n):
        nxt=[arb(0)]*(len(p)+2)
        for i,x in enumerate(p):
            nxt[i]+=x*contrast/2;nxt[i+1]+=x;nxt[i+2]+=x*contrast/2
        p=nxt
    return [p[n+j]/p[n] if j<=n else arb(0) for j in range(limit+1)]
def rms(m,row,err):
    x=sum(y*z for y,z in zip(row,m))/10**17
    return (x+arb(0,err)).sqrt()
if __name__=='__main__':
    J=cp_fourier()
    # Chebyshev coefficients of the cubic approximation, as integers / 10^17.
    a,b,c=up[1:]
    assert b<0 and c<0 and a+4*abs(b)+9*abs(c)<0
    rows=[]
    for n in (19,88,89):
        m=moments(n,C,n)
        u=rms(m,up,'1.14e-16');v=rms(m,charm,'7.24e-17')
        signed=J[0]+2*sum(z*w for z,w in zip(J[1:],m[1:]))
        rows.append((u,v,signed))
        print('consecutive accepts',n,'up',u.str(14),'charm',v.str(14),'signed CP',signed.str(15))
    assert rows[1][0]>arb('.003733') and rows[2][0]<arb('.003731')
    # The next-step passing probability p maps a posterior from n to n+1.
    m88=moments(88,C,88); pass_ratio=(1+C*m88[1])/2
    mix=arb(1)/2
    # Stop after 88 attempts with probability 1/2, otherwise require the 89th success.
    accepted89=(1-mix)*pass_ratio/(mix+(1-mix)*pass_ratio)
    u=((1-accepted89)*rows[1][0]**2+accepted89*rows[2][0]**2).sqrt()
    v=((1-accepted89)*rows[1][1]**2+accepted89*rows[2][1]**2).sqrt()
    j=(1-accepted89)*rows[1][2]+accepted89*rows[2][2]
    print('equal prior stopping',accepted89.str(13),u.str(14),v.str(14),j.str(15))
    assert arb('.003731')<u<arb('.003733') and arb('.04182')<v<arb('.04184') and j<arb('.00003079')
    # Absolute acceptance before observing any outcomes, uniform flavor angle.
    def prior_accept(n):
        z=[arb(1)]
        for _ in range(n):
            nxt=[arb(0)]*(len(z)+2)
            for i,t in enumerate(z):
                nxt[i]+=t*C/4;nxt[i+1]+=t/2;nxt[i+2]+=t*C/4
            z=nxt
        return z[n]
    p88,p89=prior_accept(88),prior_accept(89)
    assert (p89/p88-pass_ratio).contains(0)
    print('total prior accept chance',((p88+p89)/2).str(16))
