"""Explicit leading angular basin and actual moving escape-time cutoff."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import sqrt
from pathlib import Path
from runpy import run_path

import mpmath as mp

ANNULAR_SHA = "7cf7e266bfaf4e2f979c6ef0e33738a236261592a3f0ddac1d33d91487fbc4b7"


def exact_identities():
    cases = ((Q(-3,5),Q(1,4)),(Q(0),Q(1,2)),
             (Q(1),Q(0)),(Q(5),Q(1)),(Q(11),Q(9)))
    for y,j in cases:
        delta=y+1-j/2
        assert delta>0
        ydot=4*(1-y*y)-2*j
        jdot=-4*y*j
        deltadot=ydot-jdot/2
        assert deltadot==4*(1-y)*delta
        r=1/delta
        v=j*r
        u=r-Q(1,2)-v/2
        rdot=-r*r*deltadot
        vdot=jdot*r+j*rdot
        udot=rdot-vdot/2
        assert rdot==-8*r+4+2*v
        assert vdot==-4*v
        assert udot==-8*u
        assert 2*u*udot+2*v*vdot==-16*u*u-8*v*v
        assert Q(1,2)+v/2+u==r
        for q in (Q(0),Q(1,7),Q(2,3),Q(1)):
            p=Q(1,2)+v*q/2+u*q*q
            assert p==Q(1,2)*(1-q*q)+v*q*(1-q)/2+r*q*q
            assert p>0
            p_q=v/2+2*u*q
            Gp=vdot*q/2+udot*q*q
            assert Gp==-4*q*p_q
            assert rdot/p-r*Gp/p**2-4*y*r/p==-4*r*(1/p-q*p_q/p**2)
    for j in (Q(1,2),Q(2),Q(5)):
        y=j/2-1
        assert y+1-j/2==0
        assert -4*y*j==2*j*(2-j)
        assert 4*(1-y*y)-2*j==j*(2-j)
    print("exact affine separatrix, linearized flow coordinates, escape-time integrand identity passed")


def smoothstep_down(value,low,high):
    if value<=low:
        return mp.mpf(1),mp.mpf(0)
    if value>=high:
        return mp.mpf(0),mp.mpf(0)
    z=(value-low)/(high-low)
    return 1-10*z**3+15*z**4-6*z**5,-30*z*z*(1-z)**2/(high-low)


def escape_time(y,j,c):
    r=1/(y+1-j/2)
    v=j*r
    u=r-mp.mpf(".5")-v/2
    p=lambda q: mp.mpf(".5")+v*q/2+u*q*q
    integral=mp.quad(lambda q:1/p(q),[0,1])
    T=r*integral/(4*c)
    Tr=(integral-r*mp.quad(lambda q:q*q/p(q)**2,[0,1]))/(4*c)
    Tv=-r*mp.quad(lambda q:q*(1-q)/p(q)**2,[0,1])/(8*c)
    ry=-r*r
    rj=r*r/2
    vy=j*ry
    vj=r+j*rj
    Ty=Tr*ry+Tv*vy
    Tj=Tr*rj+Tv*vj
    assert T>0
    leading=c*((4*(1-y*y)-2*j)*Ty-4*y*j*Tj-4*y*T)
    assert abs(leading+1)<mp.mpf("1e-60")
    return r,v,u,T,Ty,Tj


def actual_field(rows,eps,omega,tau,X,y,j,a,kappa,direction):
    eps,omega,tau,X,y,j=map(mp.mpf,(eps,omega,tau,X,y,j))
    rho=mp.sqrt(kappa/a)
    Y=y*rho
    lam=eps*omega
    R=1/(eps*mp.sqrt(lam))

    def table(time):
        return rows.coefficients(eps**2*(1-omega*time))

    local=table(tau)
    argument=eps*Y
    A,AY=rows.polynomial(local,2,2,2,argument,eps)
    B,BY=rows.polynomial(local,2,2,1,argument,eps)
    C,CY=rows.polynomial(local,2,2,0,argument,eps)
    assert A>0 and A*C-B*B/4>0
    z1,z2=map(mp.mpf,direction)
    normalization=mp.sqrt(j*kappa/(A*z1*z1+B*z1*z2+C*z2*z2))
    z1*=normalization
    z2*=normalization
    IY=AY*z1*z1+BY*z1*z2+CY*z2*z2
    BZ=(A*z1+B*z2/2,B*z1/2+C*z2)
    # Full actual angular polynomial, including all lower monomials.
    groups=defaultdict(lambda:[mp.mpf(0) for _ in range(4)])
    for (first,degree,power,long_momentum),co in local.items():
        total=first+degree
        factor=co*R**(total-4)*eps**(long_momentum+first-2)
        row=groups[total]
        row[0]+=factor*Y**long_momentum*z1**power*z2**(first-power)
        if long_momentum:
            row[1]+=factor*long_momentum*Y**(long_momentum-1)*z1**power*z2**(first-power)
        if power:
            row[2]+=factor*power*Y**long_momentum*z1**(power-1)*z2**(first-power)
        if power<first:
            row[3]+=factor*(first-power)*Y**long_momentum*z1**power*z2**(first-power-1)

    Xdot=mp.mpf(0);Ydot=mp.mpf(0);Zdot=[mp.mpf(0),mp.mpf(0)]
    for degree,(F,FY,FZ1,FZ2) in groups.items():
        Xdot+=X**(degree-1)*FY
        Ydot+=X**(degree-2)*(-degree*F+z1*FZ1+z2*FZ2)
        Zdot[0]+=X**(degree-2)*(FZ2/eps-FY*z1)
        Zdot[1]+=X**(degree-2)*(-FZ1/eps-FY*z2)
    def mixed_at_time(time):
        current=table(time)
        return sum(rows.polynomial(current,2,2,power,argument)[0]*
                   z1**power*z2**(2-power) for power in range(3))
    Itime=mp.diff(mixed_at_time,tau)
    jdot=(IY*Ydot+2*(BZ[0]*Zdot[0]+BZ[1]*Zdot[1])+Itime)/kappa
    return Ydot/rho,jdot,-2*Xdot/X**3


def replay_actual(rows,a,kappa):
    c=mp.sqrt(a*kappa)
    points=(("-.5",".2"),("-.3",".4"),("0",".5"),("1","0"),
            ("2","1"),("5","0"),("8","1"),("-.1",".9"))
    points=[tuple(map(mp.mpf,point)) for point in points]
    angular_low,angular_high=mp.mpf("1"),mp.mpf("4")
    r_low,r_high=mp.mpf(".1"),mp.mpf(".2")
    rad_low,rad_high=mp.mpf(".0005"),mp.mpf(".001")
    speed=mp.mpf(".25")
    terminal=rad_high/speed
    min_time_sign=mp.inf
    max_time_sign=-mp.inf
    max_u_derivative=-mp.inf
    min_r_derivative=mp.inf
    inward_count=0
    turn_count=0
    for y,j in points:
        r,v,u,T,Ty,Tj=escape_time(y,j,c)
        H=u*u+v*v
        angle,angleprime=smoothstep_down(H,angular_low,angular_high)
        inverse_r,inverse_rprime=smoothstep_down(r,r_low,r_high)
        ar=1-inverse_r
        arprime=-inverse_rprime
        if y<0 and angle*ar>0:
            # The exact leading solution starts inward and then turns.
            q=mp.mpf(".01")
            rp=mp.mpf(".5")+v*q/2+u*q*q
            yp=(1+v*q/2)/rp-1
            assert yp>0
            inward_count+=1
        for eps in (.001,.00025):
            for omega in (.01,1e-6):
                for tau in (mp.mpf(0),terminal/2,terminal):
                    for X in (100.,250.,1e5):
                        for direction in ((1.,.3),(-.2,1.)):
                            yd,jd,elld=actual_field(rows,eps,omega,tau,X,y,j,a,kappa,direction)
                            rd=-r*r*(yd-jd/2)
                            vd=jd*r+j*rd
                            ud=rd-vd/2
                            Hd=2*u*ud+2*v*vd
                            ell=mp.mpf(X)**-2
                            Td=elld*T+ell*(Ty*yd+Tj*jd)
                            radial,radialprime=smoothstep_down(ell*T+speed*tau,rad_low,rad_high)
                            if radial*angle*ar>0:
                                min_time_sign=min(min_time_sign,Td)
                                max_time_sign=max(max_time_sign,Td)
                                assert Td<mp.mpf("-.5")
                                if y<0 and elld>0:
                                    turn_count+=1
                            if radial*ar>0 and angleprime<0:
                                max_u_derivative=max(max_u_derivative,Hd/(c*X*X))
                                assert Hd<0
                            if radial*angle>0 and arprime>0:
                                min_r_derivative=min(min_r_derivative,rd/(c*X*X))
                                assert rd>0
                            beta=radial*angle*ar
                            D_beta=(radialprime*(Td+speed)*angle*ar+
                                    radial*angleprime*Hd*ar+
                                    radial*angle*arprime*rd)
                            assert 2*beta*D_beta>=-mp.mpf("1e-60")
                            if tau==terminal:
                                assert beta==0
    assert inward_count>0 and turn_count>0
    assert mp.isfinite(max_u_derivative) and mp.isfinite(min_r_derivative)
    print("actual escape-time derivative range",mp.nstr(min_time_sign,12),mp.nstr(max_time_sign,12))
    print("actual active angular H derivative / (c X^2), maximum",mp.nstr(max_u_derivative,12))
    print("actual active lower-r derivative / (c X^2), minimum",mp.nstr(min_r_derivative,12))
    print("initially inward leading cases",inward_count,
          "actual active inward radial samples",turn_count,"all moving derivatives nonnegative")


def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    name="radiation-critical-high-radius-escape"
    parser.add_argument("--annular",type=Path,
                        default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--two",type=Path,
                        default=sibling/"radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    parser.add_argument("--critical",type=Path,
                        default=sibling/"radiation-coupled-critical-packets/ch39-radiation-coupled-critical-packets.py")
    args=parser.parse_args()
    assert sha256(args.annular.read_bytes()).hexdigest()==ANNULAR_SHA
    annular=run_path(str(args.annular))
    evidence={}
    for key,(_,digest) in annular["PINS"].items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(path))
    exact_identities()
    mp.mp.dps=85
    two,critical=evidence["two"],evidence["critical"]
    symbol=critical["actual_symbol"](two)
    tc,_,kappa,a,sheared=critical["threshold_and_shear"](symbol)
    assert kappa>0 and a>0
    rows=annular["ActualRows"](sheared,tc)
    replay_actual(rows,a,kappa)


if __name__=="__main__":
    main()
