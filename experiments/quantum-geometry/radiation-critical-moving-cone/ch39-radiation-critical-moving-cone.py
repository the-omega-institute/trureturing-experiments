"""Actual scaled angular and moving cutoff replay for the outgoing cone."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from math import sqrt

import mpmath as mp
import numpy as np

ANNULAR_SHA = "7cf7e266bfaf4e2f979c6ef0e33738a236261592a3f0ddac1d33d91487fbc4b7"


def exact_identities():
    x, y, z1, z2, eps = map(Q, ("7/3", "2/7", "4/13", "-2/9", "1/17"))
    f = y*y-1
    I = z1*z1+2*z1*z2+3*z2*z2
    quartic = eps*eps*z1**4
    F = f+I+quartic
    FY = 2*y
    FZ = (2*z1+2*z2+4*eps*eps*z1**3,2*z1+6*z2)
    dot = z1*FZ[0]+z2*FZ[1]
    xdot = x**3*FY
    pdot = -x**3*(4*F-y*FY-dot)
    assert (pdot-y*xdot)/x == x*x*(-4*f-2*I)
    Bz = (z1+z2,z1+3*z2)
    assert Bz[0]*(2*Bz[1])+Bz[1]*(-2*Bz[0]) == 0
    assert -2*xdot/x**3 == -2*FY
    for omega in (Q(1,10), Q(1,10**6)):
        lam=eps*omega
        hb=eps*lam
        assert lam**3/hb == eps*omega**2
        assert lam**3/hb<=eps
    # The terminal-adjoint sign is plus damping. Integer complex entries
    # make the two finite scalar readouts exactly representable.
    C=np.array([[1,2+1j],[2-1j,3]],dtype=complex)
    D=np.array([[2,1],[1,2]],dtype=complex)
    b=np.array([[3,-1j],[1j,2]],dtype=complex)
    w=np.array([1+2j,3-1j])
    wp=(-1j*C+D)@w
    assert 2*np.vdot(w,b@wp).real == np.vdot(w,(1j*(C@b-b@C)+D@b+b@D)@w).real
    assert 2*np.vdot(w,wp).real == 2*np.vdot(w,D@w).real>0
    print("exact angular and rotation cancellation, radial velocity, Moyal scale, adjoint signs passed")


def smoothstep_down(value, low, high):
    if value<=low:
        return mp.mpf(1),mp.mpf(0)
    if value>=high:
        return mp.mpf(0),mp.mpf(0)
    u=(value-low)/(high-low)
    # Finite C^2 fixture for the sign calculation; the proof uses C^infty.
    return 1-10*u**3+15*u**4-6*u**5,-30*u*u*(1-u)**2/(high-low)


def actual_angular(rows, eps, omega, tau, X, Y, Z, rho):
    eps,omega,tau,X,Y,rho = map(mp.mpf,(eps,omega,tau,X,Y,rho))
    z1,z2=map(mp.mpf,Z)
    lam=eps*omega
    R=1/(eps*mp.sqrt(lam))

    def table(time):
        return rows.coefficients(eps**2*(1-omega*time))

    coefficients=table(tau)
    y=eps*Y
    # f and B and their derivatives in the shear chart.
    f,fy=rows.polynomial(coefficients,0,4,0,y,eps)
    f,fy=f/eps**2,fy/eps**2
    a,aY=rows.polynomial(coefficients,2,2,2,y,eps)
    b,bY=rows.polynomial(coefficients,2,2,1,y,eps)
    c,cY=rows.polynomial(coefficients,2,2,0,y,eps)
    assert a>0 and a*c-b*b/4>0
    I=a*z1*z1+b*z1*z2+c*z2*z2
    IY=aY*z1*z1+bY*z1*z2+cY*z2*z2
    BZ=(a*z1+b*z2/2,b*z1/2+c*z2)

    angular_degrees=defaultdict(lambda:[mp.mpf(0) for _ in range(4)])
    for (first,degree,power,long_momentum),co in coefficients.items():
        total=first+degree
        factor=co*R**(total-4)*eps**(long_momentum+first-2)
        zmono=z1**power*z2**(first-power)
        row=angular_degrees[total]
        row[0]+=factor*Y**long_momentum*zmono
        if long_momentum:
            row[1]+=factor*long_momentum*Y**(long_momentum-1)*zmono
        if power:
            row[2]+=factor*power*Y**long_momentum*z1**(power-1)*z2**(first-power)
        if power<first:
            row[3]+=factor*(first-power)*Y**long_momentum*z1**power*z2**(first-power-1)
    # Exact angular Hamiltonian field including cubic and lower rows.
    xdot=mp.mpf(0);ydot=mp.mpf(0);zdot=[mp.mpf(0),mp.mpf(0)]
    for degree,row in angular_degrees.items():
        F,FY,FZ1,FZ2=row
        xdot += X**(degree-1)*FY
        ydot += X**(degree-2)*(-degree*F+z1*FZ1+z2*FZ2)
        zdot[0]+=X**(degree-2)*(FZ2/eps-FY*z1)
        zdot[1]+=X**(degree-2)*(-FZ1/eps-FY*z2)
    rho_arg=eps*rho
    pure_at_root=lambda time: rows.polynomial(table(time),0,4,0,rho_arg)[0]/eps**2
    rho_fy=rows.polynomial(coefficients,0,4,0,rho_arg,eps)[1]/eps**2
    rho_prime=-mp.diff(pure_at_root,tau)/rho_fy
    def mixed_at_time(time):
        rows_at_time=table(time)
        return sum(rows.polynomial(rows_at_time,2,2,power,y)[0]*z1**power*z2**(2-power)
                   for power in range(3))
    I_time=mp.diff(mixed_at_time,tau)
    d=Y-rho
    E=d*d+I
    Edot=2*d*(ydot-rho_prime)+IY*ydot+2*(BZ[0]*zdot[0]+BZ[1]*zdot[1])+I_time
    elldot=-2*xdot/X**3
    return E,Edot,elldot


def sample_cutoff(rows,a,kappa):
    e_low,e_high=mp.mpf(".0002"),mp.mpf(".0015")
    ell_low,ell_high=mp.mpf(".00005"),mp.mpf(".0001")
    speed=mp.mpf(".04")
    terminal_tau=ell_high/speed
    max_Eratio=-mp.inf
    max_ellvelocity=-mp.inf
    min_moving=mp.inf
    angular_count=0
    radial_count=0
    for eps in (.001,.00025):
        for omega in (.01,1e-6):
            for tau in (mp.mpf(0),terminal_tau/4,terminal_tau/2,terminal_tau):
                rho=rows.root(eps,omega,tau,sqrt(kappa/a))
                for X in (100.,125.,500.,1e5):
                    for d in (-.04,-.02,-.01,0.,.01,.02,.04):
                        for Z in ((0.,0.),(.02,-.02),(.02,.02),(.01,.01)):
                            E,Edot,elldot=actual_angular(rows,eps,omega,tau,X,rho+d,Z,rho)
                            ar,arprime=smoothstep_down(mp.mpf(X)**-2+speed*tau,ell_low,ell_high)
                            aa,aaprime=smoothstep_down(E,e_low,e_high)
                            if ar>0 and aaprime<0:
                                angular_count+=1
                                max_Eratio=max(max_Eratio,Edot/(mp.mpf(X)**2*E))
                                assert Edot<0
                            if arprime<0 and aa>0:
                                radial_count+=1
                                max_ellvelocity=max(max_ellvelocity,elldot)
                                assert elldot+speed<0
                            beta=ar*aa
                            D_beta=arprime*(elldot+speed)*aa+ar*aaprime*Edot
                            M=2*beta*D_beta
                            min_moving=min(min_moving,M)
                            assert M>=-mp.mpf("1e-60")
                            if tau==terminal_tau:
                                assert beta==0
    assert angular_count>0 and radial_count>0
    print("actual angular transition count",angular_count,
          "largest E_dot/(X^2 E)",mp.nstr(max_Eratio,12))
    print("actual radial transition count",radial_count,
          "largest ell_dot",mp.nstr(max_ellvelocity,12),
          "smallest moving b derivative",mp.nstr(min_moving,12),
          "all terminal b zero")


def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    name="radiation-critical-high-radius-escape"
    parser.add_argument("--annular",type=Path,default=sibling/name/("ch39-"+name+".py"))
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
    sample_cutoff(rows,float(a),float(kappa))


if __name__=="__main__":
    main()
