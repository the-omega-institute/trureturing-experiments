"""Actual critical adapted energy and moving logarithmic radius signs."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp

ANNULAR_SHA = "7cf7e266bfaf4e2f979c6ef0e33738a236261592a3f0ddac1d33d91487fbc4b7"


def exact_identities():
    a,kappa,X,P,Q1,Q2=map(Q,("2/3","5/7","2/9","7/4","1/5","9/7"))
    BQ=Q1*Q1+Q1*Q2+2*Q2*Q2
    p=X*P
    leading=a*X*X*P*P+X*X*BQ-kappa*X**4
    EX=2*a*X*P*P+2*X*BQ-4*kappa*X**3
    EP=2*a*X*X*P
    pdot=-p+P*EP-X*EX
    assert pdot==-p-2*X*X*BQ+4*kappa*X**4
    Rdot=-Q(1,2)+EP/X+2*a*pdot
    assert Rdot==-Q(1,2)-4*a*X*X*BQ+8*a*kappa*X**4

    for y,j in ((Q(-9,10),Q(1,20)),(Q(-1,2),Q(2,5)),
                (Q(3,2),Q(1,10)),(Q(1,3),Q(5,2))):
        e=y*y+j-1
        delta=y+1-j/2
        assert delta==((y+1)**2-e)/2
        ydot=4*(1-y*y)-2*j
        jdot=-4*y*j
        assert 2*y*ydot+jdot==-8*y*e
        assert 2*y*(y/2)+j==e+1

    eps=Q(1,81)
    h=eps*eps
    sqrt_eps=Q(1,9)
    for l in range(4):
        moyal=eps**-4*h**l*eps**(3-l)
        derivative_cost=sqrt_eps**(-l)
        assert moyal*derivative_cost<=eps**-1
    # Anti-Wick second-derivative costs in the scaled coordinates.
    assert eps**2*eps**-3==eps**-1
    assert eps*eps**-2==eps**-1
    print("exact logarithmic cancellation, angular derivative, and mixed Weyl powers passed")


class ActualScaled:
    def __init__(self, rows, a, kappa, epsilon):
        self.rows=rows
        self.a=mp.mpf(a)
        self.kappa=mp.mpf(kappa)
        self.eps=mp.mpf(epsilon)
        self.h=self.eps**2
        self.R=self.eps**mp.mpf("-1.5")
        self.coefficients=rows.coefficients(self.h)
        # Physical reverse derivative at fixed physical polynomial arguments.
        self.derivatives={}
        for key in self.coefficients:
            self.derivatives[key]=-mp.diff(
                lambda value:key_in(rows.coefficients(value),key),self.h)

    def evaluate(self,X,P,Q1,Q2):
        X,P,Q1,Q2=map(mp.mpf,(X,P,Q1,Q2))
        E=mp.mpf(0);D=mp.mpf(0)
        EX=mp.mpf(0);EP=mp.mpf(0);EQ1=mp.mpf(0);EQ2=mp.mpf(0)
        for key,co in self.coefficients.items():
            first,degree,power,momentum=key
            xpower=degree-momentum
            q2power=first-power
            factor=self.R**(first+degree-4)*self.eps**(first+momentum-2)
            mono=X**xpower*P**momentum*Q1**power*Q2**q2power
            c=co*factor
            E+=c*mono
            D+=self.h*self.derivatives[key]*factor*mono
            if xpower:
                EX+=c*xpower*X**(xpower-1)*P**momentum*Q1**power*Q2**q2power
            if momentum:
                EP+=c*momentum*X**xpower*P**(momentum-1)*Q1**power*Q2**q2power
            if power:
                EQ1+=c*power*X**xpower*P**momentum*Q1**(power-1)*Q2**q2power
            if q2power:
                EQ2+=c*q2power*X**xpower*P**momentum*Q1**power*Q2**(q2power-1)
        return E,D,EX,EP,EQ1,EQ2

    def at_angle(self,X,y,j,direction):
        X,y,j=map(mp.mpf,(X,y,j))
        rho=mp.sqrt(self.kappa/self.a)
        Y=y*rho
        z1,z2=map(mp.mpf,direction)
        argument=self.eps*Y
        def mixed(row,power):
            return self.rows.polynomial(row,2,2,power,argument,self.eps)
        A,AY=mixed(self.coefficients,2)
        B,BY=mixed(self.coefficients,1)
        C,CY=mixed(self.coefficients,0)
        assert A>0 and A*C-B*B/4>0
        norm=mp.sqrt(j*self.kappa/(A*z1*z1+B*z1*z2+C*z2*z2))
        z1*=norm;z2*=norm
        IY=AY*z1*z1+BY*z1*z2+CY*z2*z2
        BZ=(A*z1+B*z2/2,B*z1/2+C*z2)
        P,Q1,Q2=X*Y,X*z1,X*z2
        E,D,EX,EP,EQ1,EQ2=self.evaluate(X,P,Q1,Q2)
        Ydot=(-EX-Y*EP)/X
        Zdot=(EQ2/(self.eps*X)-z1*EP/X,
              -EQ1/(self.eps*X)-z2*EP/X)
        Idot=IY*Ydot+2*(BZ[0]*Zdot[0]+BZ[1]*Zdot[1])
        # Explicit variation from h scale and physical time-dependent B,
        # with Y and Z fixed only in the matrix derivative.
        Itime=sum(mixed(self.derivatives,power)[0]*z1**power*z2**(2-power)
                  for power in range(3))
        ydot=Ydot/rho+y/2
        jdot=Idot/self.kappa+j+self.h*Itime/self.kappa
        edot=2*y*ydot+jdot
        return E,D,EP/X,edot


def key_in(rows,key):
    return rows[key]


def theta_and_derivative(e,low,high):
    if e<=low:
        return mp.mpf(1),mp.mpf(0)
    if e>=high:
        return mp.mpf(0),mp.mpf(0)
    z=(e-low)/(high-low)
    return 1-10*z**3+15*z**4-6*z**5,-30*z*z*(1-z)**2/(high-low)


def replay(rows,a,kappa):
    e1,e2=mp.mpf(".65"),mp.mpf(".8")
    d=mp.mpf(".08")
    assert (1-d)**2>e2
    Cstar=mp.mpf("1.5")*kappa
    angles=(("-1.2","0"),("-1",".03"),("-.9",".03"),("-.5",".8"),
            ("-.45","1.5"),("-.3","1.65"),("-.2","1.75"),
            ("0","2"),("1","1"),("2","0"),("0","5"))
    greatest=-mp.inf
    min_positive=mp.inf
    count=0
    outer_count=0
    outer_ratio=-mp.inf
    for eps in (mp.mpf(".001"),mp.mpf(".00025")):
        actual=ActualScaled(rows,a,kappa,eps)
        for ys,js in angles:
            y,j=mp.mpf(ys),mp.mpf(js)
            e=y*y+j-1
            if e<=e2 and y>=-d:
                continue
            theta,thetaprime=theta_and_derivative(e,e1,e2)
            for X in (mp.mpf(10),mp.mpf(100),mp.mpf(10**5)):
                for direction in ((1.,.3),(-.3,1.)):
                    E,D,velocity,edot=actual.at_angle(X,y,j,direction)
                    adapted=E+Cstar*X**4*theta
                    deriv=-2*E+D+Cstar*X**4*((-3+4*velocity)*theta+thetaprime*edot)
                    assert adapted>0
                    assert deriv<0
                    if thetaprime<0:
                        assert edot>0 and velocity<0
                    count+=1
                    greatest=max(greatest,deriv/(kappa*X**4))
                    min_positive=min(min_positive,adapted/(kappa*X**4))
        # Pure X=0, and unbounded normalized angles. The derivative of
        # E0 has no angular correction outside the retained support.
        for X in (mp.mpf(0),mp.mpf(".001")):
            for p,q1,q2 in ((10,0,0),(0,10,1),(0,1,10),(10,5,-6)):
                P,Q1,Q2=(mp.mpf(v)/mp.sqrt(eps) for v in (p,q1,q2))
                E,D,*_=actual.evaluate(X,P,Q1,Q2)
                assert E>0 and -2*E+D<0
                outer_ratio=max(outer_ratio,D/E)
                outer_count+=1
    print("actual adapted energy negative derivative count",count,
          "max derivative/(kappa X^4)",mp.nstr(greatest,12),
          "min E/(kappa X^4)",mp.nstr(min_positive,12))
    print("actual degenerate-axis high-energy samples",outer_count,
          "max D0/E0",mp.nstr(outer_ratio,12))

    largest_Rdot=-mp.inf
    max_change=-mp.inf
    log_count=0
    for eps in (mp.mpf("1e-6"),mp.mpf("1e-8")):
        actual=ActualScaled(rows,a,kappa,eps)
        for ratio in (mp.mpf(10),mp.mpf(30),mp.mpf(100)):
            X=mp.sqrt(eps)*ratio
            assert X<=mp.mpf(".1")
            for p in (mp.mpf("-.5"),mp.mpf(".2"),mp.mpf(".8")):
                for q1,q2 in ((mp.mpf(".2"),mp.mpf("-.1")),
                              (mp.mpf("0"),mp.mpf("0"))):
                    P,Q1,Q2=p/X,q1/X,q2/X
                    E,D,EX,EP,*_=actual.evaluate(X,P,Q1,Q2)
                    Rdot=-mp.mpf(".5")+EP/X+2*a*(-p+P*EP-X*EX)
                    assert Rdot<-mp.mpf(".25")
                    largest_Rdot=max(largest_Rdot,Rdot)
                    max_change=max(max_change,Rdot+mp.mpf(".125"))
                    log_count+=1
    print("actual small-X unbounded-momentum logarithmic samples",log_count,
          "max R derivative",mp.nstr(largest_Rdot,12),
          "max moving-threshold derivative",mp.nstr(max_change,12))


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
        source=getattr(args,key)
        assert sha256(source.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(source))
    exact_identities()
    mp.mp.dps=85
    two,critical=evidence["two"],evidence["critical"]
    symbol=critical["actual_symbol"](two)
    tc,_,kappa,a,sheared=critical["threshold_and_shear"](symbol)
    assert kappa>0 and a>0
    rows=annular["ActualRows"](sheared,tc)
    replay(rows,a,kappa)


if __name__=="__main__":
    main()
