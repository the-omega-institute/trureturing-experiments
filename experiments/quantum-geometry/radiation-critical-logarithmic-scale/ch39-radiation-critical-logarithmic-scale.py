"""Actual divided transverse action and weighted tangent diagnostic."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from math import log, exp

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}

def exact_checks():
    # Representative rational exponent conditions; the theorem needs only
    # existence of a sufficiently small nu for its actual bounds.
    C0,A,nu=Q(2),Q(7),Q(1,500)
    delta,mu=2*A*nu,4*C0*nu
    assert 4*C0*nu<1 and 3*C0*nu<Q(1,2)
    assert delta<Q(1,2) and 6*delta+mu<1
    gamma=2-mu-6*delta
    assert gamma>1 and 1-2*delta>0
    assert gamma/2>0
    # Adapted transverse angle derivative: weighting cancels x².
    x,rho,omega=Q(13),Q(2,7),Q(3,11)
    assert x**-2*rho*(2*omega*x*x)==2*omega*rho
    angle_slow=Q(5,9)*rho*rho/x**2
    assert angle_slow*x*x/rho==Q(5,9)*rho
    # Derivative-order count in the higher variational induction.
    for partition in ((1,1),(1,2),(2,2),(1,1,2),(3,5,2)):
        k=sum(partition)
        assert sum(2*j-1 for j in partition)<=2*k-2
    # Exact canonical change q=log(x), p=x eta.
    # x'=H_eta, eta'=-H_x, with H=A(q,p)+x² I(q,p,U).
    qdot,pdot=Q(3,7),Q(-2,9)
    I,Iq,Ip,Is=Q(4,13),Q(5,17),Q(7,19),Q(11,23)
    derivative=2*qdot*x*x*I+x*x*(Iq*qdot+Ip*pdot+Is)
    assert derivative/x**2==2*qdot*I+Iq*qdot+Ip*pdot+Is
    print("exact scale, tangent weights and derivative-order identities passed")

class ActualChart:
    def __init__(self,symbol,tc):
        self.symbol=symbol
        self.tc=tc
        def value(key):
            return -sum(v*tc**k[4] for k,v in symbol.items() if k[:4]==key)
        G=mp.matrix([[value((2,0,2,0)),value((1,1,2,0))/2],
                     [value((1,1,2,0))/2,value((0,2,2,0))]])
        values,vectors=mp.eigsy(G)
        assert min(values)>0
        self.frequency=mp.sqrt(mp.det(G))
        self.frame=mp.sqrt(self.frequency)*(vectors*mp.diag([v**(-mp.mpf(".5")) for v in values])*vectors.T)
        assert abs(mp.det(self.frame)-1)<mp.mpf("1e-65") or abs(mp.det(self.frame)+1)<mp.mpf("1e-65")
        # A real determinant-one matrix is symplectic in the transverse pair.
        assert abs(mp.det(self.frame)-1)<mp.mpf("1e-60")
        self.h=mp.mpf("1e-16")
        self.hbar=mp.mpf("5e-18")

    def coefficients(self,s,actual):
        if not actual:
            return [(k[:4],-v*self.tc**k[4]) for k,v in self.symbol.items() if sum(k[:4])==4]
        time=self.tc*(1+201*(self.h-self.hbar*s)/self.tc)**(mp.mpf(1)/201)
        discount=(time/self.tc)**(-200)
        return [(k[:4],-discount*v*time**k[4]*self.hbar**(mp.mpf(4-sum(k[:4]))/2))
                for k,v in self.symbol.items()]

    def hamiltonian(self,s,q,p,u0,u1,actual,first_degree=None):
        old=self.frame*mp.matrix([u0,u1])
        x=mp.exp(q)
        z=(old[0],old[1],x,p/x)
        return sum(c*mp.fprod(v**j for v,j in zip(z,k))
                   for k,c in self.coefficients(s,actual)
                   if first_degree is None or k[0]+k[1]==first_degree)

    def field(self,s,q,p,rho,theta,actual):
        x=mp.exp(q)
        direction=(mp.cos(theta),mp.sin(theta))
        e0,e1=direction[0]/x,direction[1]/x
        b=self.hamiltonian(s,q,p,e0,e1,actual,2)
        f=self.hamiltonian(s,q,p,e0,e1,actual,4)
        # rho²=b*v_rad²+f*v_rad⁴ with v_rad=|xU|.
        radius2=2*rho*rho/(b+mp.sqrt(b*b+4*f*rho*rho))
        u0,u1=mp.sqrt(radius2)*e0,mp.sqrt(radius2)*e1
        def H(t,Qp,Pp,U0,U1):
            return self.hamiltonian(t,Qp,Pp,U0,U1,actual)
        qdot=mp.diff(lambda pp:H(s,q,pp,u0,u1),p)
        pdot=-mp.diff(lambda qq:H(s,qq,p,u0,u1),q)
        def I(t,qq,pp):
            return (self.hamiltonian(t,qq,pp,u0,u1,actual,2)
                    +self.hamiltonian(t,qq,pp,u0,u1,actual,4))*mp.exp(-2*qq)
        Iq=mp.diff(lambda qq:I(s,qq,p),q)
        Ip=mp.diff(lambda pp:I(s,q,pp),p)
        Is=mp.diff(lambda ss:I(ss,q,p),s)
        rdot=qdot*rho+x*x*(Is+Iq*qdot+Ip*pdot)/(2*rho)
        du0=mp.diff(lambda uu:H(s,q,p,u0,uu),u1)
        du1=-mp.diff(lambda uu:H(s,q,p,uu,u1),u0)
        theta_dot=(u0*du1-u1*du0)/(u0*u0+u1*u1)
        return mp.matrix([qdot,pdot,rdot,theta_dot])

    def tangent(self,s,q,p,rho,theta,actual):
        data=[q,p,rho,theta]
        jac=mp.matrix(4,4)
        for column in range(4):
            def row_derivative(v):
                args=data[:];args[column]=v
                return self.field(s,*args,actual)
            for row in range(4):
                jac[row,column]=mp.diff(lambda v:row_derivative(v)[row],data[column])
        x=mp.exp(q)
        weight=rho/(x*x)
        transform=mp.diag([1,1,1,weight])
        result=transform*jac*mp.diag([1,1,1,1/weight])
        flow=self.field(s,*data,actual)
        result[3,3]+=-2*flow[0]+flow[2]/rho
        return jac,result

def actual_fixture(two,critical):
    mp.mp.dps=60
    original=critical["actual_symbol"](two)
    # The pinned threshold computation requires >=60 digits for its root residual.
    mp.mp.dps=85
    tc,_,kappa,a,symbol=critical["threshold_and_shear"](original)
    chart=ActualChart(symbol,tc)
    print("actual normalized transverse frequency",mp.nstr(chart.frequency,15))
    # A pure longitudinal critical ray has constant energy and grows exponentially.
    pure=[(key,value) for key,value in symbol.items()
          if key[0]+key[1]==0 and key[2]+key[3]==4 and key[3]>=2]
    coeff={}
    for key,value in pure: coeff[key[3]]=coeff.get(key[3],mp.mpf(0))-value*tc**key[4]
    data={j:float(v) for j,v in coeff.items()}
    def flow(t,state):
        q,p=state
        dq=sum(j*v*exp((4-2*j)*q)*p**(j-1) for j,v in data.items())
        dp=-sum((4-2*j)*v*exp((4-2*j)*q)*p**j for j,v in data.items())
        return [dq,dp]
    ray=solve_ivp(flow,(0.,24.),[log(4.),5.],rtol=2e-12,atol=1e-13)
    assert ray.success and ray.y[0,-1]>ray.y[0,0]
    print("pure critical ray radius factor",exp(ray.y[0,-1]-ray.y[0,0]))
    # Numerical variational matrices in adapted coordinates on fixed energy-size
    # families. Include the full actual perturbed polynomial; x<=1000 satisfies
    # its small-tube inequalities for the selected h and hbar.
    for actual in (False,True):
        for x in (10,100,1000):
            worst=0.;largest_raw=0.
            for rho in (mp.mpf(".02"),mp.mpf(".2")):
                jac,weighted=chart.tangent(mp.mpf(1),mp.log(x),mp.mpf("1.1"),rho,
                                           mp.mpf(".3"),actual)
                raw=mp.norm(jac,mp.inf)
                norm=mp.norm(weighted,mp.inf)
                largest_raw=max(largest_raw,float(raw))
                worst=max(worst,float(norm))
                assert norm<100
            print("full actual" if actual else "critical principal","x",x,
                  "raw tangent max",largest_raw,"weighted tangent max",worst)

def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    sources={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        sources[key]=run_path(str(path))
    exact_checks()
    actual_fixture(sources["two"],sources["critical"])

if __name__=="__main__":
    main()
