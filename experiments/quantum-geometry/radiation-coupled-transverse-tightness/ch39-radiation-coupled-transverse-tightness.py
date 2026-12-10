"""Finite replay of the exact frozen outgoing action and middle multiplier."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from math import comb
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "channels": ("radiation-two-standing-quantum-channels", "a4358004e9554ea772968b6143525700cc2a868d3f4c9dcf77741d023c842987"),
    "moving": ("radiation-two-standing-moving-loss", "d80764c66f4bf8b67fa242f63834fd0c13c0f2868fa03cfd803464cff729a0f1"),
}


class FrozenAction:
    def __init__(self, poly, y, g):
        # Expand around the exact outgoing slope before rounding to float.
        # This avoids loss from cancellation of the pure quartic at the root.
        shifted = {}
        for (i,j,k,l),a in poly.items():
            for h in range(l+1):
                key = i,j,h,4-i-j-k-l
                shifted[key] = shifted.get(key,mp.mpf(0))+a*comb(l,h)*y**(l-h)
        assert abs(shifted[0,0,0,0]) < mp.mpf("1e-60")
        shifted[0,0,0,0] = mp.mpf(0)
        self.rows = [(*key,float(a)) for key,a in shifted.items() if a]
        self.g = float(g)
        mixed = {}
        for i,j,l,m,a in self.rows:
            if i+j==2 and l==m==0:
                mixed[i,j] = mixed.get((i,j),0) + a
            assert (i+j)%2 == 0
        self.B = np.array([[mixed[2,0], mixed.get((1,1),0)/2],
                           [mixed.get((1,1),0)/2, mixed[0,2]]])
        assert np.linalg.eigvalsh(self.B)[-1]<0
        self.J = np.array([[0.,1.],[-1.,0.]])
        self.L = 2*self.J@self.B/self.g
        self.frequency = np.sqrt(np.linalg.det(self.L))
        assert np.linalg.norm(self.L@self.L+self.frequency**2*np.eye(2))<1e-9

    def rotation(self, s):
        return np.cos(self.frequency*s)*np.eye(2)+np.sin(self.frequency*s)*self.L/self.frequency

    def evaluate(self,z,y,ell):
        first,second=z
        value, py, p1, p2 = 0.,0.,0.,0.
        for i,j,l,m,a in self.rows:
            base = a*ell**m
            value += base*first**i*second**j*y**l
            if l:
                py += l*base*first**i*second**j*y**(l-1)
            if i:
                p1 += i*base*first**(i-1)*second**j*y**l
            if j:
                p2 += j*base*first**i*second**(j-1)*y**l
        return value,py,np.array([p1,p2])

    def slope(self,z,e,ell):
        y=0.
        for _ in range(10):
            value,py,pz=self.evaluate(z,y,ell)
            assert py>self.g/2
            step=(value-e)/py
            if abs(step)<1e-14:
                return py,pz
            y-=step
        raise AssertionError("implicit outgoing slope failed")

    def integrate(self,z0,e0,ell0,stop):
        def rhs(s,b):
            u=self.rotation(s)@b
            py,pz=self.slope(u*np.exp(-s),e0*np.exp(-4*s),ell0*np.exp(-s))
            return self.rotation(-s)@(np.exp(s)*self.J@pz/py-self.L@u)

        answer=solve_ivp(rhs,(0,stop),z0,rtol=2e-12,atol=1e-16,method="DOP853",dense_output=True)
        assert answer.success
        return answer.sol

    def action(self,b,x):
        return -x*x*b@self.B@b


def middle_check(two,moment):
    with redirect_stdout(StringIO()):
        table=two["tables"]()
    raw={}
    for key,value in table.items():
        raw[key[:4]]=raw.get(key[:4],Q(0))+value*moment**key[4]
    pure = np.array([float(raw.get((0,0,4-j,j),0)) for j in range(5)])
    roots = sorted(root.real for root in np.polynomial.polynomial.polyroots(pure)
                   if abs(root.imag)<1e-9)
    assert len(roots)==2
    ro,ri=roots

    def values(z,r):
        vals = dict(f=0.,m=0.,f1=0.,gr=0.)
        for (i,j,k,l),coefficient in raw.items():
            a=float(coefficient)*z[0]**i*z[1]**j
            vals[{0:"f",2:"m",4:"f1"}[i+j]]+=a*r**l
            if l:
                vals["gr"]+=l*a*r**(l-1)
        return vals

    largest=-np.inf
    # The earlier interval certificate gives C_M/kappa_M <= .05/.002 = 25.
    c=26.
    for r in np.linspace(ro+(ri-ro)/20,ri-(ri-ro)/20,17):
        for theta in np.linspace(0,2*np.pi,25)[:-1]:
            direction=np.array([np.cos(theta),np.sin(theta)])
            row=values(direction,r)
            assert row["m"]<0 and row["f1"]<0 and row["f"]>0
            # Positive root in |z|^2, using the cancellation-free formula.
            radius2=2*row["f"]/(-row["m"]+np.sqrt(row["m"]**2-4*row["f1"]*row["f"]))
            v=values(np.sqrt(radius2)*direction,r)
            assert abs(v["f"]+v["m"]+v["f1"])<1e-15
            gap=r-ro
            F=gap*np.exp(c*gap)
            Fp=(1+c*gap)*np.exp(c*gap)
            b=2*v["m"]+4*v["f1"]
            bracket=2*v["gr"]*F+b*Fp
            upper=-2*(c-25)*v["f"]*F
            assert bracket<=upper+1e-15<0
            largest=max(largest,bracket)
    print("Strict middle multiplier bracket, largest sample",largest)


def main():
    parser=ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=root/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    source={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        source[key]=run_path(str(path))
    mp.mp.dps=85
    two,channels,moving=(source[key] for key in PINS)
    moment=Q("0.02746")
    poly=moving["fixed_chart"](channels,two,moment)
    # At the chosen reading the analytic time-change scale is one;
    # choose the affine scalar addition to be zero at this reading.
    y,_=moving["slope_and_speed"](channels,two,moment)
    g=channels["pure_derivative"](poly,y)
    model=FrozenAction(poly,y,g)
    print("Outgoing logarithmic frequency",model.frequency)
    for x0 in (1e5,-1e5):
        for e0 in (-2e-8,2e-8):
            z0=np.array([2e-4,-1e-4])
            ell0=1/x0
            end=12.
            sol=model.integrate(z0,e0,ell0,end)
            action=model.action(sol(end),x0)
            earlier=model.action(sol(9.),x0)
            initial=model.action(z0,x0)
            assert abs(action/initial-1)<.05
            assert abs(action/earlier-1)<1e-4
            # Restart along the same orbit after a logarithmic step.
            step=.4
            z1=(model.rotation(step)@sol(step))*np.exp(-step)
            x1=x0*np.exp(step)
            e1=e0*np.exp(-4*step)
            again=model.integrate(z1,e1,1/x1,end-step)
            restarted=model.action(again(end-step),x1)
            assert abs(restarted/action-1)<1e-9, abs(restarted/action-1)
            local0=action+action**2/x0**2+x0**2*e0**2
            local1=restarted+restarted**2/x1**2+x1**2*e1**2
            # Exact change with invariant I and frozen energy.
            predicted=action**2*(1/x1**2-1/x0**2)+x0**2*e0**2*(np.exp(-6*step)-1)
            assert predicted<0
            # The numerical scattering action error is checked separately above;
            # use a tolerance relative to the action itself for this small difference.
            assert abs(local1-local0-predicted)<.05*abs(predicted)
            print("x0",x0,"e0",e0,"action",action,"restart relative error",
                  abs(restarted/action-1),"local predicted change",predicted)
    middle_check(two,moment)
    print("Frozen local scattering, action restart and middle multiplier checks passed.")


if __name__=="__main__":
    main()
