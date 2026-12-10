"""Actual physical drift, moving pole derivative and radial profile replay."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import mpmath as mp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "three": ("radiation-three-standing-threshold-obstruction", "c41ee8757f3dff6fe377a5d0f889e8456ee3de73d1805123ff141fa9387ad274"),
    "endpoint": ("radiation-three-standing-incoming-endpoint", "89a7cb2171346c7038bf8b37fff5f514cf42c57cfc2c380d88435c9d059af372"),
    "flow": ("radiation-three-standing-projective-flow", "4c07efbaef1fcbe150463a1cd11ed9b039a925c06edb828221a5073b90592e44"),
}
SEED_SHA="a68c4068ffc0e110de7aef518abfc1128fec58d4ae439abddaebdcc46ef26826"

def exact_identities():
    # Canonical radial bracket normalization for a quartic R^4 F.
    R,delta,Fy,b,w0=map(Q,("7/3","1/217","3/17","-5/11","11/9"))
    x=delta*R**2
    w=w0*R**2
    assert 2*delta*R**4*Fy/(delta*w*w)==2*Fy/w0**2
    assert R**2*b/(delta*w*w)==b/(x*w0**2)
    # The exponential profile's algebraic marginal normalization.
    d,g=Q(17,19),Q(5,7)
    rate=d/g
    assert w0**2/(2*g*rate)*2*d/w0**2==1
    # Reversal flips g and the slope derivative, but not the drift.
    assert d/abs(-g)==rate
    print("exact canonical radial normalization and reverse rates passed")

def replay(evidence,seed):
    endpoint,flow=evidence["endpoint"],evidence["flow"]
    Xc,fixed,a,_,quartic,rotated_degree=flow["physical_chart"](evidence,seed)
    critical_time=mp.sqrt(Xc)
    J=flow["symplectic"](3)
    Jp=flow["symplectic"](2)
    volume=(2*mp.pi)**3
    value=flow["value"]
    derivative=flow["derivative"]

    def poly(X,S):
        return rotated_degree(quartic,X,S)

    for h in map(mp.mpf,("1e-7","1e-8","1e-9")):
        X=Xc+h
        t=mp.sqrt(X)
        discount=(t/critical_time)**(-200)
        fixed_poly=poly(X,fixed)
        S,radius,vo,vi=flow["pole_chart"](fixed_poly,J,a,h)
        chart=fixed*S
        aligned={m:v*discount for m,v in poly(X,chart).items()}
        grad=[derivative(aligned,i) for i in range(6)]

        # Fixed-chart implicit differentiation of the physical pole equation.
        # This computes the full physical motion of the normalized pole,
        # which incorporates the moving-chart connection and slope.
        polyd={m:mp.diff(lambda parameter: endpoint["coefficients"](quartic,parameter)[m],X)
               for m in quartic}
        def coefficient_derivative():
            # Differentiate physical canonical amplitude rows separately.
            # Finite polynomial differentiation in each amplitude letter
            # accounts for their X dependence, then apply the fixed shear.
            raw={m:volume*v for m,v in endpoint["coefficients"](quartic,X).items()}
            A=flow["amplitude_map"](X)*fixed
            Ap=mp.matrix([[mp.diff(lambda x:(flow["amplitude_map"](x)*fixed)[i,j],X)
                            for j in range(6)] for i in range(6)])
            out=endpoint["substitute"]({m:volume*v for m,v in polyd.items()},A.tolist())
            for i in range(6):
                dpoly=derivative(raw,i)
                substituted=endpoint["substitute"](dpoly,A.tolist())
                for monomial,coef in substituted.items():
                    for j in range(6):
                        if Ap[i,j]:
                            key=list(monomial);key[j]+=1
                            key=tuple(key)
                            out[key]=out.get(key,mp.mpf(0))+coef*Ap[i,j]
            return out
        pX=coefficient_derivative()
        Fd=[derivative(fixed_poly,i) for i in range(1,6)]
        FXd=[derivative(pX,i) for i in range(1,6)]
        for sign,point in ((-1,vo),(1,vi)):
            y=sign*radius
            aligned_point=[1,y,0,0,0,0]
            g=value(grad[1],aligned_point)
            assert g*sign<0
            FvX=[value(row,point) for row in FXd]
            rhs=mp.matrix([value(pX,point)]+list(Jp*mp.matrix(FvX[1:])-FvX[0]*mp.matrix(point[2:])))
            grad_values=[value(row,point) for row in Fd]
            hessian=mp.matrix([[value(derivative(row,j),point)
                                for j in range(1,6)] for row in Fd])
            Jroot=mp.matrix(5,5)
            for j in range(5):
                Jroot[0,j]=grad_values[j]
                column=Jp*hessian[1:,j]-hessian[0,j]*mp.matrix(point[2:])
                if j:
                    column[j-1]-=grad_values[0]
                for i in range(4):
                    Jroot[i+1,j]=column[i]
            motion=-mp.lu_solve(Jroot,rhs)
            moving_readout=-sum(value(Fd[i],point)*motion[i] for i in range(5))
            direct_X=value(pX,point)
            assert abs(moving_readout-direct_X)<mp.mpf("1e-60")
            physical_point=fixed*point
            w0=sum(v*v for v in physical_point)/2
            # d/d analytic clock = discount*d/d physical t, and the
            # analytic generator has an additional leading discount.
            # Its derivative of the discount times p vanishes on the pole.
            d=discount**2*2*t*direct_X
            assert d>0 and w0>0
            rate=d/abs(g)
            marginal=w0**2/(2*abs(g))/rate*2*d/w0**2
            assert abs(marginal-1)<mp.mpf("1e-75")
            # Independently test the fixed physical derivative of full
            # discounted quartic by differential of the original coords.
            def analytic_value(real_t):
                factor=(real_t/critical_time)**(-200)
                A=flow["amplitude_map"](real_t**2)*physical_point
                return factor*volume*value(endpoint["coefficients"](quartic,real_t**2),A)
            direct=discount*mp.diff(analytic_value,t)
            assert abs(d-direct)<mp.mpf("1e-60")
            print("h",mp.nstr(h,6),"pole",sign,"g",mp.nstr(g,12),"d",mp.nstr(d,12),
                  "w0",mp.nstr(w0,12),"radial rate",mp.nstr(rate,12))

        max_ratio=mp.mpf(0)
        # On interior samples test the orientation inequality with m=4.
        for frac in map(mp.mpf,("-.8","-.2","0",".2",".8")):
            y=frac*radius
            for direction in ([1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[.5,.5,.5,.5]):
                vector=list(map(mp.mpf,direction))
                B=flow["matrix_from_quartic"](aligned,y)
                f=value(aligned,[1,y,0,0,0,0])
                c2=(mp.matrix(vector).T*B*mp.matrix(vector))[0]
                root_z=mp.findroot(lambda z:value(aligned,[1,y]+[z*v for v in vector]),mp.sqrt(-f/c2))
                Z=[root_z*v for v in vector]
                point=[1,y]+Z
                b=sum(Z[i]*value(grad[i+2],point) for i in range(4))
                Fy=value(grad[1],point)
                assert b<0
                if Fy>=0:
                    ratio=2*Fy*(y+radius)/(-b)
                    max_ratio=max(max_ratio,ratio)
                    assert ratio<4
        print("sample orientation ratio upper",mp.nstr(max_ratio,12))

def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--critical-seeds",type=Path,default=sibling/"radiation-three-standing-critical-geometry/critical-seeds.json")
    args=parser.parse_args()
    evidence={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(path))
    assert sha256(args.critical_seeds.read_bytes()).hexdigest()==SEED_SHA
    seed=json.loads(args.critical_seeds.read_text())
    exact_identities()
    mp.mp.dps=85
    replay(evidence,seed)

if __name__=="__main__":
    main()
