"""Actual symmetric pole chart and logarithmic transverse fixtures."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import mpmath as mp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "three": ("radiation-three-standing-threshold-obstruction", "c41ee8757f3dff6fe377a5d0f889e8456ee3de73d1805123ff141fa9387ad274"),
    "endpoint": ("radiation-three-standing-incoming-endpoint", "89a7cb2171346c7038bf8b37fff5f514cf42c57cfc2c380d88435c9d059af372"),
}
SEED_SHA = "a68c4068ffc0e110de7aef518abfc1128fec58d4ae439abddaebdcc46ef26826"


def symplectic(n):
    J=mp.matrix(2*n,2*n)
    for i in range(n):
        J[2*i,2*i+1]=1
        J[2*i+1,2*i]=-1
    return J


def derivative(poly,i):
    out={}
    for powers,value in poly.items():
        if powers[i]:
            new=list(powers);new[i]-=1
            out[tuple(new)]=value*powers[i]
    return out


def value(poly,z):
    return sum(v*mp.fprod(a**n for a,n in zip(z,powers))
               for powers,v in poly.items())


def critical_rotation(endpoint,root):
    s,w1,a3,w3=root
    X=s**4
    t=mp.sqrt(X)
    sound=1/mp.sqrt(3)
    alpha=mp.sqrt(2/(2*mp.pi)**3)/(3*sound)
    A=[1,s*w1,0,0,a3,s*w3]
    pos=[]
    for n in range(3):
        d=alpha*mp.sqrt((n+1)*sound)
        b=1/((n+1)*sound*t)
        pos.extend(endpoint["inverse_amplitudes"](A[2*n],A[2*n+1],d,b))
    norm=mp.sqrt(sum(p*p for p in pos))
    v1=mp.mpc(pos[0],pos[1])/norm
    v3=mp.mpc(pos[4],pos[5])/norm
    U=mp.matrix([[v1,-mp.conj(v3)],[v3,mp.conj(v1)]])
    S=mp.matrix(6,6)
    for i,n in enumerate((0,2)):
        for j in range(2):
            z=U[i,j]
            S[2*n,2*j]=S[2*n+1,2*j+1]=z.real
            S[2*n,2*j+1]=-z.imag;S[2*n+1,2*j]=z.imag
    S[2,4]=S[3,5]=1
    assert mp.norm(S.T*symplectic(3)*S-symplectic(3))<mp.mpf("1e-70")
    return S


def amplitude_map(X):
    t=mp.sqrt(X)
    sound=1/mp.sqrt(3); alpha=mp.sqrt(2/(2*mp.pi)**3)/(3*sound)
    A=mp.matrix(6,6)
    for n in range(3):
        d=alpha*mp.sqrt((n+1)*sound); b=1/((n+1)*sound*t)
        A[2*n,2*n]=-2*d*b;A[2*n,2*n+1]=d
        A[2*n+1,2*n]=3*d*b;A[2*n+1,2*n+1]=-3*d
    return A


def matrix_from_quartic(poly,y=0):
    z=[mp.mpf(1),y,0,0,0,0]
    return mp.matrix([[value(derivative(derivative(poly,i),j),z)/2
                       for j in range(2,6)] for i in range(2,6)])


def pole_chart(p,J,root_a,h):
    # Solve the actual divided pole equations in the fixed critical shear.
    delta=mp.sqrt(h)
    grad=[derivative(p,i) for i in range(1,6)]
    Jp=symplectic(2)
    def eq(*v):
        point=[1]+[delta*w for w in v]
        g=[value(row,point) for row in grad]
        eq_u=Jp*mp.matrix(g[1:])-g[0]*mp.matrix(point[2:])
        return tuple([value(p,point)/h]+[q/delta for q in eq_u])
    rho=mp.sqrt(value(p,[1,0,0,0,0,0])/h/root_a)
    roots=[]
    for sign in (-1,1):
        result=mp.findroot(eq,(sign*rho,0,0,0,0),tol=mp.mpf("1e-70"))
        point=mp.matrix([1]+[delta*q for q in result])
        assert max(abs(v) for v in eq(*result))<mp.mpf("1e-60")
        assert max(abs(point[k]) for k in (4,5))<mp.mpf("1e-66")
        roots.append(point)
    vo,vi=roots
    def omega(a,b):
        return (a.T*J*b)[0]
    dy=vi[1]-vo[1]
    e=(vo+vi)/2; d=(vi-vo)/dy
    f=d/omega(e,d)
    radius=dy*omega(e,d)/2
    columns=[e,f]
    def project(u):
        for i in range(0,len(columns),2):
            a,b=columns[i:i+2]
            u=u-omega(u,b)*a+omega(u,a)*b
        return u
    for i in (2,4):
        a,b=project(mp.eye(6)[:,i]),project(mp.eye(6)[:,i+1])
        b=b/omega(a,b)
        columns.extend((a,b))
    S=mp.matrix([[columns[j][i] for j in range(6)] for i in range(6)])
    assert mp.norm(S.T*J*S-J)<mp.mpf("1e-66")
    assert mp.norm(S*mp.matrix([1,-radius,0,0,0,0])-vo)<mp.mpf("1e-66")
    assert mp.norm(S*mp.matrix([1,radius,0,0,0,0])-vi)<mp.mpf("1e-66")
    return S,radius,vo,vi


def physical_chart(evidence, seed):
    """Reconstruct the fixed critical chart and polynomial source for strict pole charts."""
    endpoint=evidence["endpoint"]
    cubic,quartic=evidence["three"]["tables"](evidence["two"]["FourierPolynomial"],evidence["two"]["interpolate"])
    root=list(map(mp.mpf,seed["center"]))
    Xc=root[0]**4
    J=symplectic(3);Jp=symplectic(2)
    S0=critical_rotation(endpoint,root)
    volume=(2*mp.pi)**3
    def rotated_degree(table,X,S):
        return endpoint["substitute"]({m:v*volume for m,v in endpoint["coefficients"](table,X).items()},(amplitude_map(X)*S).tolist())
    P0=rotated_degree(quartic,Xc,S0)
    transverse=-mp.matrix([[value(derivative(derivative(P0,i),j),[1,0,0,0,0,0])/2 for j in range(1,6)] for i in range(1,6)])
    C=transverse[1:,1:]; cross=transverse[1:,0]
    c=mp.lu_solve(C,cross)
    a=transverse[0,0]-(cross.T*c)[0]
    assert a>0 and min(mp.eigsy(C,eigvals_only=True))>0
    shear=mp.eye(6)
    for i in range(4):
        shear[i+2,1]=-c[i]
        shear[0,i+2]=-(c.T*Jp)[i]
    assert mp.norm(shear.T*J*shear-J)<mp.mpf("1e-70")
    fixed=S0*shear
    return Xc, fixed, a, cubic, quartic, rotated_degree


def replay(evidence, seed):
    Xc, fixed, a, cubic, quartic, rotated_degree = physical_chart(evidence, seed)
    J = symplectic(3)
    Jp = symplectic(2)
    for h in map(mp.mpf,("1e-7","1e-8","1e-9")):
        X=Xc+h
        P=rotated_degree(quartic,X,fixed)
        S,radius,vo,vi=pole_chart(P,J,a,h)
        chart=fixed*S
        F=rotated_degree(quartic,X,chart)
        F3=rotated_degree(cubic,X,chart)
        grad=[derivative(F,i) for i in range(6)]
        pole_g=[]
        for sign in (-1,1):
            y=sign*radius
            point=[1,y,0,0,0,0]
            g=value(grad[1],point);pole_g.append(g)
            assert abs(value(F,point))<mp.mpf("1e-64")
            assert max(abs(value(grad[k],point)) for k in range(2,6))<mp.mpf("1e-64")
            assert g*sign<0
            B=matrix_from_quartic(F,y)
            assert max(mp.eigsy(B,eigvals_only=True))<0
            L=mp.matrix([value(derivative(F3,k),point) for k in range(2,6)])
            assert abs(value(F3,point))<mp.mpf("1e-65")
            assert max(abs(L[k]) for k in (0,1))<mp.mpf("1e-65")
            assert max(abs(L[k]) for k in (2,3))>mp.mpf("1e-12")
            center=-mp.lu_solve(B,L)/2
            M=2*Jp*B/g
            assert mp.norm(M.T*Jp+Jp*M)<mp.mpf("1e-64")
            eig=mp.eig(M,left=False,right=False)
            assert max(abs(z.real) for z in eig)<mp.mpf("1e-62")
            freqs=sorted([z.imag for z in eig if z.imag>0])
            assert len(freqs)==2
            print("h",mp.nstr(h,6),"pole",sign,"g",mp.nstr(g,10),
                  "log frequencies",[mp.nstr(v,10) for v in freqs],
                  "affine center",[mp.nstr(v,10) for v in center])
        min_bracket=mp.inf
        max_slope=-mp.inf
        for fraction in map(mp.mpf,("-.8","-.2","0",".2",".8")):
            y=fraction*radius
            for direction in ([1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[.5,.5,.5,.5]):
                vector=list(map(mp.mpf,direction))
                B=matrix_from_quartic(F,y)
                c0=value(F,[1,y,0,0,0,0])
                c2=(mp.matrix(vector).T*B*mp.matrix(vector))[0]
                assert c0>0 and c2<0
                initial=mp.sqrt(-c0/c2)
                root_z=mp.findroot(lambda t:value(F,[1,y]+[t*d for d in vector]),initial)
                z=[root_z*q for q in vector]
                point=[1,y]+z
                assert abs(value(F,point))<mp.mpf("1e-60")
                slope=sum(z[i]*value(grad[i+2],point) for i in range(4))
                escape=-2*y*value(grad[1],point)-slope
                assert slope<0 and escape>0
                min_bracket=min(min_bracket,escape/radius**2)
                max_slope=max(max_slope,slope/sum(v*v for v in z))
        print("slope quotient maximum",mp.nstr(max_slope,12),
              "escape bracket / r² minimum",mp.nstr(min_bracket,12))


def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--critical-seeds",type=Path,default=sibling/"radiation-three-standing-critical-geometry/critical-seeds.json")
    args=parser.parse_args()
    evidence={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key); assert sha256(path.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(path))
    assert sha256(args.critical_seeds.read_bytes()).hexdigest()==SEED_SHA
    seed=json.loads(args.critical_seeds.read_text())
    mp.mp.dps=85
    replay(evidence,seed)


if __name__=="__main__":
    main()
