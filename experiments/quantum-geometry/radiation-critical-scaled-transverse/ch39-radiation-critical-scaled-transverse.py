"""Replay growing transverse action scales and the finite metaplectic correction."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}

def transpose(A):
    return [list(row) for row in zip(*A)]

def mul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]

def sub(A,B):
    return [[x-y for x,y in zip(row,col)] for row,col in zip(A,B)]

def exact_checks():
    # Verify the nonzero polar first-order relation in exact matrices.
    U=[[0,1,0],[0,0,1],[1,0,0]]
    skew_x=[[0,1,0],[-1,0,0],[0,0,0]]
    skew_p=[[0,0,0],[0,0,2],[0,-2,0]]
    Ux,Up=mul(U,skew_x),mul(U,skew_p)
    # Common factor i/2 cancels in this polar identity.
    G=sub(mul(transpose(Ux),Up),mul(transpose(Up),Ux))
    reverse=sub(mul(Ux,transpose(Up)),mul(Up,transpose(Ux)))
    assert reverse==mul(mul(U,G),transpose(U))
    assert any(x for row in G for x in row)
    # Gap correction with a nonconstant diagonal and a nonzero off-diagonal row.
    eps,x,w=Q(1,30),Q(7,5),Q(2,3)
    h=eps**2
    e=[-eps*x*x*w*(2*n+1)+Q(5,7) for n in range(5)]
    F=[[Q(i+j+1,5) if abs(i-j)<=2 else Q(0) for j in range(5)] for i in range(5)]
    C=[[-h*F[i][j]/(e[i]-e[j]) if i!=j else Q(0) for j in range(5)] for i in range(5)]
    assert C==[[-x for x in row] for row in transpose(C)]
    assert all(h*F[i][j]+(e[i]-e[j])*C[i][j]==0
               for i in range(5) for j in range(5) if i!=j)
    # At n~eps^{-1} the quartic remainder and connection are order h.
    assert eps**4*(1/eps)**2==h
    # Exact action-dependent compactification and logarithmic drift.
    a,k,tau,X,P,j=map(Q,("2/7","3/11","4/5","7/3","5/4","11/13"))
    Xdot=2*a*X*X*P
    Pdot=4*k*tau*X**3-2*a*X*P*P-2*j*X
    ell,Y=X**-2,P/X
    Ydot=(Pdot*X-P*Xdot)/X**2
    elldot=-2*X**-3*Xdot
    assert elldot==-4*a*Y
    assert ell*2*Y*Ydot/elldot==2*Y*Y-2*k*tau/a+j*ell/a
    assert Xdot*P+X*Pdot==4*k*tau*X**4-2*j*X**2
    v=2*a*tau*X*P-Q(3,4)
    v_sigma=2*a*(-tau*X*P+tau*tau*(Xdot*P+X*Pdot))
    base=Q(3,4)*(Q(32,3)*a*k*tau**3*X**4-1)
    action_term=4*a*j*tau*tau*X*X
    assert v_sigma==-v+base-action_term
    print("exact polar identity, gap correction and normalized-action drift passed")

def normalization(G):
    values,vectors=np.linalg.eigh(G)
    assert np.min(values)>0
    S=(np.linalg.det(G)**.25)*(vectors@np.diag(values**-.5)@vectors.T)
    omega=np.sqrt(np.linalg.det(G))
    assert abs(np.linalg.det(S)-1)<1e-12
    assert np.linalg.norm(S.T@G@S-omega*np.eye(2))<1e-12
    return S,omega

def oscillator_matrices(K):
    annihilation=np.diag(np.sqrt(np.arange(1.,K+4.)),1).astype(complex)
    q=(annihilation+annihilation.conj().T)/np.sqrt(2.)
    p=(annihilation-annihilation.conj().T)/(1j*np.sqrt(2.))
    # Construct the polynomials in a larger exact range before compression.
    return [(A[:K+1,:K+1]) for A in (q@q,p@p,(q@p+p@q)/2)]

def metaplectic_fixture(symbol,tc,two,critical):
    def coeff(first,degree,power,t):
        return sum(value*t**key[4] for key,value in symbol.items()
                   if sum(key[:2])==first and sum(key[2:4])==degree
                   and key[0]==power and key[3]==0)
    G0=-np.array([[float(coeff(2,2,2,tc)),float(coeff(2,2,1,tc))/2],
                  [float(coeff(2,2,1,tc))/2,float(coeff(2,2,0,tc))]])
    S0,w0=normalization(G0)
    X,P,tau=1.7,0.45,.6
    for eps in (.025,.0125):
        model=critical["EffectiveHamiltonian"](symbol,tc,eps,0)
        rows=model.coefficients(tau)
        slope=eps*P/X
        def quadratic(power):
            mixed=sum(rows.get((2,2,power,j),0)*slope**j for j in range(3))
            cubic=sum(rows.get((2,1,power,j),0)*slope**j for j in range(2))
            return float(mixed+eps**1.5/X*cubic)
        G=-np.array([[quadratic(2),quadratic(1)/2],[quadratic(1)/2,quadratic(0)]])
        G=S0.T@G@S0
        S,w=normalization(G)
        # S=L(c/a) D(a) U(b/a), with the exact quadratic generators.
        scale,l,u=S[0,0],S[1,0]/S[0,0],S[0,1]/S[0,0]
        inner=round(1/eps)
        K=2*inner+8
        q2,p2,qp=oscillator_matrices(K)
        U=expm(.5j*l*q2)@expm(-1j*np.log(scale)*qp)@expm(-.5j*u*p2)
        Qmat=-(G[0,0]*q2+2*G[0,1]*qp+G[1,1]*p2)
        diagonal=-w*np.diag(2*np.arange(K+1)+1)
        error=np.linalg.norm((U.conj().T@Qmat@U-diagonal)[:,:inner+1],ord=2)
        assert error<2e-9
        print("epsilon",eps,"interior modes",inner+1,
              "quadratic conjugation norm error",error,
              "max near-identity parameter",max(abs(l),abs(u),abs(np.log(scale))),
              "change of highest interior vector",np.linalg.norm(U[:,inner]-np.eye(K+1)[:,inner]))
    print("fixed physical transverse oscillator frequency",w0)

def regular_fixture(a,kappa):
    # A box regular uniformly on the full action range [0,2].
    J,L=2.,.01
    assert 2*a*L*L<L/8
    assert 4*kappa*L**3+2*a*L+2*J*L<1/8
    for j in (0.,.5,1.,2.):
        def field(r,z):
            x,p=z
            return [2*a*x*x*p,4*kappa*(1-r)*x**3-2*a*x*p*p-2*j*x]
        for X in (L/2,5*L/8,3*L/4):
            for P in (-.25,0.,.25):
                iv=solve_ivp(field,(0.,1.),[X,P],rtol=1e-11,atol=1e-13,
                             t_eval=np.linspace(0.,1.,100))
                assert iv.success
                assert np.all(iv.y[0]>L/4) and np.all(iv.y[0]<L)
                assert np.all(abs(iv.y[1])<.5)
    print("36 regular-ray samples with positive normalized actions passed")

def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    evidence={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(path))
    exact_checks()
    mp.mp.dps=85
    two,critical=evidence["two"],evidence["critical"]
    symbol=critical["actual_symbol"](two)
    tc,yc,kappa,a,sheared=critical["threshold_and_shear"](symbol)
    metaplectic_fixture(sheared,tc,two,critical)
    regular_fixture(float(a),float(kappa))

if __name__=="__main__":
    main()
