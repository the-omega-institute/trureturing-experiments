"""Site reconstruction determinants as functions of dimensionless shell propagation time."""
from collections import Counter
from functools import cache
from itertools import permutations
from pathlib import Path
from runpy import run_path
from flint import arb,acb,arb_mat,ctx

shell=run_path(str(Path(__file__).with_name('ch39-shell-clock-holonomy.py')))
charges=((1,0),(0,1),(1,-1))
sites=(0,6,9,11,14)


@cache
def triangle_table():
    coords,edges,_=shell['build']()
    terms=Counter()
    for i,j,k in permutations(range(len(coords)),3):
        if i not in sites:continue
        path=(i,j,k,i)
        legs=tuple(zip(path,path[1:]))
        if not all(edge in edges for edge in legs):continue
        addr,q=shell['transport'](path,edges)
        if addr not in charges:continue
        ds=tuple(sorted(2*(867-shell['dot'](coords[a],coords[b])) for a,b in legs))
        terms[i,charges.index(addr),ds,q]+=1
    lengths={d for _,_,ds,_ in terms for d in ds}
    theta=lambda d:(1-arb(d)/1734).acos()
    ratios={d:(theta(d)/theta(804)).sqrt() for d in lengths}
    coefficient={}
    for (i,col,ds,(u,v)),count in terms.items():
        key=i,col,ds
        z=acb(u,arb(3).sqrt()*v)/arb(u*u+3*v*v).sqrt()
        coefficient[key]=coefficient.get(key,acb(0))+count*z
    return ratios,coefficient


def coefficients(t0,t1):
    ratios,terms=triangle_table()
    def weight(t,r):
        if t==0:return arb(1)
        v=t*r
        return v/v.sinh()
    weights={d:weight(t1,r).union(weight(t0,r)) for d,r in ratios.items()}
    C={i:[acb(0) for _ in charges] for i in sites}
    chord_products={}
    for (i,col,ds),z in terms.items():
        if ds not in chord_products:chord_products[ds]=weights[ds[0]]*weights[ds[1]]*weights[ds[2]]
        C[i][col]+=z*chord_products[ds]
    return C


def read(t0,t1):
    C=coefficients(t0,t1)
    E=arb_mat([[z.real for z in C[i]] for i in (11,14,6)])
    P,Q,R=[z.imag for z in C[0]]
    M,N,_=[z.imag for z in C[9]]
    return E.det(),[P*N-Q*M+R*(x*M+y*N) for x in (-1,1) for y in (-1,1)]


def conjugate_pair(t):
    C=coefficients(t,t)
    P,Q,R=[v.imag for v in C[0]]
    M,N,_=[v.imag for v in C[9]]
    r=M/N
    k=(r*Q-P)/R
    X=(k*k+r*r-1)/(2*k*r)
    Y=k-r*X
    a=(1-X*X).sqrt()
    b=-r*a
    return acb(X,a),acb(Y,b)


def matrix(t,U,V):
    from flint import acb_mat
    coords,edges,_=shell['build']()
    ratios,_=triangle_table()
    A=acb_mat(19,19)
    roots={}
    for (i,j),(a,b,(x,y)) in edges.items():
        if i>=j:continue
        d=2*(867-shell['dot'](coords[i],coords[j]))
        if d not in roots:
            ratio=ratios.get(d)
            if ratio is None:
                ratio=((1-arb(d)/1734).acos()/(1-arb(804)/1734).acos()).sqrt()
            v=t*ratio
            roots[d]=v/v.sinh()
        hop=roots[d]*acb(x,arb(3).sqrt()*y)/arb(x*x+3*y*y).sqrt()*U**a*V**b
        A[i,j]=hop;A[j,i]=hop.conjugate()
    return A


def certificate():
    import json
    ctx.prec=192
    t=arb(13)
    U,V=conjugate_pair(t)
    even,_=read(t,t)
    assert abs(even)>arb('7.7e-32')
    assert -1<U.real<0 and 0<U.imag<1 and 0<V.real<1 and 0<V.imag<1
    W,B=matrix(t,U,V),matrix(t,U.conjugate(),V.conjugate())
    cubic=W**3-B**3
    assert all(cubic[i,i].contains(0) for i in range(19))
    fourth=(W**4-B**4)[0,0].real
    assert fourth<arb('-2.80e-12')
    result=dict(dimensionless_spectral_parameter=13,real_determinant=even.str(18),
                conjugate_ambiguity_representative=[[v.real.str(18),v.imag.str(18)] for v in (U,V)],
                site_zero_fourth_moment_difference=fourth.str(18),
                rank_three_even_system_on_sites=[11,14,6],additional_odd_sites=[0,9],
                ambiguity_removed_by_site_zero_fourth_moment=True)
    return result


if __name__=='__main__':
    import json
    print(json.dumps(certificate(),indent=2))
