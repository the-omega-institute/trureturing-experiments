"""Build outward endpoint bounds from the two soft equations over a phase box."""
import numpy as np
from flint import arb,ctx
from itertools import combinations
from pathlib import Path
import sys
from joint_sharp_replay import groups,s,z
ctx.prec=150
RIVALS=[('0','.03272'),('-.06545','.03272'),('-.09817','-.03272'),('-.06545','.1309'),('.5712','-.5712'),('.03','-.03'),('0','0'),('.0654','-.0982')]
def endpoints(x):return float(x.lower()),float(x.upper())
def read(which):
    t=s if which=='star' else z
    r=list(groups)
    phis=[arb.atan2(arb(b)*arb(3).sqrt(),arb(a)) for x,y,a,b,soft in r]
    def arguments(p):return [b+x*p[0]+y*p[1] for b,(x,y,*_) in zip(phis,r)]
    angles=arguments(t)
    faces=[[arb(0)]+[(k*phi).cos()-1 for k in range(1,70)] for phi in angles]
    sine=[[arb(0)]+[k*(k*phi).sin() for k in range(1,70)] for phi in angles]
    soft=[i for i,(x,y,a,b,m) in enumerate(r) if m]
    assert len(soft)==2
    M=[sine[i] for i in soft]
    def det(i,j):return M[0][i]*M[1][j]-M[0][j]*M[1][i]
    dets={(i,j):det(i,j) for i,j in combinations(range(1,70),2)}
    assert all(abs(a)>0 for a in dets.values())
    vertices=[];supports=[]
    for i,j,k in combinations(range(1,70),3):
        vals=[dets[j,k],-dets[i,k],dets[i,j]]
        if not (all(t>0 for t in vals) or all(t<0 for t in vals)):continue
        ss=sum(vals)
        vertices.append([t/ss for t in vals]);supports.append([i,j,k])
    assert len(vertices)==(960 if which=='star' else 931)
    def arr(z):return np.asarray([[endpoints(u) for u in row] for row in z])
    allfaces=[faces]
    for coords in RIVALS:
        rival=arguments([arb(q) for q in coords])
        # Reordering equivalent terms only affects tightness; choose order by argument magnitude.
        def folded(w):return abs(np.angle(np.exp(1j*float(w.mid()))))
        ordered=rival.copy()
        for d in [(1,0),(0,1),(1,-1)]:
            ii=[i for i,row in enumerate(r) if row[:2]==d]
            src=sorted(ii,key=lambda i:folded(angles[i]))
            dst=sorted(ii,key=lambda i:folded(rival[i]))
            for i,j in zip(src,dst):
                assert groups[r[i]]==groups[r[j]]
                ordered[i]=rival[j]
        allfaces.append([[arb(0)]+[(k*a).cos()-1 for k in range(1,70)] for a in ordered])
    # Round down/up after decimal string conversion to binary64.
    A=arr([row for qs in allfaces for row in qs]);S=arr(sine);V=arr(vertices)
    for k in (A,S,V):
        k[:,:,0]=np.nextafter(k[:,:,0],-np.inf);k[:,:,1]=np.nextafter(k[:,:,1],np.inf)
    d=Path(f'band-{which}-data.npz');np.savez(d,faces=A,sines=S,vertices=V,support=np.array(supports),
        soft=np.array(soft),dr=np.array([r0[:2] for r0 in r]),n=np.array([groups[r0] for r0 in r]))
    print(which,len(vertices),len(A),'max widths',*[round(float((a[...,1]-a[...,0]).max()),12) for a in [A,S,V]])
if __name__=='__main__':read(sys.argv[1])
