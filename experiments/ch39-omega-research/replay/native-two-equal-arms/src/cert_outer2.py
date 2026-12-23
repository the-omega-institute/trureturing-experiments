"""Outer slices of Theorem C' (README section 4.4, Lemma 8).
Claim: arms in the arm cone with x1 >= x2, x2 in [X2, X2HI] and 1 <= x3 <= x2 are infeasible (the fitted end
edges are not all in the radial cone).  Coordinates: w = x2/x1 in [0,1], x2, x3, z1, z2, z3 (x1, x2 >= 2, so arms
1 and 2 are in the arm cone for every z1, z2 in [0,1]).
Weights: c_r = n_r * w * s_r (the fit is scale free).  For x1 = x2/w, w*s_r = x2*a_r + w*b_r with a_r = ds_r/dx1,
b_r = s_r - x1 a_r, polynomials with nonnegative coefficients (asserted).  So c_r and its derivatives are
nondecreasing in every coordinate and their ranges on a box are given by the two corner values (exact
rationals, then arb).
Every leaf box is accepted when Krawczyk (mean-value form) encloses the fit for all weights of the box and the
enclosure violates one of the nine cone inequalities, or when the linear necessary conditions are refuted
(lpcert.py).  Boxes with x3_lo > x2_hi (outside x3 <= x2) or x3_hi + z3_hi < 2 (no arm-cone point) are skipped;
other boxes may stick out of the region: refuting a superset is fine.
Usage: python3 cert_outer2.py X2N X2D X2HIN X2HID [progress-file]"""
import sys, time, pickle, hashlib, sympy as sp
from flint import arb, fmpq
import kfit
X2=fmpq(int(sys.argv[1]),int(sys.argv[2])); X2H=fmpq(int(sys.argv[3]),int(sys.argv[4]))
prog=sys.argv[5] if len(sys.argv)>5 else None
assert X2>=2
g=pickle.load(open('gmodel.pkl','rb')); CL=g['CL']; NN=g['n']; S=g['s']
assert CL==kfit.CL
xs=sp.symbols('x1:4'); zs=sp.symbols('z1:4'); w=sp.Symbol('w')
VARS=[w,xs[1],xs[2],zs[0],zs[1],zs[2]]
FN=[]; DFN=[]
for r in range(12):
    a=sp.diff(S[r],xs[0]); b=sp.expand(S[r]-xs[0]*a); assert sp.diff(a,xs[0])==0
    e=sp.expand(xs[1]*a+w*b)
    assert sp.expand(e-sp.expand(w*S[r].subs(xs[0],xs[1]/w)))==0
    assert all(c>0 for c in sp.Poly(e,*VARS).coeffs())   # hence also all derivatives have coefficients >=0
    FN.append(eval('lambda w,x2,x3,z1,z2,z3: '+str(e)))
    DFN.append([eval('lambda w,x2,x3,z1,z2,z3: '+str(sp.diff(e,x))) for x in VARS])
import lpcert
def corners(box):
    lo=[arb(f(*[a for a,b in box])) for f in FN]; hi=[arb(f(*[b for a,b in box])) for f in FN]
    return lo,hi
stats={'leaves':0,'skipped':0,'maxdepth':0,'kfail':0,'why':{}}
t0=time.time(); last=[t0]
def test(box):
    lo,hi=corners(box)
    c=[NN[r]*arb.union(lo[r],hi[r]) for r in range(12)]
    th=None
    if min(float(l) for l in lo)>0:
        cen=[(a+b)/2 for a,b in box]; dx=[arb(0,(b-a)/2) for a,b in box]
        cc=[NN[r]*arb(FN[r](*cen)) for r in range(12)]
        # derivative polynomials have nonnegative coefficients: range = corner values
        dc=[[NN[r]*arb.union(arb(DFN[r][j](*[a for a,b in box])),arb(DFN[r][j](*[b for a,b in box]))) for j in range(6)] for r in range(12)]
        th=kfit.krawczyk_mv(cc,c,dc,dx)
    if th is not None:
        why=kfit.cone_violated(th)
        if why: return 'K:'+why
    else: stats['kfail']+=1
    gap=lpcert.check(lo,hi)
    if gap is not None: return 'LP'
    return None
def run(box0):
    stack=[(box0,0)]
    while stack:
        box,dep=stack.pop()
        (wl,wh),(x2l,x2h),(x3l,x3h),_,_,(z3l,z3h)=box
        if x3l>x2h or x3h+z3h<2: stats['skipped']+=1; continue
        why=test(box)
        if why:
            stats['leaves']+=1; stats['why'][why]=stats['why'].get(why,0)+1; stats['maxdepth']=max(stats['maxdepth'],dep)
            if prog and time.time()-last[0]>60:
                last[0]=time.time(); open(prog,'a').write('%.0fs %s stack=%d\n'%(time.time()-t0,stats,len(stack)))
            continue
        if dep>45: print('FAIL',[(str(a),str(b)) for a,b in box]); return False
        sc=[1,2,2,1,1,1]
        jj=max(range(6),key=lambda i:float(box[i][1]-box[i][0])/sc[i])
        a,b=box[jj]; mid=(a+b)/2
        for half in ((a,mid),(mid,b)):
            nb=list(box); nb[jj]=half; stack.append((nb,dep+1))
    return True
F0,F1=fmpq(0),fmpq(1)
box0=[(F0,F1),(X2,X2H),(F1,X2H),(F0,F1),(F0,F1),(F0,F1)]
ok=run(box0)
_sha=' '.join('%s:%s'%(f,hashlib.sha256(open(f,'rb').read()).hexdigest()[:16]) for f in ['cert_outer2.py','kfit.py','lpcert.py','gmodel.pkl'])
msg='RESULT outer2 x2 in [%s,%s] ok=%s %s %.1fs sha=[%s]'%(X2,X2H,ok,stats,time.time()-t0,_sha)
print(msg)
if prog: open(prog,'a').write(msg+'\n')
