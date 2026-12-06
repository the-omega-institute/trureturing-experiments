#!/usr/bin/env python3
"""Verify the native R=1 three-call bounds using integer arithmetic only.
Requires NumPy. No solver, network, repository imports, or floating-point tests.
"""
import itertools
import json
from fractions import Fraction
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent
INTMAX=2**63-1
N=256
J=np.arange(N,dtype=np.int64)

# Columns are twice four orthonormal quaternions in one parity class,
# with harmless signs chosen to make the opposite basis a Walsh transform.
PLUS=np.array([[-1,-1,-1,1],[1,1,-1,1],[1,-1,1,1],[-1,1,1,1]],dtype=np.int64)
HNUM=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]],dtype=np.int64)
assert np.array_equal(PLUS.T@PLUS,4*np.eye(4,dtype=np.int64))
MINUS2=PLUS@HNUM
assert np.all(MINUS2%2==0)
MINUS=MINUS2//2
assert np.all(abs(MINUS)==1)
for Q in [PLUS,MINUS]:
    labels=Q[1:,:]*Q[0,:]
    prods=np.prod(labels,axis=0)
    assert np.all(prods==prods[0])
assert np.prod(PLUS[1:,0]*PLUS[0,0]) != np.prod(MINUS[1:,0]*MINUS[0,0])
assert np.array_equal(PLUS.T@MINUS,2*HNUM)

# U4 maps quaternion coefficient columns to normalized Choi vectors of
# U(q)=q0 I+i(q1 X+q2 Y+q3 Z). Its entries are Gaussian integers /(2 sqrt(2)).
UR=np.empty((4,4),dtype=np.int64);UI=UR.copy()
for k,(q0,q1,q2,q3) in enumerate(PLUS.T):
    UR[:,k]=[q0,q2,-q2,q0]
    UI[:,k]=[q3,q1,q1,-q3]

def gkron(ar,ai,br,bi):
    return np.kron(ar,br)-np.kron(ai,bi),np.kron(ar,bi)+np.kron(ai,br)
VR,VI=gkron(UR,UI,UR,UI)
VR,VI=gkron(VR,VI,UR,UI)
# New coordinates: g=a1 xor a2 xor a3, x=a1 xor a2, y=a2 xor a3.
cols=[(g^y)*16+(g^x^y)*4+(g^x) for g,x,y in itertools.product(range(4),repeat=3)]
VR=VR[:,cols];VI=VI[:,cols]
assert np.array_equal(VR.T@VR+VI.T@VI,512*np.eye(64,dtype=np.int64))
assert not np.any(VR.T@VI-VI.T@VR)

def identify(r,i):
    nz=(r!=0)|(i!=0)
    assert np.all(nz.sum(axis=0)==1)
    rows=np.argmax(nz,axis=0);x=int(rows[0])
    assert np.array_equal(rows,np.arange(64)^x)
    rr=r[rows,np.arange(64)];ii=i[rows,np.arange(64)]
    assert (abs(int(rr[0])),abs(int(ii[0]))) in [(512,0),(0,512)]
    z=0
    for k in range(6):
        j=1<<k
        if (rr[j],ii[j])==(-rr[0],-ii[0]):z|=1<<k
        else:assert (rr[j],ii[j])==(rr[0],ii[0])
    for j in range(64):
        s=(-1)**((j&z).bit_count())
        assert rr[j]==s*rr[0] and ii[j]==s*ii[0]
    return x|(z<<6)

# Images of X,Z on physical B1,A1,B2,A2,B3,A3. This check is exact.
images=[]
for k in range(6):
    bit=1<<(5-k)
    for p in ['X','Z']:
        if p=='X':wr,wi=VR[np.arange(64)^bit],VI[np.arange(64)^bit]
        else:
            signs=np.where(np.arange(64)&bit,-1,1)
            wr,wi=VR*signs[:,None],VI*signs[:,None]
        r=VR.T@wr+VI.T@wi;i=VR.T@wi-VI.T@wr
        images.append(identify(r,i))
assert images==[1148,2216,3304,1108,1407,2730,4074,1365,1331,2594,3874,1297]
inv={}
for mask in range(4096):
    v=0
    for k in range(12):
        if (mask>>k)&1:v^=images[k]
    assert v not in inv
    inv[v]=mask

def physical_support(a):
    v=inv[(a&15)|((a>>4)<<6)]
    support=0
    for k in range(6):
        if (v>>(2*k))&3:support|=1<<(5-k)
    return support

SUPPORT=[physical_support(a) for a in range(256)]
def causal(a,b):
    v=SUPPORT[a]|SUPPORT[b]
    return not(v&2) and (not(v&8) or bool(v&1)) and (not(v&32) or bool(v&5))

def classify(x,z):
    a=((x>>4)&15)|(((z>>4)&15)<<4)
    b=(x&15)|((z&15)<<4)
    return causal(a,b)

# Four exact reduced process projections, each divided by 256 here.
p=np.diag([4,0,0,0]).astype(np.int64);q=np.ones((4,4),dtype=np.int64);I=4*np.eye(4,dtype=np.int64)
ES=list(itertools.product([0,1],repeat=2))
def cat(e,s):
    if s==0:return np.kron(p if e[0] else I-p,p if e[1] else I-p)
    return np.kron(q if e[1] else I-q,q if e[0] else I-q)
PIS=[sum((np.kron(cat(e,sl),cat(e,sr)) for e in ES),np.zeros((256,256),dtype=np.int64)) for sl,sr in itertools.product(range(2),repeat=2)]
for pn in PIS:
    assert np.array_equal(pn,pn.T)
    assert np.array_equal(pn@pn,256*pn)
    assert int(np.trace(pn))==25600

def check_dd(MN,MD,L):
    """M=MN/MD = (L/2^24)(L/2^24)^t + R; prove R>0 by exact DD."""
    scale=2**48
    assert scale%MD==0
    assert np.array_equal(MN,MN.T)
    assert not np.any(np.triu(L,1))
    maxm=int(abs(MN).max())*(scale//MD)
    lbound=max(sum(abs(int(x)) for x in row) for row in L)**2
    assert maxm+lbound<INTMAX
    R=MN*(scale//MD)-L@L.T
    assert int(abs(R).max())*256<INTMAX
    margins=np.diag(R)-(abs(R).sum(axis=1)-abs(np.diag(R)))
    assert np.all(margins>0)
    return int(margins.min())

up=np.load(ROOT/'three_call_upper_certificate.npz',allow_pickle=False)
ZN=up['Z'];Ls=up['L'];coeffs=up['coefficients'];DEN=2**36
assert ZN.dtype==np.int64 and ZN.shape==(256,256)
rebuild=np.eye(256,dtype=np.int64)*(455*2**27)
seen=set()
for x,z,n in coeffs:
    x,z,n=int(x),int(z),int(n)
    assert (x,z) not in seen;seen.add((x,z))
    assert 0<=x<256 and 0<=z<256 and n
    assert (x&z).bit_count()%2==0 and not classify(x,z)
    phase=(-1)**(((x&z).bit_count()//2)%2)
    signs=np.array([phase*(-1)**((z&int(j)).bit_count()) for j in J],dtype=np.int64)
    rebuild[J^x,J]+=n*signs
assert np.array_equal(ZN,rebuild)
upper_margins=[]
for pn,L in zip(PIS,Ls):
    upper_margins.append(check_dd(ZN-pn*(DEN//256),DEN,L))
assert int(np.trace(ZN))==256*(455*2**27)
upper=Fraction(16,25)*Fraction(455,512)
assert upper==Fraction(91,160)

lo=np.load(ROOT/'three_call_lower_certificate.npz',allow_pickle=False)
TN=lo['T'];LL=lo['L'];TD=2**int(lo['den_exponent'])
assert TN.shape==(4,256,256) and TN.dtype==np.int64
lower_margins=[check_dd(t,TD,L) for t,L in zip(TN,LL)]
ST=TN.sum(axis=0)
assert int(np.trace(ST))==4*TD
# Walsh extraction is an exact integer Pauli transform. Every forbidden coefficient must vanish.
for x in range(256):
    v=ST[J^x,J].copy()
    assert int(abs(v).max())*256<INTMAX
    for bit in [1,2,4,8,16,32,64,128]:
        w=v.reshape(-1,2*bit);a=w[:,:bit].copy();b=w[:,bit:].copy();w[:,:bit]=a+b;w[:,bit:]=a-b
    for z in range(256):
        if not classify(x,z):assert v[z]==0
        if (x&z).bit_count()%2:assert v[z]==0
assert int(np.trace(ST))==4*TD
Q=0
for t,pn in zip(TN,PIS):
    assert int(abs(t).max())*int(abs(pn).max())<INTMAX
    Q+=sum(int(x) for x in (t*pn).ravel())
lower=Fraction(4*Q,25*TD*256)
assert lower==Fraction(319447561849805,562949953421312)
assert lower>Fraction(5674,10000)
print(json.dumps({
 'verified':True,'arithmetic':'integer only; signed 64-bit overflow bounds checked',
 'upper':str(upper),'lower':str(lower),
 'upper_decimal':float(upper),'lower_decimal':float(lower),
 'upper_DD_numerators':upper_margins,'lower_DD_numerators':lower_margins,
 'DD_denominator':2**48,
 'native_process_ranks':[int(np.trace(p)//256) for p in PIS],
 'physical_Pauli_generator_images':images,
 'upper_Pauli_coefficients':len(coeffs)
},indent=2))
