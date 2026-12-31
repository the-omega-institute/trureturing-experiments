#!/usr/bin/env python3
"""Exact rational enclosure + fraction-free Sylvester positivity, no floating point."""
from fractions import Fraction as F
from pathlib import Path
import json,itertools as it,time
D=json.load(open(Path(__file__).parent/'certificate.json'));start=time.time()
def f(x):return 9*x**3-36*x*x+36*x-8
lo,hi=F(2),F(3);assert f(lo)<0<f(hi)
for _ in range(200):
 m=(lo+hi)/2
 if f(m)<0:lo=m
 else:hi=m
# f derivative 9(3x-2)(x-2)>0 for x>2; this encloses its largest real root.
mid=(lo+hi)/2
scale=10**24;eps=F(1,10**10);shift=eps*scale;assert shift.denominator==1
def bareiss(A):
 prev=1;mins=[]
 for k in range(len(A)):
  p=A[k][k];assert p>0,(k,'nonpositive pivot')
  mins.append(len(str(p)))
  for i in range(k+1,len(A)):
   for j in range(i,len(A)):
    z,rem=divmod(p*A[i][j]-A[k][i]*A[k][j],prev);assert rem==0
    A[i][j]=A[j][i]=z
  prev=p
 return mins
for key,r in [('parent_gram',20),('marginal_gram',127)]:
 A=[[0]*r for _ in range(r)];err=F(0)
 for (i,j),z in zip(it.combinations_with_replacement(range(r),2),D[key]):
  a,b,c=map(F,z);val=a*mid*mid+b*mid+c
  rounded=(val*scale).__floor__()
  entryerr=abs(val-F(rounded,scale))+(6*abs(a)+abs(b))*(hi-lo)/2
  err=max(err,entryerr);A[i][j]=A[j][i]=rounded
 assert r*err<eps
 for i in range(r):A[i][i]-=int(shift)
 # Exact shifted rational approximation SPD. Difference in operator norm <= r*err < epsilon.
 digits=bareiss(A)
 print(key,'PASS',r,'positive integer Bareiss leading determinants', 'maxdigits',max(digits),'entry-error bound <',F(1,scale)*2 if err<F(2,scale) else err,'sec',time.time()-start,flush=True)
print('both actual cubic-field Gram matrices strictly positive; no floating-point steps',flush=True)
