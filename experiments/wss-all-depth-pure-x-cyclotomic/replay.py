from itertools import product
from math import comb
def reduce(c,F,p):
    d=len(F); c=(list(c)+[0]*d)[:d]
    for i in range(d):
        q,c[i]=divmod(c[i],p)
        for j in range(2,d-i): c[i+j]+=q*F[j]
    return c
def mul(A,B,F,p):
    d=len(F); c=[0]*d
    for i,a in enumerate(A):
        for j in range(d-i): c[i+j]+=a*B[j]
    return reduce(c,F,p)
def ordt(A):
    return next((i for i,v in enumerate(A) if v),len(A))
def formula(p,a,d):
    es=[(p-1)*p**j for j in range(a-1)]
    total=int(p**(a-1)>=d)
    for h in range(2,d-1):
        v=1+sum(min(h,e) for e in es)
        if v>=d: total+=(p-1)*p**(d-2-h)
        elif h in es:
            t=h+d-v
            assert h<t<=d-1
            total+=p**(d-1-t)
    return total
panels=tuples=valuation=0
for p,limit in [(3,12),(5,8),(7,7),(11,6)]:
  for d in range(4,limit+1):
    for a in range(2,5):
      es=[(p-1)*p**j for j in range(a-1)]
      m=p**(a-1); P=[0]+[comb(m,i) if i<=m else 0 for i in range(1,d)]
      count=0
      for digits in product(range(p),repeat=d-3):
        F=[0,0,*digits,0]
        h=ordt(F); f=reduce(P,F,p); count+=not any(f);tuples+=1
        # Compute cyclotomic factors in truncated integer polynomials.
        v=1
        for j,e in enumerate(es):
          A=[sum(comb(k*p**j,i) if i<=k*p**j else 0 for k in range(p)) for i in range(d)]
          ordphi=ordt(reduce(A,F,p)); v+=ordphi
          if h!=e:assert ordphi==min(h,e,d)
          valuation+=1
        assert ordt(f)==min(v,d)
      assert count==formula(p,a,d),(p,a,d,count,formula(p,a,d))
      panels+=1
print('PASS',dict(panels=panels,tuples=tuples,valuation=valuation))
print('p3 d8:',[formula(3,a,8)*9 for a in range(2,6)])
