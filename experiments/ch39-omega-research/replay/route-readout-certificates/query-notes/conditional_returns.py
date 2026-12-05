"""Compare the twelve separate rational rays before the return test averages them."""
from pathlib import Path
import runpy
from flint import fmpq,fmpq_mat
from itertools import product
g=runpy.run_path(str(Path(__file__).with_name('reflected_sign_memory.py')))
def mul(a,b):
    r,x,y,z=a;t,i,j,k=b
    return (r*t-x*i-y*j-z*k,r*i+x*t+y*k-z*j,r*j-x*k+y*t+z*i,r*k+x*j-y*i+z*t)
def bar(q):return (q[0],-q[1],-q[2],-q[3])
unit=[tuple(int(i==j) for i in range(4)) for j in range(4)]
rays=unit+[(1,*s) for s in product((-1,1),repeat=3)]
def coords(q):
    n=sum(x*x for x in q)
    return fmpq_mat([[fmpq(sum(x*y for x,y in zip(q,mul(mul(a,q),bar(b)))),n)] for a,b in product(unit[1:],repeat=2)])
k=g['k'];d=g['skew'];c=g['corr'];lines=[]
for q in rays:
    v=coords(q);x=(v.transpose()*(k*k-k)*v)[0,0]/4;y=-(v.transpose()*d*d*v)[0,0]/4
    lines.append((x,y))
    print(q,'intercept/slope magnitude',x,y,'root',str(x/y) if y else None)
assert sum(x-c*y for x,y in lines)==0
assert all(abs(x)>y>0 for x,y in lines)
positive=[i for i,(x,y) in enumerate(lines) if x>0]
signed_sum=lambda k:sum((1 if x>0 else -1)*r[k] for r in lines for x,y in [r])
A=signed_sum(0)/24;B=signed_sum(1)/24
print('one-bit positive set',positive,'advantage intercept/slope',A,B,'at equality',A-c*B)
print('worst-case labelled advantage',A-abs(B))
