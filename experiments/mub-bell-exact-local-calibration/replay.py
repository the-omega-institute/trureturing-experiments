from fractions import Fraction as F
from itertools import product, combinations
from math import comb
def f(x):return 18*(x-1)**3-9*(x-1)-1
ints=[(F(35,100),F(36,100)),(F(88,100),F(89,100)),(F(175,100),F(176,100))]
assert [(f(a)>0,f(b)>0) for a,b in ints]==[(False,True),(True,False),(False,True)]
labels=[(F(0),F(0))]+ints
def dist(j,ab):
 a,b=ab; return (max(F(0),a-j,j-b),max(abs(j-a),abs(j-b)))
for j,h in enumerate([0,2,3,3]):
 assert all(dist(j,labels[h])[1]<dist(j,v)[0] for i,v in enumerate(labels) if i!=h)
assert [comb(3,j)*5**(3-j) for j in range(4)]==[125,75,15,1]
assert 1+216*(3+4)/2==757 and 1+(4+3*36)/2==57
# Binary quadratic arithmetic a+b sqrt(3)
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y):return (x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def sc(t,x):return (t*x[0],t*x[1])
assert F(17,10)**2<3<F(18,10)**2
binary=[(F(0),F(0)),(F(3,2),-F(1,2)),(F(3,2),F(1,2))]
bints=[(F(0),F(0)),(F(3,5),F(13,20)),(F(47,20),F(12,5))]
for j,h in enumerate([0,1,2,2]):
 assert all(dist(j,bints[h])[1]<dist(j,v)[0] for i,v in enumerate(bints) if i!=h)
s=(F(0),F(0))
for j,h in enumerate([0,1,2,2]):
 u=add((F(j),F(0)),sc(-1,binary[h]))
 s=add(s,sc(comb(3,j),mul(u,u)))
assert s==(9,-F(9,2)) and 1+(6+3*4)/2==10
rows_checked=pairs_checked=counts=0
for k in range(2,5):
 for n in range(2,6):
  rows=list(product(range(n),repeat=k))
  S=F(k)+F(k*k-k,n)
  for a in rows:
   assert sum(S*(a==b)+sum(x==y for x,y in zip(a,b)) for b in rows)==S+k*n**(k-1)
   rows_checked+=1
  for a in rows[:min(n,len(rows))]:
   assert [sum(sum(x==y for x,y in zip(a,b))==j for b in rows) for j in range(k+1)]==[comb(k,j)*(n-1)**(k-j) for j in range(k+1)]
   counts+=1
for n in range(2,8):
 groups=[[(tuple(zip(I,s))) for I in combinations(range(3),k) for s in product(range(n),repeat=k)] for k in (2,3)]
 S=[2+F(2,n),3+F(6,n)]
 quotient=[[4*n+S[0],2*n*n],[6*n,3*n*n+S[1]]]
 for i,A in enumerate(groups):
  for a in A:
   for j,B in enumerate(groups):
    assert sum(len(set(a)&set(b))+(S[i] if i==j and a==b else 0) for b in B)==quotient[i][j]
    pairs_checked+=1
print('PASS cubic isolation, nearest intervals, exact binary field, row sums',rows_checked,'deterministic count panels',counts,'pair/triple quotient panels',pairs_checked)
