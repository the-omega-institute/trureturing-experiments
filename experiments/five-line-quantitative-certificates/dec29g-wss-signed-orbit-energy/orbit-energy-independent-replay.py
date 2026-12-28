# Independent exact two-level orbit-energy versus primitive Ramanujan calculation.
from math import gcd
from itertools import combinations
W=[[0]*5,[0,0,-1,0,1],[0,0,0,-1,1],[0,1,-1,0,0],[0,1,0,-1,0]]
def divisors(q):return [i for i in range(1,q+1)if q%i==0]
def mu(q):
 s=1;p=2
 while p*p<=q:
  if q%p==0:q//=p;s=-s
  else:p+=1;continue
  if q%p==0:return 0
  p+=1
 return -s if q>1 else s
def ram(q,j):return sum(d*mu(q//d)for d in divisors(gcd(q,abs(j))))
C=dict(panels=0,cells=0,refinements=0,orbits=0,evenzero=0,energy=0,closed=0,uniform=0)
def T(R):return (2*R+[0,-2,-4,4,2][R%5])//5
for p,k in [(3,1),(3,2),(3,3),(7,1),(7,2),(11,1),(13,1),(17,1)]:
 q=p-1;n=p**k;h=n//p;M=p*n
 g=next(i for i in range(1,p) if len({pow(i,j,p)for j in range(q)})==q)
 tau=pow(g,p**k,M)
 def ww(b,R):return W[R%5][b%5]
 def table(R):return [[ww(pow(tau,t,R)*pow(1+p,a,R)%R,R)for t in range(q)]for a in range(R//p)]
 fine=table(M);coarse=table(n)
 for a in range(n):
  for t in range(q):assert fine[a][(t+q//2)%q]==-fine[a][t];C['cells']+=1
 for a in range(h):
  for t in range(q):assert sum(fine[a+j*h][t]for j in range(p))==coarse[a][t];C['refinements']+=1
 vals={}
 for d in divisors(q):
  def V(R):
   units=set(i for i in range(1,R)if i%p);G=pow(tau,q//d,R);v=0
   while units:
    i=min(units);O={i*pow(G,j,R)%R for j in range(d)}
    assert len(O)==d and O<=units;units-=O;v+=sum(ww(b,R)for b in O)**2
   return v
  A,B=V(M),V(n);v=(q//d)*h*(p*A-B);assert v>=0;vals[d]=v;C['orbits']+=1
  if d%2==0:assert A==B==0;C['evenzero']+=1
 ans=sum(mu(d)*vals[d]for d in vals)
 # Distinct independent representation: exact Ramanujan Fourier trace of sibling differences.
 direct=0
 for a in range(h):
  for j,l in combinations(range(p),2):
   dif=[fine[a+j*h][t]-fine[a+l*h][t]for t in range(q)]
   direct+=h*sum(dif[t]*dif[z]*ram(q,t-z)for t in range(q)for z in range(q))
 assert direct==ans and 0<=ans<=vals[1];C['energy']+=1
 for R in [M,n,h]:
  assert T(R)==sum(ww(b,R)**2 for b in range(R))
 Wf=T(M)-T(n);Wc=T(n)-T(h);assert vals[1]==q*h*(p*Wf-Wc);C['closed']+=1
 if p>=7:assert 5*(p*Wf-Wc)<2*p**(k+2);C['uniform']+=1
 C['panels']+=1
print(C)
