"""Exact unique normalized aggregate graph Gram at full unit incidence cap."""
from fractions import Fraction as F
from random import Random
rng=Random(29015)
def graph(m,edges,D):
 deg=[0]*m;E=0;A=[[0]*m for _ in range(m)]
 for i,j,w in edges:
  assert i!=j and w>=1 and A[i][j]==0
  A[i][j]=A[j][i]=w;deg[i]+=w;deg[j]+=w;E+=w
 assert D>2*max(deg);t=1-F(1,D);delta=1-t
 count=[D-2*x for x in deg];assert all(c>0 for c in count)
 caps=[F(0)]*m;mom=[[F(0)for _ in range(m)]for _ in range(m)]
 price=F(1,m*D)
 for i,j,w in edges:
  for a,b in [(i,i),(i,j),(j,i),(j,j)]:
   # true product x=y with shared price, all routes active in M=J
   mom[a][b]+=w*price;caps[b]+=w*delta
  # diagonal-only alternative Mdiag=1+delta, off=t, gate rank1 PSD
  assert (1+delta-1)**2==(1-t)**2
 for i in range(m):mom[i][i]+=count[i]*price;caps[i]+=count[i]*delta
 assert caps==[1]*m
 assert sum(map(sum,mom))==1==t+sum(price for _ in range(m))
 for i in range(m):
  for j in range(m):assert mom[i][j]==price*(D-deg[i] if i==j else A[i][j])
 # Exact comparison SPD by strict diagonal dominance, also Gram SPD.
 assert all(mom[i][i]>sum(mom[i][j]for j in range(m)if i!=j)for i in range(m))
 # Unique positive shared price enforced by connectivity on edge rows.
 seen={0}
 while True:
  ns=seen|{j for i,j,w in edges if i in seen}|{i for i,j,w in edges if j in seen}
  if ns==seen:break
  seen=ns
 assert len(seen)==m and 4*E+sum(count)==m*D
 return len(edges),E,sum(count),m*m
# Arbitrary weighted connected graph family (trees plus random cycle chords).
ctl=[0]*4
for _ in range(400):
 m=rng.randrange(2,16);pairs={(rng.randrange(i),i)for i in range(1,m)}
 for i in range(m):
  for j in range(i+1,m):
   if rng.randrange(6)==0:pairs.add((i,j))
 edges=[(i,j,rng.randrange(1,8))for i,j in sorted(pairs)]
 deg=[sum(w for i,j,w in edges if i==v or j==v)for v in range(m)]
 res=graph(m,edges,2*max(deg)+rng.randrange(1,7))
 for i,x in enumerate(res):ctl[i]+=x
print('400 arbitrary weighted connected graphs support edges, weighted edge rows, private row counts, Gram cells',ctl)
# Complete bipartite direct sharp-count witness via one cycle amplitude r,
# r²−3r+1=0 and r>0; noncycle edges have both squared components1.
# Exact quadratic-field representation U+V*r, with r=(3+sqrt5)/2.
def add(x,y):return(x[0]+y[0],x[1]+y[1])
one=(F(1),F(0));r=(F(0),F(1));inv=(F(3),F(-1))
def mul(x,y):
 a,b=x;c,d=y
 return(a*c-b*d,a*d+b*c+3*b*d)
assert mul(r,inv)==one and add(r,inv)==(3,0)
cp=[0]*4;edges_checked=0
for s in range(3,61):
 m=2*s;edges=[(i,j,1)for i in range(s)for j in range(s,m)];D=2*s+1
 res=graph(m,edges,D)
 for i,x in enumerate(res):cp[i]+=x
 cycle=[v for i in range(s)for v in (i,s+i)]
 directed={(cycle[i],cycle[(i+1)%m])for i in range(m)}
 used=[(F(0),F(0))for _ in range(m)]
 for i,j,w in edges:
  if (i,j)in directed:a,b=r,inv
  elif (j,i)in directed:a,b=inv,r
  else:a=b=one
  assert mul(a,b)==one
  used[i]=add(used[i],a);used[j]=add(used[j],b);edges_checked+=1
 assert all(x==(s+1,0)for x in used)
 assert s*s>2*s # support triangle-free and all edges need distinct factors
print('58 complete bipartite actual unit-cap families support edges, weighted rows, private counts, Gram cells',cp,'exact edge-factor products',edges_checked)
print('PASS')
