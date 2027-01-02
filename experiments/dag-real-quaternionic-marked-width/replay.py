from itertools import product
# signed quaternion units represented by 0, ±1, ±2(i), ±3(j), ±4(k).
tab=[[1,2,3,4],[2,-1,4,-3],[3,-4,-1,2],[4,3,-2,-1]]
def mul(a,b):
 if not a or not b:return 0
 return (1 if a*b>0 else -1)*tab[abs(a)-1][abs(b)-1]
def conj(a):return a if abs(a)<=1 else -a
# monomial matrix: input column -> (output row, signed unit)
def eye(n):return tuple((i,1) for i in range(n))
def scale(M,s):return tuple((i,mul(s,a)) for i,a in M)
def mm(A,B):return tuple((A[i][0],mul(A[i][1],a))for i,a in B)
def ten(A,B):
 return tuple((i*len(B)+j,mul(a,b))for i,a in A for j,b in B)
X=((1,1),(0,1));Z=((0,1),(1,-1));J=mm(X,Z)
L=lambda a:tuple((abs(mul(a,b))-1,1 if mul(a,b)>0 else -1)for b in range(1,5))
R=lambda a:tuple((abs(mul(b,a))-1,1 if mul(b,a)>0 else -1)for b in range(1,5))
def realify(A):
 # complex units signed 1 or i
 out=[]
 for i,a in A:
  assert abs(a) in (1,2)
  if abs(a)==1:out.extend([(2*i,a),(2*i+1,a)])
  else:out.extend([(2*i+1,a//2),(2*i,-a//2)])
 return tuple(out)
def blockmat(blocks,n):
 idx={}; dims=[len(m[0][1]) for m in blocks]
 for j,block in enumerate(blocks):
  for label,M in block:
   out=eye(1)
   for k,d in enumerate(dims):out=ten(out,M if k==j else eye(d))
   idx[label]=out
 return [idx[i]for i in range(n)]
def make(s,r,Q,field):
 n=2*s+r;d=2**s
 complex_type=any(Q[2*s:])
 odd=sum(Q[2*i]*Q[2*i+1]for i in range(s))%2
 cx=field=='C' or complex_type
 blocks=[];anis=[]
 for i in range(s):
  a,b=Q[2*i:2*i+2]
  if a and b:
   if cx:blocks.append([(2*i,scale(X,2)),(2*i+1,scale(Z,2))])
   else:anis.append(i)
  else:
   x,y=(J,Z) if a else (X,J) if b else (X,Z)
   blocks.append([(2*i,x),(2*i+1,y)])
 while len(anis)>=2:
  i,j=anis[:2];anis=anis[2:]
  blocks.append([(2*i,L(2)),(2*i+1,L(3)),(2*j,R(2)),(2*j+1,R(3))])
 if anis:
  i=anis[0]
  if field=='H':blocks.append([(2*i,((0,2),)),(2*i+1,((0,3),))])
  else:blocks.append([(2*i,L(2)),(2*i+1,L(3))])
 # radical factors are scalar, placed after computing dimension
 M=blockmat(blocks,2*s)
 dim=len(M[0])
 M += [scale(eye(dim),2 if e else 1)for e in Q[2*s:]]
 if field=='R' and complex_type:M=list(map(realify,M))
 expected=d if field=='C' else (2*d if (complex_type or odd) else d) if field=='R' else (d//2 if odd and not complex_type else d)
 assert len(M[0])==expected
 return M
def direct_carrier(n,Q):
 # presentation with x_i² z^-q_i, z², central commutators and pair commutators
 z=n+1
 comm=lambda i,j:[i,j,-i,-j]
 W=[([i+1,i+1]+([-z] if Q[i] else []),i,1)for i in range(n)]
 W += [([z,z],None,0)]
 W += [(comm(z,i+1),None,0)for i in range(n)]
 W += [(comm(i+1,j+1)+([-z] if i%2==0 and j==i+1 and i<2*s else []),None,0)for i in range(n)for j in range(i+1,n)]
 W += [(comm(1,2)+[-z],i,-1)for i in range(n) if Q[i]]
 # oriented chain of triangle and edge coefficients, literal fresh labels
 nextv=2*(n+1)+1
 base=lambda k:[0,2*k-1,2*k,0]
 def edge(a,b):return (min(a,b),max(a,b)),1 if a<b else -1
 flags=set(); rows=set(); chains=[{}for _ in range(n)]
 def ins(dic,key,v):dic[key]=dic.get(key,0)+v
 for word,owner,sgn in W:
  v=[]
  for k in word:v.extend((base(abs(k)) if k>0 else base(abs(k))[::-1])[:-1])
  N=len(v);src=list(range(nextv,nextv+N));apex=nextv+N;nextv+=N+1
  for j in range(N):
   l=(j+1)%N
   for tr,sign in [((src[j],src[l],v[l]),-1),((src[j],v[l],v[j]),-1),((apex,src[j],src[l]),1)]:
    F=tuple(sorted(tr));assert len(set(F))==3
    for a,b,c in product(tr,repeat=3):
     if len({a,b,c})!=3:continue
     E=tuple(sorted((a,b)));flag=(a,E,F);assert flag not in flags;flags.add(flag)
     par=(-1)**(sum(tr.index(x)>tr.index(y) for x,y in [(a,b),(a,c),(b,c)]))
     for pair,eps in [((0,a,E),1),((1,a,F),-1),((2,E,F),1)]:
      rows.add(pair)
      if owner is not None:ins(chains[owner],pair,sgn*sign*par*eps)
 for i,C in enumerate(chains):
  expected={};p=base(i+1)
  for a,b in zip(p,p[1:]):
   E,_=edge(a,b);ins(expected,(0,a,E),2);ins(expected,(0,b,E),-2)
  assert {k:v for k,v in C.items()if v}==expected
 return len(flags),len(rows)
panels=0;rels=0;carriers=0;flags=0
for s in range(1,4):
 for r in range(3):
  n=2*s+r
  for Q in product([0,1],repeat=n):
   for field in ('R','C','H'):
    M=make(s,r,Q,field);I=eye(len(M[0]))
    for i,m in enumerate(M):
     assert sorted(a for a,_ in m)==list(range(len(I)))
     assert mm(m,m)==scale(I,-1 if Q[i] else 1);rels+=1
     for j in range(i+1,n):
      sign=-1 if i%2==0 and j==i+1 and i<2*s else 1
      assert mm(m,M[j])==scale(mm(M[j],m),sign);rels+=1
    panels+=1
   if s==1 or (s==2 and r==0):
    f,row=direct_carrier(n,Q);carriers+=1;flags+=f
print('PASS',panels,'field-width panels',rels,'generator relations',carriers,'literal carriers',flags,'flags')
