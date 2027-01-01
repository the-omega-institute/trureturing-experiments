from fractions import Fraction as F
from itertools import combinations_with_replacement
# Exact p5 roots and positive weights (same algebraic data as #2117, repeated here).
from itertools import permutations

def p5(x): return x**5-5*x**3+4*x-1
boxes=[(-195408,-195407),(-115099,-115098),(27583,27584),(79073,79074),(203849,203850)]
assert all(p5(F(a,100000))*p5(F(b,100000))<0 for a,b in boxes)
assert all(-200000<a<b<200000 for a,b in boxes[:4]) and boxes[-1][0]>200000
# p5 mod2 has no root and is not divisible by x²+x+1; no factor degree ≤2.
def mod2_poly_rem(a,b):
 while a.bit_length()>=b.bit_length():a^=b<<(a.bit_length()-b.bit_length())
 return a
assert all(mod2_poly_rem(0b101001,q)!=0 for q in [0b10,0b11,0b111])
class I:
 def __init__(self,a,b=None):self.a=F(a);self.b=F(a if b is None else b)
 def __add__(self,v):
  if not isinstance(v,I):v=I(v)
  return I(self.a+v.a,self.b+v.b)
 __radd__=__add__
 def __neg__(self):return I(-self.b,-self.a)
 def __sub__(self,v):return self+(-v)
 def __mul__(self,v):
  if not isinstance(v,I):v=I(v)
  t=[self.a*v.a,self.a*v.b,self.b*v.a,self.b*v.b];return I(min(t),max(t))
 __rmul__=__mul__
 def __pow__(self,n):
  r=I(1)
  for _ in range(n):r=r*self
  return r
 def __repr__(self):return f'[{float(self.a):.9f},{float(self.b):.9f}]'
def determinant(A):
 z=I(0)
 for q in permutations(range(4)):
  t=I((-1)**sum(q[i]>q[j] for i in range(4) for j in range(i+1,4)))
  for i in range(4):t=t*A[i][q[i]]
  z=z+t
 return z
rs=[I(F(a,100000),F(b,100000)) for a,b in boxes[:4]]
C4=lambda t:t**4-4*t*t+I(2)
V=[[I(1) for t in rs],rs,[t*t for t in rs],[C4(t) for t in rs]]
b=[I(1),I(F(-51,100)),I(F(146,100)),I(F(34,100))]
det=determinant(V);nums=[determinant([[b[i] if j==k else V[i][j] for j in range(4)] for i in range(4)]) for k in range(4)]
assert det.b<0 and all(a.b<0 for a in nums) or det.a>0 and all(a.a>0 for a in nums)
print('p5 root boxes, mod2 irreducible and exact Cramer positivity:',det,nums)

# vertex 0 root; wires at 1 exponent1, 2 exponent2, 3 exponent4; 4 special exponent5.
edges={};faces=[]
def edge(i,j,h):
 assert i!=j;k=min(i,j),max(i,j);q=h if i<j else -h;key=(*k,q);edges[key]=q;return key,i,j,h
def rev(e):k,i,j,h=e;return k,j,i,-h
def face(e,f,g):
 assert e[2]==f[1] and f[2]==g[1] and g[2]==e[1] and len({e[1],f[1],g[1]})==3 and e[3]+f[3]+g[3]==0
 faces.append((e,f,g))
G={1:edge(0,1,0)};H={(1,1):edge(0,1,1)}
# gate c=a+b, inputs powers a at i, b at k; constrain copy and product via four triangles.
def gate(i,a,k,b,j):
 G[j]=edge(0,j,0);H[j,b]=edge(0,j,b);H[j,a+b]=edge(0,j,a+b)
 K=edge(k,j,0);L=edge(i,j,b)
 face(G[k],K,rev(G[j]));face(H[k,b],K,rev(H[j,b]));face(G[i],L,rev(H[j,b]));face(H[i,a],L,rev(H[j,a+b]))
 return K
gate(1,1,1,1,2);gate(2,2,2,2,3);K=gate(3,4,1,1,4)
# inverse h1 on special pair
L=edge(1,4,-1);H[4,-1]=edge(0,4,-1)
face(H[1,1],L,rev(G[4]));face(G[1],L,rev(H[4,-1]))
# copy h5 to vertex1 by previously registered gauge K, then invert.
H[1,5]=edge(0,1,5);face(H[1,5],K,rev(H[4,5]))
L=edge(1,4,-5);H[4,-5]=edge(0,4,-5)
face(H[1,5],L,rev(G[4]));face(G[1],L,rev(H[4,-5]))
assert len(edges)==22 and len(faces)==17
pairs={}
for i,j,h in edges:pairs.setdefault((i,j),set()).add(h)
D={0,1,2,4,5,6,10};diff={abs(a-b) for S in pairs.values() for a in S for b in S};assert diff==D
# exact #2117 weighted moments of p5 rotational roots. All cross-contact exponents in D.
E1,E2,E4=F(-51,100),F(146,100),F(34,100)
m={0:F(1),1:E1/2,2:(E2-2)/2,4:E4/2,5:(E1+1)/2,6:(E2+E1-E4)/2,10:(E2+2*E1-1)/2}
def add(A,B,s=1):
 C=A.copy()
 for p,(h,v) in B.items():
  if p in C:
   g,a=C[p];assert g==h;a+=s*v
   if a:C[p]=(h,a)
   else:del C[p]
  elif v:C[p]=(h,s*v)
 return C
def mul(A,B):
 C={}
 for (i,k),(h,a) in A.items():
  for (l,j),(g,b) in B.items():
   if k==l:C=add(C,{(i,j):(h+g,a*b)})
 return C
def diag(vs):return {(i,i):(0,F(1)) for i in vs}
lab=[diag([i]) for i in range(5)];ec={};tc=[];cert=[]
for key,h in edges.items():
 i,j,_=key
 for sign in [1,-1]:
  Q={(i,i):(0,F(1,5)),(j,j):(0,F(4,5)),(j,i):(h,F(2*sign,5)),(i,j):(-h,F(2*sign,5))};R=add(diag([i,j]),Q,-1)
  assert mul(Q,Q)==Q and mul(R,R)==R and not mul(Q,R)
  z=len(lab);lab.extend([Q,R]);ec[key,sign]=z;cert.append({z:1,z+1:1,i:-1,j:-1})
 cert.append({ec[key,1]:1,ec[key,-1]:1,i:-F(2,5),j:-F(8,5)})
for T in faces:
 vs=[e[1] for e in T];Q={(i,i):(0,F(1,3)) for i in vs}
 for _,i,j,h in T:Q[j,i]=(h,F(1,3));Q[i,j]=(-h,F(1,3))
 R=add(diag(vs),Q,-1);assert mul(Q,Q)==Q and mul(R,R)==R and not mul(Q,R)
 z=len(lab);lab.extend([Q,R]);tc.append(z);cert.append({z:1,z+1:1,**{i:-1 for i in vs}})
 c={z:1,**{i:-F(1,3) for i in vs}}
 for key,_,_,_ in T:c[ec[key,1]]=-F(5,12);c[ec[key,-1]]=F(5,12)
 cert.append(c)
# polynomial relation h5+h-5=h1+h-1+h0
S={0:G[4],1:H[4,1],-1:H[4,-1],5:H[4,5],-5:H[4,-5]};c={}
for a,s in [(5,1),(-5,1),(1,-1),(-1,-1),(0,-1)]:k=S[a][0];c[ec[k,1]]=s;c[ec[k,-1]]=-s
cert.append(c)
assert len(lab)==127
Gm={};ds=set()
for i,j in combinations_with_replacement(range(len(lab)),2):
 z=F(0)
 for (a,b),(h,v) in lab[i].items():
  if (b,a) in lab[j]:
   g,w=lab[j][b,a];d=abs(h+g);ds.add(d);assert d in m;z+=v*w*m[d]
 assert z>=0
 if z:Gm[i,j]=z
assert ds==D
def gv(i,j):return Gm.get((min(i,j),max(i,j)),F(0))
for c in cert:assert sum(a*b*gv(i,j) for i,a in c.items() for j,b in c.items())==0
for z in [*ec.values(),*tc]:assert gv(z,z+1)==0
for i,j in combinations_with_replacement(range(5),2):assert gv(i,j)==(i==j)
# literal weighted moment extraction from signed differences, normalized by 2*(2/5)^2=8/25
for a,b in [(0,1),(-1,1),(1,5)]:
 k,l=S[a][0],S[b][0];val=sum(F(s*t,4)*gv(ec[k,s],ec[l,t]) for s in [1,-1] for t in [1,-1]);assert val==F(8,25)*m[abs(a-b)]
print('5 vertices,',len(edges),'labelled edges,',len(faces),'faces,',len(lab),'labels,',len(lab)*(len(lab)+1)//2,'upper Gram,',len(Gm),'nonzero,',len(cert),'linear identities; moments 1,2,4 extracted exactly; pair differences',sorted(ds))
print('all labelled edges by physical pair:',sorted((k,sorted(v)) for k,v in pairs.items()))
from math import lcm
l=1
for a in Gm.values():l=lcm(l,a.denominator)
assert l==22500 and all((22500*v).denominator==1 for v in Gm.values())
print('actual Gram common denominator',l,'=150²')
# New compact principal submatrix: axes, four root gauges, initial H1, all triangle pairs.
initial={G[i][0] for i in [1,2,3,4]}|{H[1,1][0]}
selected=set(range(5))|{idx+x for key in initial for sign in [1,-1] for idx in [ec[key,sign]] for x in [0,1]}|{idx+x for idx in tc for x in [0,1]}
assert len(selected)==59
# express all missing edge factors as exact rational linear combinations of selected factors.
# dictionaries map original label index (must be selected) -> coefficient.
def addc(A,B,s=F(1)):
 C=A.copy()
 for i,v in B.items():
  C[i]=C.get(i,F(0))+s*v
  if not C[i]:del C[i]
 return C
def sc(A,s):return {i:s*v for i,v in A.items() if s*v}
def ip(A,B):return sum((a*b*gv(i,j) for i,a in A.items() for j,b in B.items()),F(0))
expr={i:{i:F(1)} for i in selected};Dedge={}
for key in initial:Dedge[key]=sc(addc(expr[ec[key,1]],expr[ec[key,-1]],-1),F(1,2))
zero_count=0;recon_count=0
for T,idx in zip(faces,tc):
 keys=[e[0] for e in T];known=[k for k in keys if k in Dedge];unknown=[k for k in keys if k not in Dedge]
 assert len(known)==2 and len(unknown)==1;k=unknown[0]
 for e in known:
  i,j,_=e
  # weighted complement of equal graph projection, linear identity
  C=addc({i:F(1,2),j:F(1,2)},Dedge[e],F(-5,4))
  assert ip(expr[idx],C)==0;zero_count+=1
 vs=[e[1] for e in T]
 d=sc(addc(expr[idx],{i:F(1,3) for i in vs},-1),F(6,5))
 for e in known:d=addc(d,Dedge[e],-1)
 Dedge[k]=d;i,j,_=k
 for s in [1,-1]:
  z=ec[k,s];q=addc({i:F(1,5),j:F(4,5)},d,s)
  r=addc({i:F(1),j:F(1)},q,-1)
  expr[z]=q;expr[z+1]=r
  for idx0,v in [(z,q),(z+1,r)]:
   diff=addc({idx0:F(1)},v,-1);assert ip(diff,diff)==0;recon_count+=1
assert set(expr)==set(range(127)) and len(Dedge)==22 and recon_count==68 and zero_count==34
for i,j in combinations_with_replacement(range(127),2):assert ip(expr[i],expr[j])==gv(i,j)
S=sorted(selected);assert len(S)*(len(S)+1)//2==1770
l2=1;nz=0
for i,j in combinations_with_replacement(S,2):v=gv(i,j);l2=lcm(l2,v.denominator);nz+=bool(v)
print('59-label principal submatrix:',len(S),'labels,',1770,'upper entries,',nz,'nonzero, denominator',l2)
print('exact synthetic-edge calibration:',zero_count,'graph complement zero contacts,',recon_count,'recovered label norm-zero identities,',8128,'extended Gram comparisons')
