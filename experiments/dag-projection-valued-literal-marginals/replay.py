from fractions import Fraction as F
from itertools import permutations,product
from collections import defaultdict,Counter
from functools import lru_cache
import sympy as s

# Explicit finite projection-affine system for a known game solution.
def magic():
 X=s.Matrix([[0,1],[1,0]]);Z=s.diag(1,-1);Id=s.eye(2)
 kr=s.kronecker_product;I=s.eye(4);O=s.zeros(4)
 M=[kr(X,Id),kr(Id,X),kr(X,X),kr(Id,Z),kr(Z,Id),kr(Z,Z),kr(X,Z),kr(Z,X),-kr(X*Z,X*Z)]
 contexts=[((0,1,2),1),((3,4,5),1),((6,7,8),1),((0,3,6),1),((1,4,7),1),((2,5,8),-1)]
 for ids,p in contexts:
  A,B,C=[M[i] for i in ids]
  assert A*B==B*A and A*C==C*A and B*C==C*B and A*B*C==p*I
 assert not any(all(v[i]*v[j]*v[k]==p for (i,j,k),p in contexts) for v in product([-1,1],repeat=9))
 vals=[];rows=[]
 def pr(P):
  assert P==P.T and P*P==P
  vals.append(P);return len(vals)-1
 def eq(terms,rhs):
  assert sum((c*vals[i] for i,c in terms),O)==rhs*I
  rows.append((tuple(terms),rhs))
 def part(ids):
  if not ids: eq([],1);return
  if len(ids)==1:eq([(ids[0],1)],1);return
  if len(ids)==2:eq([(ids[0],1),(ids[1],1)],1);return
  p=pr(vals[ids[0]]+vals[ids[1]]);eq([(ids[0],1),(ids[1],1),(p,-1)],0)
  for j in ids[2:-1]:
   q=pr(vals[p]+vals[j]);eq([(p,1),(j,1),(q,-1)],0);p=q
  eq([(p,1),(ids[-1],1)],1)
 var={(i,e):pr((I+e*A)/2) for i,A in enumerate(M) for e in [-1,1]}
 for i in range(9):part([var[i,-1],var[i,1]])
 for ids,p in contexts:
  asg=[]
  for v in product([-1,1],repeat=3):
   if v[0]*v[1]*v[2]!=p:continue
   P=I
   for i,e in zip(ids,v):P=P*vals[var[i,e]]
   q=pr(P);asg.append(q)
   for i,e in zip(ids,v):
    bad=var[i,-e];sl=pr(I-P-vals[bad]);eq([(q,1),(bad,1),(sl,1)],1)
  part(asg)
 return rows,vals,4

def bounded(rows,vals=None):
 new=[];nn=[];copies=defaultdict(list);t=0
 for row,rhs in rows:
  assert len(row)<=3 and all(abs(c)==1 for _,c in row) and rhs in [0,1]
  w=[]
  for i,c in row:
   copies[i].append(t);w.append((t,c))
   if vals is not None:nn.append(vals[i])
   t+=1
  new.append((tuple(w),rhs))
 for ids in copies.values():
  for a,b in zip(ids,ids[1:]):new.append((((a,1),(b,-1)),0))
 counts=Counter(i for row,_ in new for i,c in row)
 assert max(counts.values(),default=0)<=3
 return new,(nn if vals is not None else None),t

def gated(rows,vals=None):
 rows,vals,t=bounded(rows,vals);n=len(rows);k=2*n;r=t+4*n
 m=tuple(rhs for _,rhs in rows)+(1,)*n
 cols=[{} for _ in range(r)]
 for j,(row,rhs) in enumerate(rows):
  for i,c in row:cols[i][j]=c
 for j in range(n):
  g=n+j
  cols[t+4*j]={g:1}
  cols[t+4*j+1]={j:1,g:2}
  cols[t+4*j+2]={j:16,g:2}
  cols[t+4*j+3]={j:-16,g:2}
 x=[F(1,2)]*t;signed=[F(0)]*t
 for j,(row,rhs) in enumerate(rows):
  d=F(rhs)-sum(c*F(1,2) for _,c in row);p=F(1,16);q=F(1,16)+max(d-p,0)/16;z=F(1,16)+max(p-d,0)/16
  g=1-2*(p+q+z);x.extend([g,p,q,z]);signed.extend([F(1-2*rhs),F(rhs),F(0),F(0)])
 assert min(x)>0 and max(x)<1
 def Ax(u):
  out=[F(0)]*k
  for a,v in zip(cols,u):
   for j,c in a.items():out[j]+=c*v
  return tuple(out)
 assert Ax(x)==Ax(signed)==m
 # matrix witness in real/rational d if given.
 matrices=None
 if vals is not None:
  d=vals[0].rows;I=s.eye(d);O=s.zeros(d)
  matrices=vals+[p for j in range(n) for p in (I,O,O,O)]
  assert all(P==P.T and P*P==P for P in matrices)
  coeff=[O.copy() for _ in range(k)]
  for a,v in zip(cols,matrices):
   for j,c in a.items():coeff[j]+=c*v
  assert all(A==b*I for A,b in zip(coeff,m))
 return cols,m,x,signed,matrices,n,t

def chart(rows,vals=None):
 cols,m,x,signed,matrices,n,t=gated(rows,vals);k=len(m);r=len(cols)
 words=[tuple((j,1 if c>0 else -1) for j,c in sorted(a.items()) for _ in range(abs(c))) for a in cols]
 assert max(map(len,words))<=18 and all(words)
 d=matrices[0].rows if matrices is not None else 0
 if matrices is not None:I=s.eye(d);M0=s.zeros(d);Mpos=matrices;Mneg=[I-P for P in matrices]
 # Actual vertex numbering: base vertex0 shared, two other vertices per base circle.
 V=1+2*k
 base=[(0,1+2*j,2+2*j) for j in range(k)]
 base_row={}
 def orient(a,b):return (min(a,b),max(a,b))
 for j,B in enumerate(base):
  for a,b in zip(B,B[1:]+B[:1]):
   ed=orient(a,b);base_row[a,ed]=(j,1);base_row[b,ed]=(j,-1)
 # Original edges and triangles are real simplex labels. Internal edge-pair rows
 # stream through sparse flags, all other full-grid positions are zero.
 E=set();T=0;Fcount=0;localrows=0;edge_rows=defaultdict(list)
 # For internal rows compare actual scalar and matrix complement weights directly.
 for i,(word,u,z) in enumerate(zip(words,x,signed)):
  if matrices is not None:assert Mpos[i]+Mneg[i]==I
  assert u+(1-u)==1 and z+(1-z)==1
  path=[]
  for j,sg in word:
   a,b,c=base[j];path.extend([a,b,c] if sg==1 else [a,c,b])
  L=len(path);cap=V;V+=1;old=V;V+=L
  piece_counts=Counter()
  for l,b in enumerate(path):
   a=old+l;aa=old+(l+1)%L;bb=path[(l+1)%L];assert b!=bb
   for tri,sgn in [((a,aa,bb),-1),((a,bb,b),-1),((cap,a,aa),1)]:
    T+=1;loc=defaultdict(list);seen=set()
    for pi in permutations(range(3)):
     p,q,w=(tri[j] for j in pi);ed=orient(p,q)
     E.add(ed);cell=(p,ed,T);assert cell not in seen;seen.add(cell)
     sign=sgn*(-1)**sum(pi[x]>pi[y] for x in range(3) for y in range(x+1,3))
     piece_counts[sign]+=1;Fcount+=1
     loc[0,ed,T].append(sign);loc[1,p,T].append(sign)
     edge_rows[p,ed].append((i,sign))
    assert len(seen)==6
    for ii in loc.values():assert sorted(ii)==[-1,1];localrows+=1
  assert piece_counts=={1:27*len(word),-1:27*len(word)}
 assert len(E)==sum(1 for _ in E) and T==9*sum(map(len,words))
 assert Fcount==54*sum(map(len,words))
 counts=Counter();br=0;actual=0
 for key,items in edge_rows.items():
  if key not in base_row:
   assert len(items)==2 and items[0][0]==items[1][0] and items[0][1]==-items[1][1]
   counts[1]+=1
   continue
  j,ori=base_row[key];b=sum(s<0 for i,s in items)+ori*m[j];counts[b]+=1;br+=1
  assert len(items)<=36
  assert sum((x[i] if a==1 else 1-x[i]) for i,a in items)==b
  assert sum((signed[i] if a==1 else 1-signed[i]) for i,a in items)==b
  accum=defaultdict(int)
  for i,a in items:accum[i]+=a
  assert {i:c for i,c in accum.items() if c}=={i:ori*a[j] for i,a in enumerate(cols) if j in a}
  if matrices is not None:
   assert sum((Mpos[i] if a==1 else Mneg[i] for i,a in items),M0)==b*I;actual+=1
 counts[1]+=localrows
 assert set(counts)<={1,6,16,17,18,19,20} and br==6*k
 assert V-len(E)+T==1-k+r
 rows_count=localrows+len(edge_rows)
 # All full pair labels not enumerated as nested pairs have value 0.
 full=V*len(E)+V*T+len(E)*T
 return (n,t,r,V,len(E),T,Fcount,rows_count,br,full-rows_count,actual,counts)

# Small direct YES and direct NO, both strict real/signed compatible.
I=s.eye(2);P=s.diag(1,0)
for label,rows,vals in [
 ('small yes',[(((0,1),(1,1)),1)],[P,I-P]),
 ('small no',[(((0,1),),0),(((0,1),),1)],None)]:
 print(label,chart(rows,vals),flush=True)
rows,vals,d=magic()
print('Magic square game affine rows',len(rows),'projection vars',len(vals),'classically impossible, rational dimension',d,flush=True)
print('Magic square literal chart',chart(rows,vals),flush=True)
print('PASS')
