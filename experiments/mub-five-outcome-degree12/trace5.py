from itertools import permutations
from functools import lru_cache
from collections import defaultdict
from fractions import Fraction
from math import gcd
import sys,time,json
N=5
letters=tuple((s,a) for s in range(4) for a in range(1,N))
def reduced(w):
 x=[]
 for s,a in w:
  if x and x[-1][0]==s:
   a=(a+x.pop()[1])%N
  if a:x.append((s,a))
 while len(x)>1 and x[0][0]==x[-1][0]:
  s,a=x.pop(); a=(a+x.pop(0)[1])%N
  if a:x.insert(0,(s,a))
 return tuple(x)
def norm(w):
 sdict={};adict={};out=[]
 for s,a in w:
  if s not in sdict:
   sdict[s]=len(sdict);adict[s]=pow(a,-1,N)
  out.append((sdict[s],a*adict[s]%N))
 return tuple(out)
@lru_cache(maxsize=400000)
def canonical(w):
 w=reduced(w)
 if not w:return ()
 rev=tuple((s,(-a)%N) for s,a in w[::-1])
 return min(norm(z[i:]+z[:i]) for z in (w,rev) for i in range(len(w)))
def words(L,charge,m,q):
 # enumerate reduced context, exact charge
 acc=[]
 def rec(w,ch):
  if tuple(ch)==charge:acc.append(w)
  if len(w)>=L:return
  missing=sum(1 for a,b in zip(ch,charge) if a!=b)
  if missing>L-len(w):return
  seen={s for s,a in w}
  for s,a in letters:
   if w and w[-1][0]==s:continue
   if s not in seen:
    if 1<=s<=m and any(j not in seen for j in range(1,s)):continue
    if s>m and any(j not in seen for j in range(m+1,s)):continue
    if (s>m or (s==0 and q==0)) and a!=1:continue
   cc=ch.copy();cc[s]=(cc[s]+a)%N
   rec(w+((s,a),),cc)
 rec((),[0]*4);return acc
def primitive(row):
 if not row:return None
 g=0
 for x in row.values():g=gcd(g,abs(x))
 sign=1 if row[min(row)]>0 else -1
 return tuple(sorted((k,v//g*sign) for k,v in row.items()))
def rows(D):
 keys={():0}; allrows=set()
 def key(w):
  c=canonical(w)
  if c not in keys:keys[c]=len(keys)
  return keys[c]
 for m in [1,2,3]:
  for q in [0,1]:
   L=D-m-2
   charge=tuple((-q)%N if j==0 else N-1 if 1<=j<=m else 0 for j in range(4))
   ws=words(L,charge,m,q)
   print("source",m,q,"L",L,"contexts",len(ws),flush=True)
   ps=tuple(permutations(tuple((s,1) for s in range(1,m+1))))
   for v in ws:
    row=defaultdict(int)
    for p in ps:
     for a in range(N):
      b=(q-a)%N # anchor Fourier charge q
      w=(((0,a),) if a else ())+p+(((0,b),) if b else ())+v
      row[key(w)]+=1
    row={k:v for k,v in row.items() if v}
    r=primitive(row)
    if r:allrows.add(r)
   print("rows",len(allrows),"keys",len(keys),flush=True)
 return keys,allrows
def eliminate(keys,rows):
 # sparse fraction row elimination, pivot max column, leave normalization 0 if possible
 piv={}
 for i,w in enumerate(sorted(rows,key=lambda x:(len(x),x))):
  r={j:Fraction(c) for j,c in w}
  while r:
   p=max(r);c=r[p]
   if p not in piv:
    r={j:a/c for j,a in r.items()};piv[p]=r;break
   for j,a in piv[p].items():
    t=r.get(j,0)-c*a
    if t:r[j]=t
    else:r.pop(j,None)
  if i%1000==0:print('elimination',i,len(piv),flush=True)
 print('RANK',len(piv),'FREE',len(keys)-len(piv),'INCONSISTENT',0 in piv,flush=True)
 return piv
if __name__=='__main__':
 D=int(sys.argv[1]);keys,rs=rows(D);piv=eliminate(keys,rs)
 with open(f'/tmp/mub5-frontier/trace{D}.json','w') as f:json.dump({'keys':[list(k) for k,i in sorted(keys.items(),key=lambda x:x[1])],'rows':list(rs),'piv':{p:{j:str(c) for j,c in r.items()} for p,r in piv.items()}},f)
