from fractions import Fraction as F
from itertools import product
vals=(F(1,2),F(1),F(2),F(3))
signs=((1,1),(1,-1),(-1,1),(-1,-1))
D=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
def dist(fields):
    fields=tuple(map(F,fields))
    w=[fields[0]**d[0]*fields[1]**d[1]*fields[2]**d[2] for d in D]
    z=sum(w);return tuple(x/z for x in w)
def uniform(rows):return all(sum(row[j] for row in rows)==1 for j in range(4))
cnt1=cnt2=0
for a,b,c in product(vals,repeat=3):
    distinct=[dist((a,b,1/c)),dist((a,1/b,c)),dist((1/a,b,c)),dist((1/a,1/b,1/c))]
    assert uniform(distinct);cnt1+=1
    repeated=[dist((a*b,1/c,1)),dist((a/b,c,1)),dist((b/a,c,1)),dist((1/(a*b),1/c,1))]
    assert uniform(repeated);cnt2+=1
cnt=uniforms=0
def law(H,L,J):
    weights={(u,v):H**u * L**v * J**(u*v) for u,v in signs}
    z=sum(weights.values());return {k:w/z for k,w in weights.items()}
def moment(law,f):return sum(f(*k)*p for k,p in law.items())
for A,B,CA,CB,CC in product(vals,repeat=5):
    rows=[]
    for s,t in signs:
        L=law(A*CA**t,B*CB**s,CC)
        cov=moment(L,lambda u,v:u*v)-moment(L,lambda u,v:u)*moment(L,lambda u,v:v)
        assert (cov>0)==(CC>1) and (cov<0)==(CC<1)
        p={(s*u,t*v):q for (u,v),q in L.items()}
        rows.append(tuple(p[x] for x in signs))
    ma=sum(sum(a*p for (a,b),p in zip(signs,row)) for row in rows)
    mb=sum(sum(b*p for (a,b),p in zip(signs,row)) for row in rows)
    mc=sum(sum(a*b*p for (a,b),p in zip(signs,row)) for row in rows)
    if CC!=1:
        assert (ma==0)==(CB==1) and (mb==0)==(CA==1)
    else:
        assert ma==0 and mb==0 and ((mc==0)==(CA==1 or CB==1))
    if uniform(rows):
        uniforms+=1
        assert sum(v!=1 for v in (CA,CB,CC))<=1
    cnt+=1
star=0
for u,v,w in product((F(1,5),F(-1,3), F(0)),repeat=3):
    uv=((u,v),(w,-v),(-w,-v),(-u,v))
    rows=[tuple((1+a*s)*(1+b*t)/4 for s,t in signs) for a,b in uv]
    assert uniform(rows)
    for i in range(4):
      for j in range(i):
        p=[rows[i][k]*rows[j][k] for k in range(4)]
        assert all(p.count(x)%2==0 for x in p)
    star+=1
print("triangle distinct/repeated",cnt1,cnt2,"Ising parameter panels",cnt,"uniform",uniforms,"star normalized controls",star)
