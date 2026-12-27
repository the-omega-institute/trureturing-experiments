"""Residue-disk certificates for the marking classes on the nineteen
determinant candidates (Python standard library).

See genus-nine-anchor-covers.md, Section 7.  A point of C_d with Kummer class
alpha satisfies F(x,y)=0 and -alpha*D1, -alpha*D2, d*g are squares wherever they
are finite and nonzero.  For each listed (d, alpha, p) the program subdivides
residue disks of P^1 x P^1 over Z_p in the four standard charts until none is
left, which proves that no Q_p-point has that class.
"""
from fractions import Fraction as Q
from math import comb,lcm
from itertools import product
V=[(4,32,10),(24,-12,30),(25,14,29),(88,2,-4)]
G=[[Q(u[0]*v[0]+7*u[1]*v[1]+7*u[2]*v[2],7884) for v in V] for u in V]
def polys(j):
    k,l=sorted({0,1,2,3}-{0,j-1})
    a,b,c,d=G[0][k],G[0][l],G[j-1][k],G[j-1][l]
    A=a*c+b*d; B=a*b+c*d; C=a*d+b*c; n=a*a+b*b+c*c+d*d
    F={(0,0):1-n+(a*d-b*c)**2,(2,2):1,(2,0):-1,(0,2):-1,(1,0):2*A,(0,1):2*B,(1,1):-2*C}
    g={(0,0):Q(25,27)-n/3,(2,0):-Q(1,3),(0,2):-Q(1,3),(1,0):-2*A,(0,1):-2*B}
    A1={(0,0):a*a+c*c-1,(1,0):-2*a*c,(2,0):1}
    A2={(0,0):b*b+d*d-1,(1,0):-2*b*d,(2,0):1}
    return F,A1,A2,g
def vp(a,p):
    k=0
    while a%p==0: k+=1;a//=p
    return k
def integral(poly,scale,p,eq):
    coeff={k:Q(v*scale) for k,v in poly.items() if v}
    L=lcm(*(v.denominator for v in coeff.values()))
    vals={k:int((L if eq else L*L)*v) for k,v in coeff.items()}
    lv=min(vp(v,p) for v in vals.values())
    return {k:v//p**(lv if eq else 2*(lv//2)) for k,v in vals.items()}
def dchart(coeff,ix,iy,dx,dy):
    return [(dx-i if ix else i,dy-j if iy else j,v) for (i,j),v in coeff.items()]
def sq(r,p,m):
    if not r: return True
    v=vp(r,p)
    if v%2:return False
    q=r//p**v;m//=p**v
    return (q%min(8,m)==1) if p==2 else pow(q%p,(p-1)//2,p)==1
def local_bound(poly,x,y,p,n):
    coeff=[[0]*3 for _ in range(3)]
    for i,j,c in poly:
        for a in range(i+1):
            for b in range(j+1):
                coeff[a][b]+=c*comb(i,a)*comb(j,b)*x**(i-a)*y**(j-b)
    lo=min(a*n+b*n+vp(coeff[a][b],p) for a in range(3) for b in range(3) if (a or b) and coeff[a][b])
    return coeff[0][0],min(80,lo)
def check(j,d,alpha,p):
    cs=[integral(c,s,p,k==0) for k,(c,s) in enumerate(zip(polys(j),[1,alpha,alpha,d]))]
    charts={(ix,iy):[dchart(c,ix,iy,2,0 if k in (1,2) else 2) for k,c in enumerate(cs)] for ix,iy in product(range(2),repeat=2)}
    rows=[(x,y,ix,iy) for ix,iy in charts for x in (range(p) if not ix else [0]) for y in (range(p) if not iy else [0])]
    stages=[]
    for n in range(1,20):
        rem=[]
        for x,y,ix,iy in rows:
            equations=charts[ix,iy]; w,v=local_bound(equations[0],x,y,p,n)
            if w%p**v:continue
            for eq in equations[1:]:
                w,v=local_bound(eq,x,y,p,n)
                if not sq(w%p**v,p,p**v):break
            else:rem.append((x,y,ix,iy))
        stages.append(len(rem))
        if not rem:return stages
        assert len(rem)<25000
        rows=[(x+p**n*a,y+p**n*b,ix,iy) for x,y,ix,iy in rem for a in range(p) for b in range(p)]
    raise AssertionError('unresolved disks')
P=304672296151241; Q0=67948812117168899730865225963
checks=0
def ok(c,msg):
    global checks
    if not c: raise AssertionError(msg)
    checks+=1
# Input: the 24 classes of the first branch (b=219), Section 0 of the note.
D24=[219, 949, 1241, 2263, 88257, 115413, 66723232857121779, 289134009047527709, 14745834461423913159, 689473406190258383, 26889462841420076937, 152373622768047102643, 4960263284553329680353161495299, 193450268097579857533773298316661, 252973427512219813698011236260249, 461304485463459660272844019062807, 1998986103674991861182324082605497, 2614058750959604741546116108022573, 1511254804419559467577273937817832034214516059, 58938937372362819235513683574895449334366126301, 333987311776722642334577540257740879561408049039, 140546696811019030484686476217058379181949993487, 609035686181082465433641396940586309788449971777, 31060819995235205737115711243969901799210948560627]
# The fifteen classes: 17*31 does not divide d, 13*P*Q0 does not divide d,
# and d is neither 73*P*Q0 nor 13*31*73*Q0.
D15=[d for d in D24 if d%(17*31) and d%(13*P*Q0) and d not in (73*P*Q0,13*31*73*Q0)]
ok(len(D15)==15,'fifteen classes')
# For j=2 each row gives d/73 and one obstructing prime for each of the three
# alternative rational Kummer classes, in the listed order; zero means no exclusion.
rows=[(3,2,2,0),(13,3,13,47),(17,2,2,19),(31,2,2,31),
      (3*13*31,2,2,31),(3*P,2,2,47),(13*P,3,13,0),
      (31*P,2,2,31),(3*13*17*P,2,2,19),(3*13*31*P,2,2,31),
      (Q0,2,2,47),(3*13*Q0,13,13,0),(3*17*Q0,2,2,19),
      (3*31*Q0,2,2,31),(3*31*P*Q0,2,2,31)]
ok(sorted(73*k for k,*_ in rows)==sorted(D15),'rows are the fifteen classes')
last=[]
for k,*primes in rows:
    for prime,alpha in zip(primes,[-1067015269239,1,25964038218149]):
        if prime:
            stages=check(2,73*k,alpha,prime)
            ok(stages[-1]==0,'disks exhausted')
            last.append((prime,len(stages)))
ok(len(last)==42,'forty-two exclusions')
ok(sorted(73*k for k,*pr in rows if pr[2]==0)==sorted([219,13*73*P,3*13*73*Q0]),'three rows keep the positive class')
for j,alpha in [(3,-22298115030111091),(4,-179707094971)]:
    levels=check(j,219,alpha,3)
    ok(levels==[4,12,36,0],'3-adic levels')
print(len(last), sorted(set(last)))
print('PASS',checks,'checks')
