from jan02_mub_global_pair_bessel_witness import Fdata,faces,bracket,opposite,I,F,S,SQ3
from jan02_mub_minimal_cone_replay import C
from itertools import product
root_centers=[
 [['.34310693415468730476','-.19008933319353900536','-.15301760096114829940'],['.33033912333229600226','-.14516650034640190562','-.18517262298589409664'],['.30491637679119039888','-.12895672888650163919','-.17595964790468875969'],['.31758571306902229394','-.18044417264749712656','-.13714154042152516738']],
 [['.54009251978314522375','-.27023048164805506727','-.26986203813509015649'],['.44637708767004848936','-.22291884845749743297','-.22345823921255105639'],['.05296298221996459377','-.00595371611264599898','-.04700926610731859479'],['.05401542078304994849','-.04656519487532089990','-.00745022590772904860']],
 [['.38823150251350443860','-.19443482326666966813','-.19379667924683477047'],['.59871510508201157863','-.29922339048581780308','-.29949171459619377555'],['.05247206227234519821','-.00774935780715831754','-.04472270446518688066'],['.05065975386410032369','-.04548712760503145828','-.00517262625906886541']],
 [['.34158760079745215862','-.17114578270001815012','-.17044181809743400850'],['.64604270395882014114','-.32292295033195245537','-.32311975362686768578'],['.04934964653279245084','-.00676206740144610363','-.04258757913134634721'],['.04845694415905512474','-.04296425896485647029','-.00549268519419865445']]]
w=C(F(-1,2),SQ3/2)
Q={};SQ2=I(2).sqrt();freq=[(1,-1,1),(1,-1,-1),(-1,-1,1),(-1,-1,-1)]
def contains0(a):return a.l<=0<=a.h
def disjoint(a,b):return a.h<b.l or b.h<a.l
for t,centers in zip(faces,root_centers):
 f=Fdata[t];T=f['T'];h=f['h'];ka,kb,kc=[f['k'][a] for a in t]
 ms=[(T+ka-kb+kc)/4,(T-ka+kb+kc)/4,(T+ka+kb-kc)/4,(T-ka-kb-kc)/4]
 tau=h*h.sqrt()/(6*SQ3)
 rr=[(x**3-tau**2).sqrt() for x in ms]
 # Exact cube-sum sign selection: any actual sign pattern must satisfy sum,
 # and all-positive is the unique possible pattern.
 pos=[]
 for sg in product((-1,1),repeat=4):
  re=[x*y for x,y in zip(rr,sg)]
  if any((re[i]+re[j]).h<=0 for i in range(4) for j in range(i+1,4)):continue
  if contains0(sum(re)-(3*T-1)/2):pos.append(sg)
 assert pos==[(1,1,1,1)],(t,pos)
 roots=[]
 for a,r,sg,cs in zip(ms,rr,(1,-1,-1,1),centers):
  z=[]
  for rc in cs:
   lo,hi,u=bracket(rc,F(1,10**10))
   p=lambda x:4*x**3-3*a*x-r
   assert opposite(p(I(lo)),p(I(hi))),(t,rc,p(I(lo)),p(I(hi)))
   assert (a-u**2).l>0
   den=4*u**2-a
   assert den.nz()
   iv=(a-u**2).sqrt()*(sg if den.l>0 else -sg)
   z.append(C(u,iv))
  assert all(disjoint(z[i].r,z[j].r) for i in range(3) for j in range(i+1,3))
  roots.append(z)
 cand=[]
 for A,B,C0,D in product(*roots):
  P=A*C0.conj()+B*D.conj()*-1
  N=[P,(A*D+B*C0*-1).conj()*-1,A*B.conj()+C0*D.conj()*-1]
  if any(disjoint(n.norm(),f['v'][a]/6) for n,a in zip(N,t)):continue
  profiles=[[(1+k)/2-2*(n*w**(2*i)).r for i in range(3)] for k,n in zip((ka,kb,kc),N)]
  if any(xs[i].l>=xs[i+1].h for xs in profiles for i in range(2)):continue
  cand.append((A,B,C0,D))
 assert len(cand)==1,(t,len(cand))
 q={}
 for e in product(range(2),repeat=3):
  terms=[]
  for z,fr in zip(cand[0],freq):
   for i,s in zip(e,fr):
    if i:z=z*C(0,s)
   terms.append(z.r)
  q[e]=-sum(terms)/SQ2
 Q[t]=q
print('PASS 48 real cube-root isolations; all 4×81 branches reduced to unique coherent cube tensors')
def qt(a,b,c):
 t=tuple(sorted((a,b,c)));return {e:Q[t][tuple(e[(a,b,c).index(x)] for x in t)] for e in product(range(2),repeat=3)}
J={(0,0,0):1,(0,1,1):-1,(1,0,1):-1,(1,1,0):-1}
def H(a,b,c):
 X=qt(a,b,c);Y=qt(a,c,b)
 H0=[[I(i==j)-sum(X[divmod(i,2)+(k,)]*X[divmod(j,2)+(k,)] for k in range(2)) for j in range(4)] for i in range(4)]
 H1=[[I(i==j)-sum(Y[divmod(i,2)+(k,)]*Y[divmod(j,2)+(k,)] for k in range(2)) for j in range(4)] for i in range(4)]
 D=[[ -sum(J.get((i//2,j//2,k),0)*X[k,i%2,j%2] for k in range(2))/SQ2 for j in range(4)] for i in range(4)]
 return [H0[i]+D[i] for i in range(4)]+[[D[j][i] for j in range(4)]+H1[i] for i in range(4)]
M=H(0,1,2);D=qt(0,1,3);E=qt(0,2,3)
Z=[q[i,j,0] for q in (D,E) for i,j in product(range(2),repeat=2)]
# h=(1,...,1), exact PSD violation for H-ZZ^T (even use first column only).
gap=sum(Z)**2-sum(sum(r) for r in M)
assert gap.l>5*S,gap
print('PASS exact Jordan residual PSD violation, all-ones Rayleigh gap >5:',gap)
# Literal row cross via cubic Q; no projection inverse. Determinant sign
# distinguishes the coherent oriented rank-four Gram requirement.
def rowE(a,b,c,m):
 x=qt(a,b,c);co=[I(1),I(F(-1,2)),I(F(-1,2))][m];si=[I(0),SQ3/2,-SQ3/2][m]
 return [[-SQ2*(co*x[0,j,k]+si*x[1,j,k]) for k in range(2)] for j in range(2)]
def det2(M):return M[0][0]*M[1][1]-M[1][0]*M[0][1]
def subcross(U,V,W):return [[W[j][k]-sum(U[i][j]*V[i][k] for i in range(2)) for k in range(2)] for j in range(2)]
ng=0
for a in range(4):
 b,c,d=[i for i in range(4) if i!=a]
 for m in range(3):
  U,V,W=rowE(a,b,c,m),rowE(a,b,d,m),rowE(a,c,d,m)
  xp=Fdata[tuple(sorted((a,b,c)))]['x'][a];yp=Fdata[tuple(sorted((a,b,d)))]['x'][a]
  s,t=(m+1)%3,(m+2)%3
  target=(xp[s]-xp[t])*(yp[s]-yp[t])
  actual=det2(subcross(U,V,W))
  if disjoint(target,actual):ng+=1
  print(a,m,actual,target)
assert ng==12
print('PASS all 12 oriented row determinant equalities violated on previous exact local witness')
