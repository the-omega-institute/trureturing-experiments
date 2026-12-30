import sympy as S,itertools
a,b,c,d=S.symbols('a b c d',real=True)
def mul(u,v):
 x0,x1,x2,x3=u;y0,y1,y2,y3=v
 return [S.expand(x0*y0-x1*y1-x2*y2-x3*y3),S.expand(x0*y1+x1*y0+x2*y3-x3*y2),S.expand(x0*y2-x1*y3+x2*y0+x3*y1),S.expand(x0*y3+x1*y2-x2*y1+x3*y0)]
qi=[a,0,b,0];qjstar=[c,0,-d,0]
R=mul(mul(qi,[1,0,0,0]),qjstar);P=mul(mul(qi,[0,1,0,0]),qjstar)
assert R[0]==a*c+b*d and R[1]==0
assert P[0]==0 and P[1]==a*c-b*d
# finite phase-sign controls (analytic modular equations in proof)
cnt=[0,0,0,0]
for N in [8,12,16]:
 for v in itertools.product(range(N),repeat=3):
  zeros=[(i,j) for i in range(3) for j in range(i+1,3) if (v[i]+v[j]-N//2)%N==0]
  cnt[len(zeros)]+=1
  if len(zeros)==3:assert len(set(v))==1 and v[0] in [N//4,3*N//4]
  if len(zeros)==2:
   common=set(zeros[0])&set(zeros[1]);assert len(common)==1
   i=next(iter(common));j,k=[x for x in range(3) if x!=i]
   assert v[j]==v[k] and (v[i]+v[j]-N//2)%N==0
  if len(zeros)==1:
   i,j=zeros[0];k=3-i-j
   assert v[k]!=v[i] and v[k]!=v[j]
C,T=S.symbols('C T',real=True);rt=S.sqrt(2)
R1=S.Matrix([[0,C/rt,T/rt],[C/rt,1,0],[T/rt,0,-1]])
R2=S.Matrix([[0,T/rt,-C/rt],[T/rt,0,1],[-C/rt,1,0]])
H=S.I*S.Matrix([[0,1,0],[-1,0,0],[0,0,0]])/rt
N=S.I*S.Matrix([[0,0,1],[0,0,0],[-1,0,0]])/rt
red=lambda v:S.rem(S.expand(v),T*T+C*C-1,T)
Z=S.diag(0,0,1)-S.eye(3)/3
assert red(S.trace(R1*R1))==3 and red(S.trace(R2*R2))==3 and S.trace(R1*R2)==0
assert S.trace(Z*R1)==-1 and S.trace(Z*R2)==0 and S.trace(Z*H)==S.trace(Z*N)==0
assert -R1*S.Matrix([0,0,1])/3==S.Matrix([-T/(3*rt),0,S.Rational(1,3)])
assert H*H==S.diag(S.Rational(1,2),S.Rational(1,2),0)
# W=Q P j, Q quaternion rotation around k: square scalar norm unit
q=[a,0,0,b];wj=mul(q,[0,0,1,0])
assert mul(wj,wj)==[-a*a-b*b,0,0,0]
print('PASS: quaternion relative weights, 3 modular phase grids',cnt,'graph even projection, common square, antiunitary-copy exchange square')
