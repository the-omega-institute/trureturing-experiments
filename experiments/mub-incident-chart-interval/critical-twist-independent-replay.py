import sympy as s
u,v,w,l,m=s.symbols("u v w l m", real=True)
I=s.I
g=[4*v*v+v-2,4*u*u-v-2,w*w-20*v+11]
G=s.groebner(g,u,v,w,domain=s.QQ)
red=lambda e:s.expand(G.reduce(s.expand(e))[1])
for E in [1,-1]:
 h=v+I*u if E==1 else u+I*v
 eta=((2-4*v) if E==1 else (4*v-2))+I*w
 H=s.conjugate(h);Q=s.conjugate(eta)
 # Direct literal products from previous independent normalized harmonic formula.
 L=l+I*m;Lc=l-I*m
 P=L*H+I*(h-1); QQ=-E*L*H-1+E*h
 R=1-E*I*h+E*L*H;S=-h+I-L*H
 Pm=Lc*h+I*(H-1);Qm=-E*Lc*h+1-E*H
 Rm=1+E*I*H-E*Lc*h;Sm=-H-I+Lc*h
 vals=[P+Q*QQ,eta*R+S,Pm+Q*Qm,eta*Rm+Sm]
 rows=[]
 for f in vals:
  a=s.expand(f).coeff(l);b=s.expand(f).coeff(m);c=s.expand(f).subs({l:0,m:0})
  # original linear in L or conjugate: |a|²*(l²+m²) replace by |a|².
  assert s.expand(a*s.conjugate(a)-b*s.conjugate(b))==0 and s.expand((a*s.conjugate(b)).as_real_imag()[0])==0
  A=2*s.re(a*s.conjugate(c));B=2*s.re(b*s.conjugate(c));C=s.expand(a*s.conjugate(a)+c*s.conjugate(c)-6)
  rows.append(tuple(red(x)for x in [(A+B)/2,(A-B)/2,C]))
 if E==1:
  claimed=[(u*((4*v-2)*w+16*v-10),-3*v*w-6*v+6,4*(v-1)*(w+1)),(u*((2-4*v)*w+6),3*v*w-2*v+2,4*(1-v)),(u*((4*v-2)*w-16*v+10),-3*v*w+6*v-6,4*(v-1)*(1-w))]
 else:
  claimed=[(u*((2-4*v)*w-6),-3*v*w-2*v+2,4*(1-v)),(u*((4*v-2)*w-16*v+10),3*v*w-6*v+6,4*(v-1)*(1-w)),(u*((2-4*v)*w+6),-3*v*w+2*v-2,4*(1-v))]
 for r,c in zip(rows,claimed):
  assert all(red(x-y)==0 for x,y in zip(r,c))
 det=-2*s.expand(s.Matrix(claimed).det());fact=32*u*(v-1)*(4*v*v*w*w-16*v*v-15*v*w*w+44*v+2*w*w-28)
 assert s.expand(det-(-E)*fact)==0
 assert red(det-(-E)*32*u*(v-1)*(384*v-240))==0
 print(E,'PASS rows determinants')
print('PASS independent direct harmonic-to-determinant symbolic proof')