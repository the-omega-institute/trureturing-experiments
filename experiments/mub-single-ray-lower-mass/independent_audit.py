from fractions import Fraction as F
t=F(1,100); e=t*t/3; ell=t**4/648
checks=[]
def ck(name,v):
    assert v,name
    checks.append(name)
ck('eps square',72*ell==e*e)
ck('phase projector residual upper',2*ell < F(1,4))
ck('real axis distance factor',F(40,39)<F(51,50)**2)
ck('fact A denominator',F(15,16)>F(19,20)**2)
ck('initial other axis',F(21,20)*t+t*t==F(53,50)*t)
ck('first orbit projection',F(4,3)*(t**4+(F(53,50)*t)**2)<(F(5,4)*t)**2)
ck('first orbit axis',F(21,20)*F(5,4)==F(21,16))
ck('external xz n',e+t*t==t/75)
ck('external xz m',e+F(21,16)*t<=F(4,3)*t)
ck('external dot angle',F(1,10)<F(1,9))
ck('external xz projection',F(3,2)*((t/75)**2+(F(4,3)*t)**2)<(F(5,3)*t)**2)
ck('external y distance',F(21,20)*F(5,3)==F(7,4))
ck('all other y',e+F(7,4)*t<=F(9,5)*t)
ck('all fixed axis distance',F(21,20)*F(9,5)*t+t*t==F(19,10)*t)
ck('all orbit projections',F(4,3)*2*(F(19,10)*t)**2<(F(25,8)*t)**2)
ck('all orbit axis distance',F(21,20)*F(25,8)<F(33,10))
for p in (t,F(5,4)*t,F(5,3)*t,F(9,5)*t,F(25,8)*t):
    ck('axis residual ≤1/4',p<=F(1,4))
ck('quaternion phase proximity',(2*F(51,100)*F(33,10))**2<12)
ck('A real lower',F(1,2)-2*t==F(12,25))
ck('A I upper',F(1,60)<F(13,100)**2)
ck('A J lower',F(1,15)>F(1,4)**2)
ck('I² bound',F(2,3)-F(12,25)**2<F(4,9))
ck('r bound',F(3,20)/F(12,25)*F(2,3)==F(5,24))
ck('J bound',F(2,100)/F(23,100)<F(1,10))
cap=F(5,24)**3+3*F(5,24)+F(3,10)
ck('scalar cap',cap==F(64561,69120) and cap<1)
print({'status':'PASS','inequalities':len(checks),'exact_cap':str(cap),'ell_lower':str(ell)})
