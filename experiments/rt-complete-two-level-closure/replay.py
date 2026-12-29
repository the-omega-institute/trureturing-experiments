from fractions import Fraction as F
a=F(501,500); d=F(5,114); t=1-d;r0=F(999,1000);r1=F(1001,1000)
assert r0*r0<1/a<a<r1*r1
assert 2-F(5,4)/a==F(377,501)<F(4,5)
assert F(4,5)+d/t*F(4,25)<1
assert 2*a*a-F(1,2)<F(31,25)**2< (1+F(1,4)/a)**2
assert F(79,100)**2<F(5,8)
assert F(79,100)*2*r0-d*a*r1>F(3,2)
assert d+(a-1)<F(23,500) and 2*a+d*a*a<F(41,20)
assert F(1,500)*r1<F(1,400)
AA,BB,CC=F(23,500),F(41,20),F(1,400)
assert F(2,3)*(AA+BB*F(3,8)+CC*F(5,8))<F(11,20)
assert 1/a-F(11,20)**2>F(5,6)**2
assert F(79,100)*2*r0-d*a*F(11,10)>F(3,2)
assert a-1/a<F(1,250)
assert F(2,3)*(d*a*F(1,250)*F(5,8)+F(1,500)*2*r1)<F(1,300)
assert t*r0*(F(5,3)-F(1,300))>F(3,2)
l,S=F(1,35),F(5,8)
Q=1/(500*l)+F(8,9)*(AA*AA/l+2*AA*BB*S+2*AA*CC+BB*BB*S**3+2*BB*CC*S*S+CC*CC*S)
assert Q<F(3,2)
assert F(1,32)-F(1,32)**3/6>F(1,35)
assert 1-F(1,35)**2>F(999,1000)**2
assert F(999,1000)*2*r0-d*a*r1>F(39,20)
assert (AA+BB/1225+CC/35)/F(39,20)<F(1,40)
assert 1/a-F(1,40)**2>F(499,500)**2
assert d/(2-d)==F(5,223)
assert r1*F(5,223)<F(1,40)
assert (F(1,40)+r1/35)/r0<F(1,10)
assert 1-2*F(1,35)**2>F(9,10)
P,V=F(499,500),F(499,500)
assert r0*F(999,1000)>P
Qend=r1/35
lower=P-F(1,40)*Qend/V
upper=F(1,40)*(1+r1/V)
assert lower>0 and upper/lower<F(1,19)
assert 1+d*a<F(19,18)
k=F(1,18);rho=a
assert 1/(2*(1+rho))>F(1,5)
assert F(1,5)-k==F(13,90)
assert F(13,90)/rho>k
K=rho/(1-k*k)
assert K<2 and k*k*K<1 and 1/(k*k)>K*K
print("PASS all exact acute-pair, cluster, duplicate, projection and finite-side constants")
