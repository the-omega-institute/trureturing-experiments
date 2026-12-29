from fractions import Fraction as F
for j in range(1,1001):
 eps=F(j,1000);u=eps/10**6
 assert 2*(F(999,1000))-u*F(9,2)>F(19,10)
 assert u+2*u*u+20*u**3<2*u
 assert F(1,20)-4*u*u>F(1,5)**2
 assert 20*u*u/F(19,10)<F(1,1000)
 assert 10*u+184*u*u<20*u==eps/50000<eps/4
 # sqrt(1+eps)*(sqrt(1+eps)+1) < 4 from sqrt≤3/2, 3/2*5/2=15/4.
 assert 1+eps<F(3,2)**2 and F(3,2)*F(5,2)<4
print("PASS 1000 exact isolated-unit scaling panels and gap bound")
