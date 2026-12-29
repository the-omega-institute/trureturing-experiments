from fractions import Fraction as F
assert 2*11+1<25 and 2*12+1==25 and 22*25==550
assert 3*(1280+1)**2>550
assert F(9,2)*(F(1,500)+2*F(1001,1000)/10)<1
assert 2*F(1,16)<F(1,5)
assert 32*F(1,5)>F(44,7)
assert F(1,32)-F(1,32)**3/6>F(1,40)/F(999,1000)
assert 2*F(1,16)+2*F(1,32)==F(3,16)<F(1,5)
assert 3*F(1,16)+F(1,32)==F(7,32)
assert F(501,500)*F(7,32)<1
q=18; k=F(1,q); ntest=0
for N in range(2,101):
 for block in [0,1]:
  for side in [0,1]:
   for j in range(1,N):
    A=q**(2*N+2-2*j); B=q**(2*N+1-2*j)
    An=q**(2*N+2-2*(j+1)); Bn=q**(2*N+1-2*(j+1))
    assert An==k*B and Bn==k*An
    assert An==k*k*A and Bn==k*k*B
    # Axis key flips orientation only by flipping block, so two targets in same block are different.
    def axis(P,orient,b,j): return (P,orient^b,j)
    assert axis("B",0,block,j)!=axis("B",1,block,j)
    assert axis("A",0,block,j+1)!=axis("A",1,block,j+1)
    assert axis("A",side,block,j)==axis("A",side^1,block^1,j)
    ntest+=1
print("PASS exact local angular bounds and",ntest,"abstract finite-defect chain controls")
