# Exact finite permutation of F3 under conjugation and affine reversal.
from itertools import product
panels=0
for b,k,j in product(range(3),repeat=3):
 sig=lambda i:(-i+b)%3
 out=[(k*i-sig(i)*j)%3 for i in range(3)]
 assert out==[((k+j)*i-b*j)%3 for i in range(3)]
 # Translation j->j+k has order dividing2 iff k=0
 assert (((j+2*k)%3)==j)==(k==0)
 panels+=1
print('PASS',panels,'exact affine Fourier-conjugation exponents')
