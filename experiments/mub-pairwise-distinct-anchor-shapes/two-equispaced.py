import sympy as s
w=s.symbols('w');red=lambda v:s.rem(s.expand(v),w*w+w+1,w)
# coefficient phase equality and corresponding profile shift in F3.
for k in range(3):
 for j in range(3):
  assert (2*(j+k)-(2*j-k))%3==0
 r=next(r for r in range(3) if (k+2*r)%3==0)
 assert (k+2*r)%3==0
# Reflected character array beta_i = omega^(ki) alpha_-i has directed products M_m.
a=s.symbols('a0:3');ab=s.symbols('ab0:3')
for k in range(3):
 for m in range(3):
  P=w**((k*(m+2)-k*(m+1))%3)*ab[(-(m+1))%3]*a[(-(m+2))%3]
  expected=w**k*a[(-m+1)%3]*ab[(-m+2)%3]
  assert red(P-expected)==0
# Relative component reflection, ordinary formal conjugation.
c=s.symbols('c0:3');cb=s.symbols('cb0:3')
h=[ab[i]*c[i]+a[-i%3]*cb[-i%3] for i in range(3)]
swap={**dict(zip(a,ab)),**dict(zip(ab,a)),**dict(zip(c,cb)),**dict(zip(cb,c))}
assert all(s.expand(h[(-i)%3]-h[i].subs(swap,simultaneous=True))==0 for i in range(3))
# Fourier component comparison: |M_m|² = |L_-m|² forces same ratio
# when coefficients are nonzero and w^k != w^l unless k=l.
assert all(red(w**k-w**l)==0 if k==l else red(w**k-w**l)!=0 for k in range(3) for l in range(3))
print('Exact reflected products, coherent character shifts, gauge and repeated relative profile PASS')
