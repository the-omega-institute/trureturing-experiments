# Charged exclusion using three physical projections

Use the capped complex trilinear pencil at trial mass \(\tau\ge1429/100\). Fix the least-spread coefficient slot and a unit direction as in the [latitude extension](wide-tail-extension.md). In matching singular frames use ordered singular squares \(1\ge x_1\ge\cdots\ge x_5\ge0\), \(T=\sum_i x_i\), \(y^2=4h_C/5\), and \(z=T-1429/500+y\).

The following closed region is infeasible.
\[
 y\in[147/500,153/500],\qquad z\in[11/200,13/200],\qquad
 x_2\ge99999/100000,\qquad x_4,x_5\in[9/100,19/200].
\]
The argument applies to each matching frame, including \(x_4=x_5\).

## Upper bound on the pooled leading-two trace

Let \(b_{ij}\) be the sum of the squared moduli of transverse slice entries at \(i,j\) in an orthonormal coefficient frame. Set \(n_{ij}=b_{ij}+b_{ji}\), \(Z=n_{12}\), and \(N_j=n_{1j}+n_{2j}\) for \(j=3,4,5\). The pooled leading-two marginal trace \(L\) equals
\[
 2(x_1+x_2+b_{11}+b_{22}+Z)+N_3+N_4+N_5.
\]
The entry cap \(b_{ii}\le1-x_i\) gives \(L\le4+2Z+N_3+N_4+N_5\). Put \(r=99999/100000\) and \(d_i=\sqrt{x_i}\). The rectangle ceilings give \(Z\le4(1-r)\). For the head-to-tail rectangles \(i\le2,\ j=4,5\), use \(d_i\ge r\), \(d_j\ge3/10\), and \(\sqrt{(1-x_i)(1-x_j)}\le1/300\). They give \(N_4,N_5\le4-4(3r/10-1/300)<141/50\). [Established rectangle bounds](wide-tail.md)

Take \(k=201/200\), \(h=k^2-1\), \(\rho=d_5/k\) and \(B_i=1+(1-x_i)/h\). For \(i=1,2\), put
\[
 T_i=\sum_{j=3}^5\frac{k(k+d_i)}{2(k^2-x_j)}n_{ij}.
\]
The second-exterior charged cap gives \(s_i+2\rho\sqrt{s_i}\le1\) for \(s_i=(T_i/B_i-3)_+\). Here \(\rho\ge20/67\). If \(s_i\ge14/25\), then \(\sqrt{s_i}\ge37/50\) and the left side is at least \(1+3/1675\). Hence \(T_1+T_2\le(89/25)(2+2(1-r)/h)=357246/50125\). [Established charged cap](wide-tail.md)

The trace gives \(T\ge2607/1000\) and \(x_3\ge417/1000\). Each coefficient in \(T_i\) increases with \(d_i\) and \(x_j\). Applying the spectral endpoints to the budget gives
\[
  c_3N_3+c_f(N_4+N_5)\le357246/50125,\qquad
  c_3=13433433/7907000,\qquad c_f=4477811/4089000.
\]
Multiply the budget by \(1/c_3\) and bound the two remaining coefficients \(1-c_f/c_3>0\) by using \(N_4,N_5<141/50\). This gives
\[
 L\le4+8(1-r)+\frac{357246}{50125c_3}
     +2\left(1-\frac{c_f}{c_3}\right)\frac{141}{50}
   =\frac{19917196609022357}{1952717404462500}<\frac{51}{5}.
\]

## Applying the physical projection three times

For each \(j=3,4,5\), let \(U_j\) be the sum of the two marginal traces over the three-planes spanned by singular directions \(1,2,j\) on each side. The exact trace identity is
\[
 U_3+U_4+U_5=2L+2\tau.
\]
The physical Haar bound on each pair of complementary two-planes yields
\[
 U_j\ge f(\tau,y)=2\tau-12-\frac{40}{3}(3-\tau/5)^2+\frac56 y^2.
\]
On the box \(y\ge147/500\) and \(1429/100\le\tau\le15\), so \(f(\tau,y)\ge4914953/300000+2(\tau-1429/100)\). Summing the three inequalities and using the upper bound on \(L\) gives a contradiction. Equivalently, subtracting the bounds for \(U_4,U_5\) from the trace identity yields \(U_3\le2432047/150000\), a gap of \(16953/100000\) below its own lower bound. [Pooled physical Haar inequality](pooled-trace.md)

The spectral and trace guards admit \((1,1,433/1000,93/1000,92/1000)\) at \(y=3/10\) and \(z=3/50\). The contradiction uses the physical marginals of the same tensor. This closes the displayed box at 14.29. The whole trial remains open.

Run the [exact rational comparisons](charged-three-plane.py) from this directory.

    python3 -IBS charged-three-plane.py
