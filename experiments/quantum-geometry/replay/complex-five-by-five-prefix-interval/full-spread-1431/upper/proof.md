# High spread at trial 14.31

Let \(G\) be Hermitian PSD on \(\mathbb C^5\otimes\mathbb C^5\), with \(\langle x\otimes z,G(x\otimes z)\rangle\le\|x\|^2\|z\|^2\) for every complex product. If its top-five eigenvalue sum \(\tau\) is at least \(1431/100\), the least-spread pencil after top-five truncation cannot have \(y\) in the closed interval \([462057/1000000,69/125]\). The exact minimum reserve in the two scalar budget comparisons is \(359921503897/1463256000000000000\), attained at the left endpoint of the first comparison. The bare marked defect covers \([243529/500000,69/125]\).

## Fixed pencil and marked square

Top-five spectral truncation gives \(0\preceq G_{\le5}\preceq G\), so the product cap passes to \(G_{\le5}\) and its trace is \(\tau\). Factor it into five modes, with zero padding if needed. Complex norm duality gives a contractive pencil in each tensor orientation. Fix a coefficient slot of least centered marginal squared Frobenius norm \(h_i\), set \(y^2=4h_i/5\), and write \(\Delta=h_j+h_k-2h_i\ge0\). Put \(a=3-\tau/5\) and \(A=69/500\). For the squared singular values \(\lambda\) of any unit slice, write \(T=\sum\lambda_j\), \(D=\sum\lambda_j(1-\lambda_j)\), and \(F=2e_2(\lambda)-4T+6\). The Haar identities give \(\mathbb E D\le a\), \(T\ge3-a-y\), and
\[
 F(w_0)+24\mathbb E_{1/6}F+5\Delta/6
 = \frac{25}{24}\big((4a)^2-y^2\big).
\]
Here \(\mathbb E_{1/6}\) is the Haar mean at squared latitude \(1/6\) relative to \(w_0\). The multi-affine spectral cube minimum of \(F\) is zero, so \(0\le a\le A\), \(y\le4a\le69/125\), and the right side is at most \(B(y)=25((4A)^2-y^2)/24\). [Haar identities and cap reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/de5fc50d7ab087623ff666fd3bf08df34169bcd7/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/README.md#L9)

Each chosen reference square \(u\) satisfies \(0<u<1/2\) and both count tests \(1-A-A/u>0\) and \(1+A-A/u>0\). If the spectrum avoided \(u\), its count \(b\) above \(u\) would be constant and \(|b-(3-a)|\le a/u\), by \(|\lambda-\mathbf1_{\lambda>u}|\le\lambda(1-\lambda)/u\) and the Haar bound. The two positive reserves force \(b=3\). The projective rank-three Chern obstruction gives a crossing on the fixed pencil. Delete one occurrence of \(u\) at that crossing. Write the other squares as \(r_1\ge r_2\ge r_3\ge f\), of sum \(2+R\). Define \(s(y)=1-A-y\) and \(R_0(y)=s(y)-u\), so \(R=R_0+z\) for \(z\ge0\). The four-square polynomial \(F_4=2e_2-4e_1+6\) has vertex values \((n-2)(n-3)\ge0\), whence \(F_0=F_4+2uR\ge2uR_0\). This holds with repeated squares and with \(f=0\). [Projective crossing argument](https://github.com/the-omega-institute/trureturing-experiments/blob/de5fc50d7ab087623ff666fd3bf08df34169bcd7/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/README.md#L36)

## Bare marked defect

Take the left endpoint \(b=243529/500000\) and \(u=s(b)/2=187471/1000000\). On \([b,69/125]\) a crossing requires
\[
 2uR_0(y)\le F_0\le B(y).
\]
The derivative of \(2uR_0(y)-B(y)\) is \(25y/12-2u\ge3838573/6000000>0\). Its exact value at \(b\) is
\[
 \frac{35145375841}{500000000000}
 -\frac{16869626159}{240000000000}
 =\frac{3856117}{6000000000000}.
\]
At the previous \(10^{-6}\) grid point, \(487057/1000000\), completing the square in \(u\) gives the best bare excess \(s(y)^2/2-B(y)=70213/24000000000000<10^{-7}\).

## One first-order panel

On \([\ell,b]\) take \(\ell=462057/1000000\), \(u=s(\ell)/2=399943/2000000\), and \(v=1573/12500\). The reciprocal fourth-minor bound \(F\ge6e_4/(3+2v)\) applies since \(F\le B(\ell)<6v^2\). With \(k=1/[9(3+2v)]\), the phase-orthogonal degree-zero and degree-one terms at squared latitude \(1/6\) give
\[
 F_0+k e_{4,0}+5kJ_1+5\Delta/6\le B(y).
\]
Here \(J_1\) is the mean squared norm of the degree-one fourth-minor coefficient in the perpendicular slice. Use the R350 first-order marked inequality with \(t=\max(u,R_0(\ell))=u\). Its constants are
\[
 P=(2+k)u,\quad J=2+k(1+2u),\quad G_1=5ku,\quad
 M=G_1/(2u),\quad h(y)=s(y)+2u,\quad
 R_{\max}=B(\ell)/P,\quad L=G_1R_{\max}s(\ell)/(2u^2).
\]
The necessary comparison on the panel is \((P+Mh(y))R_0(y)\le B(y)\). [R350 first-order inequality and reciprocal conditions](https://github.com/the-omega-institute/trureturing-experiments/blob/db7e859079aba8953124ce9240ae2872012d6740/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/full-spread-1432/proof.md#marked-crossing-and-first-order-gram-charge)

For the panel guards, \(e_{4,0}\ge uR\) by the four-cube inequality \(e_3\ge e_1-2\), giving \(R\le R_{\max}<1\). When \(f\ge R_0/2\), the list \((1,1,R-R_0/2,R_0/2)\) majorizes the unmarked squares. At fixed pair sum the pair-product coefficient of \(F_0+ke_{4,0}\) is positive, so this list gives the lower bound \(PR_0+JR_0^2/4\). The guard \(JR_0(b)/4>Mh(\ell)\) gives the required comparison. For \(f<R_0/2\), set \(\delta=2-r_1-r_2\). The list \((1,1,R-f,f)\) gives the fourth-minor bound, and the exact four-square expansion gives the lower bound \(PR+Jf(R-f)+2\delta(1-r_3)\).

In this second case the R350 principal-minor combination and off-diagonal entry bounds yield
\[
 J_1\ge p[H+(\beta'-1)(H-1)_+]-u(f+\delta),\qquad
 \beta'=\min(1/u,1/r_3,2/(u+r_3+f)).
\]
Here \(H\) is the perpendicular mean bottom row-plus-column mass and \(p=ur_1r_2r_3\ge u(R-f)\). The bracket is nonnegative since \(\beta'\ge1\). The principal-minor combination is polynomial at \(f=0\). The two side marginals give \(H\ge1+(s(y)-f)/2-\Delta/(5y)\). Also \(\beta'\ge1/(u+z+\delta)\ge1/u-(z+\delta)/u^2\) since \(r_3+f=R+\delta\). Bounding the bracket at \(H_0=1+(s(y)-f)/2>1\), its slope in \(H\) is at most \(1/u\). Using \(r_3\le(2+R_{\max})/3\), substitution gives the lower bound
\[
\begin{aligned}
 &(P+Mh(y))R_0(y)\\
 &\quad+[P+M(h(y)-f)-L]z\\
 &\quad+[(J-M)(R_0(y)-f)-Mh(y)-G_1]f\\
 &\quad+[2(1-R_{\max})/3-L-G_1]\delta\\
 &\quad+[5/6-G_1 R_{\max}/(5\ell u)]\Delta .
\end{aligned}
\]
The replay checks positive lower bounds for these coefficients using \(f<R_0(y)/2\) and the panel faces. Thus both cases give the necessary scalar comparison. [Principal combination and side estimate](https://github.com/the-omega-institute/trureturing-experiments/blob/db7e859079aba8953124ce9240ae2872012d6740/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/full-spread-1432/proof.md#marked-crossing-and-first-order-gram-charge)

The excess \((P+Mh(y))R_0(y)-B(y)\) is a quadratic with positive second derivative \(25/12+2M\) and derivative \(38242105819/81292000000>0\) at \(\ell\). At \(\ell\) its value is
\[
 (2+11k)u^2-B(\ell)=\frac{359921503897}{1463256000000000000}.
\]
Both intervals include the join \(b\). This result leaves \(0\le y<462057/1000000\) outside its coverage at trial 14.31. The prior full-spread 14.32 exclusion also gives \(a>17/125\) for any putative example with \(\tau\ge1431/100\). [Prior full-spread certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/db7e859079aba8953124ce9240ae2872012d6740/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/full-spread-1432/proof.md)

Run the rational arithmetic replay from this directory.

~~~bash
set -o pipefail
python3 -IBS verify.py | cmp - upper-1431.exact.json
~~~
