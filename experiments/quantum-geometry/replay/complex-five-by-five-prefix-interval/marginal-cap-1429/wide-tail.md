# Complete central wide-tail exclusion at trial 14.29

Retain one complex Hermitian PSD top-five truncation with mass
\(\tau\ge1429/100\) from an operator with expectation at most one on every
complex unit product. Factor and pad to a pencil \(P:\mathbb C^5\to M_5(\mathbb C)\)
with \(\|P(v)\|_{\rm op}\le\|v\|_2\). Fix any least-spread coefficient slot,
including ties, before choosing a unit \(w\). In any matching singular frames
write \(D=P(w)=\operatorname{diag}(d_j)\), \(x_j=d_j^2\) and
\(1\ge x_1\ge\cdots\ge x_5\ge0\). Use the three centered marginal spreads
\(h_{\rm slot},h_L,h_R\), \(m_0=1429/500\), \(y=\sqrt{4h_{\rm slot}/5}\),
\(\Delta=h_L+h_R-2h_{\rm slot}\ge0\), \(T=\sum_jx_j\) and \(z=T-(m_0-y)\).
The same \(w\), pencil and spreads apply throughout. [Physical marginal comparison (#3693)](README.md)

The following guards together are impossible at this trial.
\[
 y\in[59/200,61/200],\qquad z\in[11/200,13/200],\qquad
 3/25\le x_5\le x_4\le137/1000.
\]
Every admissible \(x_2\) belongs to at least one of the closed intervals
\([0,9921/10000]\), \([9921/10000,1991/2000]\) and
\([1991/2000,1]\). The proof includes equal leading or tail squares and
uses zero assigned rectangle losses. The conclusion is local to these guards.

## Common bounds

Let \(N_j=n_{1j}+n_{2j}\) for \(j=3,4,5\) and \(Z=n_{12}\), using the
transverse coefficient masses in #3693. Write \(\ell,u\) for the cell's
lower and upper spectral endpoints. The endpoints for \(x_3\) follow from
\(x_3=m_0-y+z-x_1-x_2-x_4-x_5\). For \(Z\), take the smaller of the directed
rectangle ceiling and \(2(2-\ell_1-\ell_2)\). For \(a+b\ge1\), the second
follows from \(\sqrt{ab}-\sqrt{(1-a)(1-b)}\ge a+b-1\).
With \(a=\cos^2\alpha,\ b=\cos^2\beta\) and angles in \([0,\pi/2]\), the two
sides are \(\cos(\alpha+\beta)\) and its product with \(\cos(\alpha-\beta)\).
For \(a+b\le1\) the bound follows from \(K(a,b)\le2\). The ceilings for
\(N_j\) sum the two rectangle ceilings at their individual lower endpoints.

The #3693 Haar and physical marginal inequalities give
\[
 S(x)+\beta\mathcal D_4+(5/6)\Delta\le B(y),\qquad
 2m_0-\sqrt{(3/2)y^2+(3/5)\Delta}\le\bar L\le2+Z+\tfrac12\sum_j N_j.
\]
The replay checks both cube comparisons used for the Haar inequality. At
fixed trace, the packet
\((u_1,u_2,T-u_1-u_2-\ell_4-\ell_5,\ell_4,\ell_5)\) majorizes \(x\) by its four
prefix sums. Its third square lies in \([167/500,117/250]\) on these
panels, including the packet for the first score-only interval. Balancing a
pair increases \(S\) by the change in its product times
\(2+(\gamma/54)e_2\) of the other three squares, so the packet gives a lower
score. Its slope in \(T\) is
\(s=2(u_1+u_2+\ell_4+\ell_5)-4+(\gamma/54)e_3(u_1,u_2,\ell_4,\ell_5)>0\).
At fixed \(y\) use \(T=m_0-y+z_{\rm lo}\) for a lower score \(S_{\rm lo}(y)\).
The Haar slack \(B(y)-S_{\rm lo}(y)\) attains its maximum at \(12s/25\)
clipped to the latitude interval. The squared marginal radicand at zero
derivative credit, \((3/2)y^2+(18/25)(B(y)-S_{\rm lo}(y))\), increases in
\(y\) with derivative \((3/2)y+(18/25)s\). Evaluate it at the upper latitude
endpoint and subtract \((18/25)\beta\) times the directed derivative floor.

For \(\mathcal D_4\) use the #3693 principal-minor lower bound and
off-diagonal weights. Set
\[
 \omega=\ell_1\ell_2\ell_5,\qquad w_{12}=\ell_3\ell_4\ell_5,\qquad
 (w_3,w_4,w_5)=(\ell_2\ell_4\ell_5,\ell_2\ell_3\ell_5,\ell_2\ell_3\ell_4).
\]
The tail-only pair weights are at least \(\omega\), and the corresponding
cross and tail principal weights are at least \(w_j\). The mass identity
covers the principal deficits since \(0\le w_j\le\omega\). This gives
\[
 \mathcal D_4\ge \omega(\tau-5)+\sum_{j=3}^5w_j(1-u_j)
             -(\omega-w_{12})Z-\sum_{j=3}^5(\omega-w_j)N_j.
\]
The replay checks the weight ordering and uses \(\tau\ge1429/100\).

For \(h>0\), the pointwise even part of the #3695 dilation has coefficient
\(a_{ij}=k(k+d_i)/[2(k^2-x_j)]\), \(k=\sqrt{1+h}\). It dominates
\(c(h,x_i,x_j)=(1+h+x_i)/[2(1+h-x_j)]\). Summing on the two leading indices
and an orthonormal transverse basis gives an even energy budget
\(8+4(2-x_1-x_2)/h\). Dropping diagonal terms gives a budget on
\((Z,N_3,N_4,N_5)\) with directed lower costs
\(c(h,\ell_1,\ell_2)+c(h,\ell_2,\ell_1)\) and \(c(h,\ell_2,\ell_j)\).
For objective coefficients \(g_j\), costs \(c_j\), caps \(V_j\) and budget
\(H\), the canonical capped-mass bound is
\(\min_{p\in\{0,g_j/c_j\}}[pH+\sum_j(g_j-pc_j)_+V_j]\).
Use it for the derivative savings at each listed radius and keep the
strongest floor. [Hermitian dilation (#3695)](shared-phase.md)

## Charged budgets

For a leading index \(i\), set \(b_i=1+(1-x_i)/h\) and \(\rho=d_5/k\).
In one orthonormal copy of \(w^\perp\), let \(c_{ij}\in\mathbb C^4\) be the
actual coefficients \(P(v)_{ij}=c_{ij}^{\mathsf T}v\). Write the #3695
pointwise even and harmonic forms as \(v^*G_iv\) and \(v^{\mathsf T}Q_iv\).
Maximizing the phase gives \(v^*G_iv+|v^{\mathsf T}Q_iv|\le b_i\) for every
transverse unit \(v\), hence \(G_i\preceq b_iI_4\). The conjugated columns
of a Takagi factor of \(Q_i\) supply four orthonormal choices of \(v\).
Summing their inequalities gives \(\operatorname{tr}G_i+\|Q_i\|_*\le4b_i\).
Each direction can use its maximizing phase in the same pencil.

Form \(U\in\mathbb C^{4\times6}\) from pairs
\((\sqrt{a_{ij}}c_{ji},\sqrt{a_{ij}}c_{ij})\) for \(j=3,4,5\).
Let \(J\) have corresponding blocks
\(\left(\begin{smallmatrix}0&d_j/k\\d_j/k&0\end{smallmatrix}\right)\).
Then \(\overline{UU^*}\) is the tail contribution to \(G_i\), with trace
\(T_i\), and \(UJU^{\mathsf T}\) is the tail harmonic. Put \(H=UU^*\). For
\(T_i>3b_i\) and \(\rho>0\), \(H\) is invertible because its eigenvalues are
bounded above by \(b_i\). Write \(U=H^{1/2}W\), with \(WW^*=I_4\). The two
four-planes \(J\operatorname{im}W^{\mathsf T}\) and \(\operatorname{im}W^*\)
intersect in at least two dimensions in \(\mathbb C^6\). On the preimage
of that intersection under \(JW^{\mathsf T}\), \(W^{\mathsf T}\) and \(W\)
act isometrically before and after \(J\), respectively, and \(J\) expands
by at least \(\rho\). Hence \(\sigma_2(WJW^{\mathsf T})\ge\rho\).

The least eigenvalue of \(H\) is at least \(T_i-3b_i\), so sandwiching
\(WJW^{\mathsf T}\) with \(H^{1/2}\) and its transpose gives the linear nuclear
floor \(2\rho(T_i-3b_i)_+\). For the middle interval, take the second exterior power of
the sandwich. The least singular value of each outer factor there is
\(\sqrt{\lambda_3\lambda_4}\), with eigenvalues of \(H\) in decreasing
order. The product of the two largest tail singular values is thus at
least \(\rho^2\lambda_3\lambda_4\). The two caps \(\lambda_3,\lambda_4\le b_i\)
give \(\lambda_3\lambda_4\ge b_i(\lambda_3+\lambda_4-b_i)\ge b_i(T_i-3b_i)\).
The arithmetic-geometric mean yields the square-root nuclear floor
\(2\rho\sqrt{b_i(T_i-3b_i)_+}\). Both floors are zero for \(T_i\le3b_i\) or
\(\rho=0\).

Write \(B_i\) for the leading even trace. The rank-one nuclear norm formula
and \(2\|c_{ij}\|\|c_{ji}\|\le\|c_{ij}\|^2+\|c_{ji}\|^2\) bound the leading
harmonic by \(B_i/k\), since \(d_j\le1\). The full charged inequality and
the triangle inequality give \(T_i+\|UJU^{\mathsf T}\|_*\le4b_i\) using
\(B_i(1-1/k)\ge0\). With \(t=(T_i/b_i-3)_+\), the two surplus
bounds are \(t+2\rho t\le1\) and \(t+2\rho\sqrt t\le1\), respectively.
Solving gives
\[
 T_i\le b_i\left(3+\frac{1}{1+2\rho}\right)
 \quad\text{and}\quad
 T_i\le b_i\left(3+(\sqrt{1+\rho^2}-\rho)^2\right).
\]
Each coefficient decreases in \(\rho\). The replay rounds \(\rho\) down
using \(\ell_5\), the second-exterior radical up, and uses
\(2+(2-\ell_1-\ell_2)/h\) for \(\sum_i b_i\).
Lower costs \(k(k+\underline{\sqrt{\ell_2}})/(2(k^2-\ell_j))\) on \(N_j\)
give a pooled tail budget. Apply the capped-mass bound to
\((1/2,1/2,1/2)\) for the upper trace and to \((\omega-w_j)_{j=3}^5\) for
the charged derivative savings.

## Closed cover and replay

- The lower interval uses the score packet with \(u_1=1,\ u_2=24/25\) on \([0,24/25]\).
  The next three panels end at \(99/100\), \(124/125\), and \(9921/10000\).
  The generator bisects closed cells and proves every surviving leaf by
  the score or the derivative bound.
- The middle interval uses \(k=211/200\), so \(h=4521/40000\), and splits \(x_1\) at
  \(19921/20000\). The Haar contradiction on the lower closed cell has gap
  \(>1/1000\). On the upper closed cell the trace deficit is positive and
  its square exceeds the marginal radicand by \(>9/500\).
- The upper interval uses \(k=21/20\), so \(h=41/400\), with zero derivative credit.
  Eight closed equal subdivisions on each of \(y,z,x_4,x_5\) give 2,752
  cells after order restriction. The trace gap is \(>14/100000\) after
  upward radical rounding and the squared gap is \(>11/100000\).

Order restrictions throughout discard only strictly empty cells, retaining
every equality face. Run the standard-library generator from this directory.

    python3 -IBS wide-tail.py

It checks the SHA-256 of the #3695 generator replay.py at commit
0290a83a402e8691538963a7e762890be9ab51a4 before evaluating its bytes.
Those bytes supply the #3693 score, rectangle and rounding routines
and the #3695 capped-mass bound. A stdout receipt records the comparisons
observed in a run. The computed proof uses the inequalities above and
recomputes the closed cover and strict comparisons from rational inputs on
every run. [Generator](wide-tail.py)
