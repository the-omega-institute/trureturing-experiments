# Complete scalar bubble response of the adjoint octet and triplet

Use the classically flat $\mathrm{SU}(5)$ adjoint potential $U_0=\eta[\operatorname{tr}\Sigma^4-7(\operatorname{tr}\Sigma^2)^2/30]$ at $D=v\operatorname{diag}(-2,-2,-2,3,3)$, $\eta,v>0$. In Landau gauge the 24 real tree scalar modes are the eight octet, three triplet, twelve Goldstone and one radial singlet. Their squared masses in units of $\eta v^2$ are respectively $10,40,0,0$. The zero-momentum effective potential has a transverse Goldstone logarithm. Its pure triplet coefficient is 24 times the octet coefficient. The same massless modes propagate in the scalar two-point function at positive Euclidean momentum. [Zero-momentum Hessian and conventions](ch39-gauge-adjoint-transverse.md)

Let $\Gamma_H(P^2)$ denote the scalar-loop contribution to the Euclidean inverse propagator of a canonical octet or triplet direction $H$. Put $q=\eta v^2$. The finite difference
$$
 R_H=\frac{2\Gamma_H(2q)-\Gamma_H(q)-\Gamma_H(3q)}{\eta^2v^2}
$$
eliminates local mass and wavefunction counterterms and every momentum-independent scalar tadpole. The sign convention follows from the scalar determinant $\tfrac12\operatorname{Tr}\log(-\partial^2+U_0'')$. Its second variation has a term $-\tfrac12\operatorname{Tr}(G U'''_H G U'''_H)$, where $G$ is the tree propagator. Feynman parametrization of the Euclidean bubble gives $-\int_0^1\log[xm+(1-x)n+s x(1-x)]\,dx/(16\pi^2)$ plus a momentum-independent constant. Here $s=P^2/q$ and $m,n$ are squared masses in units of $q$. The two minus signs yield a positive coefficient for the logarithm in $\Gamma_H$.

For each unordered mass pair let $W_{mn}=\sum_{a,b}(\partial_H\partial_a\partial_b U_0)^2/(\eta^2v^2)$, summing the ordered real scalar indices with that pair of masses. The nonzero weights are

| External mode | $W_{00}$ | $W_{0,10}$ | $W_{0,40}$ | $W_{10,10}$ |
| --- | ---: | ---: | ---: | ---: |
| Octet | $8$ | $40/3$ | $0$ | $240$ |
| Triplet | $192$ | $0$ | $640/3$ | $0$ |

Block symmetry makes each value independent of the canonical representative within its irreducible multiplet. One can use $H=\operatorname{diag}(1,-1,0,0,0)/2$ or $H=\operatorname{diag}(0,0,0,1,-1)/2$. For a diagonal $H$, each pair of off-diagonal real generators picks out the derivative of its squared mass in that background. Distinct pairs do not mix, and the real and imaginary components have zero mixed derivative. The four Cartan generators contribute the cubic derivatives of the diagonal trace potential, including the mixed radial and massive channels. For example the canonical radial field changes $v$ at rate $1/\sqrt{60}$. The radial-octet vertex is $20\eta v/\sqrt{60}$ and the radial-triplet vertex is $80\eta v/\sqrt{60}$. Counting both orders gives $40/3$ and $640/3$ in the table.

Write $u=x(1-x)$ and $d=xm+(1-x)n+2u$. Then
$$
 R_H=\frac1{32\pi^2}\sum_{mn}W_{mn}\int_0^1-\log[1-(u/d)^2]\,dx .
$$
All contributing kernels are positive and finite, including the massless pair with kernel $\log(4/3)$. Direct integration and interval evaluation give $0.0076270<R_8<0.0076272$ and $0.1750204<R_3<0.1750207$. The full scalar ratio satisfies $22.94<R_3/R_8<22.96$ at these three momenta. At squared momenta $10q,20q,30q$, the same ratio lies between $8.08930$ and $8.08934$.

For any three equally spaced positive Euclidean squared momenta $q(s-h),qs,q(s+h)$ with $s>h>0$, the kernel is
$$
 K_{mn}=\int_0^1-\log\left[1-\left(\frac{h}{s+m/(1-x)+n/x}\right)^2\right]dx.
$$
Every kernel is positive and increasing either mass strictly decreases it. The massless weights have ratio $192/8=24$. The ratio of mixed-channel weights is $16$, and $K_{0,40}<K_{0,10}$. The octet also has the positive $240K_{10,10}$ contribution. Hence the full scalar ratio is strictly between zero and 24 for every such triple. Set $h/s$ to any fixed value in $(0,1)$. The integrands are bounded by the massless constant $-\log[1-(h/s)^2]$. As $s$ tends to zero, the massive kernels vanish by dominated convergence and the ratio tends to 24. As $s$ tends to infinity, each kernel tends to the massless constant and the ratio tends to the ratio of total channel weights, $76/49$.

This is a finite Euclidean readout for the scalar part of the specified renormalizable model. Gauge and mixed diagrams and continuation to physical poles require further information. Additional higher-derivative operators can change the finite difference. [Exact vertices and interval evaluation](ch39-gauge-adjoint-scalar-bubbles.py)
