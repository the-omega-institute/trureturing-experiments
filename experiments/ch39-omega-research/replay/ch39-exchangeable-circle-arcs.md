# Three exchangeable real rays on a shrinking great-circle arc

On a single fixed great circle the real three-ray Gram determinant vanishes, so its real Bargmann product is determined additively by the three squared overlaps. Two preparations with identical pair laws therefore give it the same mean. A different symmetric readout distinguishes such preparations using the three squared overlaps from the **same trial**. Write $q_i=(\cos\theta_i,\sin\theta_i)$ in an orthonormal frame of the great-circle plane, $\kappa_{ij}=\cos^2(\theta_i-\theta_j)$, and set
$$
 O=\prod_{i<j}(1-\kappa_{ij}),\qquad
 H=\tfrac13\sum_{\rm cyclic}\cos(2\theta_i+2\theta_j-4\theta_k).
$$
Both observables respect all permutations, either orientation of the plane, common rotations and separate changes of ray lift. With $d_{ij}=2(1-\kappa_{ij})$ there is the exact identity
$$
 H=1-\sum d_{ij}+\tfrac13\sum d_{ij}^2+\tfrac23\prod d_{ij}.
$$
Indeed $c_{ij}=1-d_{ij}=\cos(2\theta_i-2\theta_j)$ are the Gram entries of three unit vectors in a real plane. Their determinant gives $1+2\prod c_{ij}=\sum c_{ij}^2$, and $2c_{ik}c_{jk}-c_{ij}=\cos(2\theta_i+2\theta_j-4\theta_k)$. In particular $H$ equals an additive function of pairs plus $(16/3)O$. [Real Gram identity](https://github.com/the-omega-institute/trureturing-books/blob/97105fef4b7f8807bf1a9495e4a38aafc5692f00/books/omega-math/en/ch06-bargmann-gram-spherical-trigonometry.md) · [Fixed-plane cubic degeneracy](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7312898737)

Condition on an arc of half-length $r>0$ and center $\theta_0$. Start with three independent points uniform in arclength, $\theta_i=\theta_0+r x_i$, $x_i\sim\operatorname{Unif}[-1,1]$. Let $E_i$ integrate the $i$th coordinate under this reference law and take $F=\prod_i(1-E_i)H$, $L_r=\|F\|_\infty$. For sufficiently small $r$ the quantity $L_r$ is positive. The two densities $1\pm cF/L_r$, $0<c<1$, are strictly positive and exchangeable. Integrating out any one endpoint returns the two-point product reference. The construction transforms equivariantly when the arc and the rays are rotated or reflected together. A common random rotation hides the arc center while preserving the pair agreement and the measured $O,H$. Conditioned on that arc the two expectation differences satisfy exactly
$$
 \Delta H=2c\, E[F^2]/L_r,\qquad \Delta O=\tfrac3{16}\Delta H .
$$
The first identity uses orthogonality of the three-coordinate centered projection to functions of two coordinates. In terms of the **half-length** $r$,
$$
 E[F^2]=\tfrac{32768}{18225}r^{12}+O(r^{14}),\quad
 L_r=\tfrac{2048}{135}r^6+O(r^8),\quad
 \Delta H=\tfrac{32c}{135}r^6+O(cr^8),\quad
 \Delta O=\tfrac{2c}{45}r^6+O(cr^8).
$$
If each edge instead supplies a conditionally independent fidelity bit with success probability $\kappa_{ij}$ on this triple, the probability that all three fail is $EO$. With ideal real-valued fidelities $O/r^6$ is bounded by four: $|\sin t|\le|t|$ and for three numbers in $[-1,1]$ the product of their three squared differences is at most four. The maximum is attained by the squared differences of $(-1,0,1)$, as follows by fixing the two extremes and placing the third halfway between them. The ideal scaled mean gap tends to $2c/45$. Under the reference, the limiting mean of $O/r^6$ is $3!\det(m_{i+j})_{0\le i,j\le2}=8/45$: expand the two Vandermonde determinants and use independence. The positive and negative preparations therefore give $E_\pm O=(8\pm c)r^6/45+O(r^8)$, with rate ratio tending to $(8+c)/(8-c)$ and signed difference divided by sum tending to $c/8$. For a shared zero height specifying $r$, one first conditions on its arc and then averages the responses with the common height law.

**Moment and sup-norm calculation.** Put $m_n=E x^n$, equal to zero for odd $n$ and $1/(n+1)$ for even $n$. Put $U_n(x)=x^n-m_n$. The sine expansion of $O$ and the pair identity give
$$
 F=r^6 T+O(r^8),\qquad
 T=\tfrac{16}{3}\prod_i(1-E_i)\prod_{i<j}(x_i-x_j)^2
$$
uniformly on the cube. In $T=\sum_e t_e\prod_i U_{e_i}(x_i)$ the only exponent triples are the distinct permutations of $(4,1,1)$, $(3,2,1)$ and $(2,2,2)$. Their respective coefficients are $-32/3$, $32/3$ and $-32$. Thus the finite rational sum $\sum_{e,f}t_et_f\prod_i(m_{e_i+f_i}-m_{e_i}m_{f_i})$ is $32768/18225$.

For an exact sup bound, simultaneous sign reversal and permutation reduce the cube to $x_i=s_i y_i$ with $0\le y_i\le1$ and $s=(1,1,1)$ or $(1,1,-1)$. In the degree-four Bernstein basis, the coefficient of $U_n(s_i y_i)$ at position $j\in\{0,\ldots,4\}$ is $s_i^n\binom{j}{n}/\binom4n-m_n$, with a zero binomial when $j<n$. The tensor coefficients are consequently $\sum_e t_e\prod_i(s_i^{e_i}\binom{j_i}{e_i}/\binom4{e_i}-m_{e_i})$. Taking the minimum and maximum over the 125 triples $j$ gives
$$
 [-488/135,1024/135]\quad\text{and}\quad[-2048/135,1312/135]
$$
respectively. The nonnegative Bernstein basis sums to one. The corner $(1,1,-1)$ has $T=-2048/135$, proving the sharp absolute norm. These computations and the orthogonal projection give all four coefficients above.

**Why distinguishing one point changes the power.** Any fixed $C^6$ readout near the coincident triple that is invariant under common circle translations, reflection and all permutations has mean difference $O(r^6)$ under *any* two arc-supported laws with identical pair marginals. Common translations allow the Taylor expansion in $y_i=\theta_i-\bar\theta$, with $\sum y_i=0$. Reflection removes odd orders. A symmetric homogeneous polynomial on this plane of degree two or four is respectively a multiple of $\sum y_i^2$ or its square, by the elementary symmetric polynomials. Both are sums of pair functions up to constants: $\sum(\theta_i-\theta_j)^2=3\sum y_i^2$ over unordered pairs and $\sum(\theta_i-\theta_j)^4=\tfrac12(\sum(\theta_i-\theta_j)^2)^2$. This proves the sixth-order bound and the constructed $O$ attains the order. If one point is distinguished, a rotation- and reflection-invariant harmonic can retain a fourth-order three-coordinate part. For example, with frequency vector $a=(2,2,-4)$ the quartic part of $\prod_i(1-E_i)\cos(r\,a\cdot x)$ is $r^4(a_1a_2a_3/2)\sum_i a_i U_2(x_i)\prod_{j\ne i}x_j$. It is nonzero. If both preparations remain exchangeable, marking a point only during analysis gives the same harmonic mean as the cyclic average on each preparation. A fourth-order difference can be obtained by centering the distinguished harmonic itself to tilt the preparation before the observations. Cycling the distinguished point cancels the displayed quartic because $\sum_i a_i=0$. The order statement concerns smooth fixed readouts. Dividing by the known half-length to the sixth power changes the measured scale.

For finite arc lengths the reference variance can also be obtained without small-angle approximation. Write $s(z)=\sin(zr)/(zr)$, $s(0)=1$, $C(a,b)=s(a+b)-s(a)s(b)$, and let $\mathcal A$ consist of the three distinct permutations of $(2,2,-4)$. Centering each factor of $\exp(ir\,a\cdot x)$ independently and taking real parts gives
$$
 EF^2=\tfrac1{18}\sum_{a,b\in\mathcal A}\left[\prod_{i=1}^3 C(a_i,b_i)+\prod_{i=1}^3 C(a_i,-b_i)\right].
$$

[Labelled endpoint and rational Bernstein replay](ch39-labelled-circle-arcs.md) · [Exact finite calculation](ch39-circle-arc-orders.py)
