# Volume-clock entanglement with common timing jitter

For the controlled-sign volume-clock gate, a common real offset \(X\) yields a separable output exactly when \(\mathbb E e^{4iX}+\mathbb E e^{2iX}=0\). Precisely in that case the output is reproducible by a mixture of the two systems' local evolutions at a shared classical time. Centered Gaussian offsets preserve entanglement at every finite variance. [Research issue #1485](https://github.com/the-omega-institute/trureturing-experiments/issues/1485) · [Volume-clock gate at the landed revision](https://github.com/the-omega-institute/trureturing-experiments/blob/25d3baef3f274e7efe93cc645f09488eaff514c9/experiments/quantum-geometry/volume-clock-entanglement/README.md)

## Partial transpose for arbitrary offsets

Use the input \(|++\rangle\), the equal-clock physical norm, and the ordered square-root energies \(1,5,5,7\). At the dimensionless clock reading \(\pi/2+X\), the state, up to an overall phase, is
\[
 |\psi_X\rangle=\tfrac12(1,e^{-4iX},e^{-4iX},-e^{-6iX})^{\mathsf T}.
\]
Write \(a=\mathbb E e^{4iX}\), \(b=\mathbb E e^{2iX}\), and \(c=\mathbb E e^{6iX}\). Averaging over the offset gives the density matrix \(\rho\) and its partial transpose on the second subsystem,
\[
 4\rho=\begin{pmatrix}
 1&a&a&-c\\
 \bar a&1&1&-b\\
 \bar a&1&1&-b\\
 -\bar c&-\bar b&-\bar b&1
 \end{pmatrix},\qquad
 M=4\rho^{T_B}=\begin{pmatrix}
 1&\bar a&a&1\\
 a&1&-c&-b\\
 \bar a&-\bar c&1&-\bar b\\
 1&-\bar b&-b&1
 \end{pmatrix}.
\]
Put \(v_0=(|00\rangle-|11\rangle)/\sqrt2\), \(v_+=(|00\rangle+|11\rangle)/\sqrt2\), \(v_s=(|01\rangle+|10\rangle)/\sqrt2\), and \(v_a=(|01\rangle-|10\rangle)/\sqrt2\). The quadratic form of \(M\) on \(v_0\) is zero and
\[
 Mv_0=(0,a+b,\overline{a+b},0)^{\mathsf T}/\sqrt2 .
\]
A positive semidefinite Hermitian matrix kills every vector on which its quadratic form is zero. Hence positivity of the partial transpose requires \(a+b=0\).

Suppose \(a+b=0\). A common local phase \(D=\operatorname{diag}(1,\zeta)\) acts by \(D\otimes D\) and transforms the three moments to \((a\bar\zeta,b\bar\zeta,c\bar\zeta^2)\). On the partial transpose this gives conjugation by \(D\otimes\bar D\), which preserves its spectrum. Choose the phase to make the transformed \(a\) real, and denote the transformed moments by the same symbols. Then \(b=-a\) and \(M\) kills \(v_0\). In order \((v_+,v_s,v_a)\) its remaining block is
\[
 \begin{pmatrix}
 2&2a&0\\
 2a&1-\operatorname{Re}c&i\operatorname{Im}c\\
 0&-i\operatorname{Im}c&1+\operatorname{Re}c
 \end{pmatrix}.
\]
This is also the block of \(S(4\rho)S\) in order \((v_s,v_0,v_+)\), where \(S=\operatorname{diag}(1,1,1,-1)\). That matrix is positive because it is a unitary conjugate of the density matrix scaled by four. The block equality includes complex \(c\). Thus \(\rho^{T_B}\ge0\) exactly when \(a+b=0\). For two qubits, positivity of the partial transpose is equivalent to separability. [Peres's necessary condition](https://arxiv.org/abs/quant-ph/9604005) · [Horodecki separability criterion](https://arxiv.org/abs/quant-ph/9605038)

## Shared classical time

The states \(\psi_X\) are symmetric under exchange. If \(\rho\) is separable, decompose it into pure product terms. Its zero expectation on the antisymmetric subspace forces each nonzero-weight term to be symmetric. For a product vector this means the two local vectors are proportional, so each term has form \(|u\rangle\otimes|u\rangle\) up to a phase. Set \(p=|\langle0|u\rangle|^2\). The one-system probability of \(0\) and the joint probability of \(00\) give \(\mathbb E p=1/2\) and \(\mathbb E p^2=1/4\). Their variance identity forces \(p=1/2\) in every nonzero-weight term. Thus both factors are the same equatorial qubit. The equal nonzero local gaps let one shared time realize any common equatorial phase. Conversely every mixture of these shared-time products is separable.

For symmetric offsets \(X=\pm\pi/6\) of equal probability, the moments are \(a=-1/2\), \(b=1/2\), \(c=-1\). The resulting state is an exact mixture of the products with common local phases \(+1\) and \(-1\), of weights \(1/4\) and \(3/4\). The mean local phase is \(-1/2\) and its second moment is \(1\), reproducing the corresponding entries of \(4\rho\).

An example with complex \(c\) uses \(Y=e^{2iX}\) taking values \((3+4i)/5,(-3+4i)/5,-i,1\) with weights \(25/117,25/117,40/117,27/117\), respectively. Then \(b=\mathbb E Y=3/13\), \(a=\mathbb E Y^2=-3/13\), and \(c=\mathbb E Y^3=3/13+32i/65\). The partial-transpose block identity applies with its nonzero imaginary entry.

## Distance from shared classical time

Put \(z=a+b\). The closest shared-time state has moments \(((a-b)/2,(b-a)/2,c)\) in the display for \(4\rho\). To see that this state is physical, average \(\rho\) with its entrywise conjugate after applying \(X\otimes X\), where \(X\) exchanges the two local energy eigenvectors. This sends \((a,b,c)\) to \((-b,-a,c)\) and preserves positivity. The average therefore has the zero-sum moment condition, so the shared-time construction above realizes it.

Write \(\Delta=\rho-\rho_{\mathrm{shared}}\) for this candidate and \(s=(|01\rangle+|10\rangle)/\sqrt2\). The matrix \(4\Delta\) has the form
\[
4\Delta=|u\rangle\langle s|+|s\rangle\langle u|,\qquad
|u\rangle=(z|00\rangle-\overline z|11\rangle)/\sqrt2 .
\]
It has nonzero eigenvalues \(+|z|\) and \(-|z|\) when \(z\ne0\). Every shared-time state has \(\rho_{00,01}=\rho_{01,11}\), so it has zero expectation of the observable \(4\Delta/|z|\). This observable has operator norm one and expectation \(|z|/2\) on \(\rho\). The trace-distance bound from this observable is attained by the constructed average:
\[
\inf_{\sigma\ \mathrm{shared\ time}}\tfrac12\|\rho-\sigma\|_1
=\frac{|a+b|}{4}.
\]
The zero-sum case gives distance zero. For centered Gaussian jitter with variance \(\sigma^2\), the distance is \((e^{-8\sigma^2}+e^{-2\sigma^2})/4\).

## Centered Gaussian jitter

For \(X\) centered Gaussian with variance \(\sigma^2\), let \(t=e^{-2\sigma^2}\). Then \(a=t^4\), \(b=t\), and \(c=t^9\). At every finite variance \(a+b>0\). In the real basis \((v_0,v_s,v_+,v_a)\), \(v_a\) has scaled eigenvalue \(1+c\), and \(M\) has the three-dimensional block
\[
 \begin{pmatrix}
 0&s&0\\
 s&1-c&d\\
 0&d&2
 \end{pmatrix},\qquad s=a+b,\quad d=a-b .
\]
Its determinant is \(-2s^2<0\) and its trace is positive, so it has exactly one negative eigenvalue \(-x\). The positive root \(x\) obeys
\[
 x\big[(1-c+x)(2+x)-d^2\big]-s^2(2+x)=0 .
\]
The negativity of the density matrix is \(x/4\). As \(\sigma^2\to\infty\), the lower block tends to \(\operatorname{diag}(1,2)\) and \(x\to0\) by continuity of the eigenvalues. The Schur complement gives \(x=s^2[(B+xI)^{-1}]_{11}\), with \(B\) the lower \(2\times2\) block. Since \(s/t\to1\), this gives \(x\sim t^2\) and negativity \(\sim e^{-4\sigma^2}/4\).

The setup uses the supplied clock offset distribution, deparametrized observable algebra, and two-system factorization of the reduced model.

## Exact replay

The replay checks the discrete shared-time density matrix and the complex block signs with rational arithmetic. It brackets the centered Gaussian negative eigenvalue with rational bisection at \(t=1,1/2,1/10,1/1000\).

~~~sh
python3 ch39-volume-clock-jitter.py
~~~
