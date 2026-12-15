# Leading constant for two promised slopes

Under the same model as [the general finite-set bounds](PROOF.md), assume there are two positive slopes \(c_1<c_2\). Set
\[
a_i=(1-r^2)c_i^2,\qquad
b=r^2(c_2-c_1)^2,\qquad
u_*=\frac{a_2-a_1}{\log(a_2/a_1)}.
\]
Define \(I=a_1-u_*+u_*\log(u_*/a_1)\), which also equals \(a_2-u_*+u_*\log(u_*/a_2)\). Then
\[
 k_{\mathrm{EB}}(x)\sim \frac{2}{b+I}\,x^{-2}\log(1/x).
\]
This is the copy cost for deterministic measure-and-prepare channels with a collective measurement. The unrestricted coherent cost is a separate question.

## Discrimination in the double scaling

Let \(L=kx^2\) and take \(L/\log(1/x)\to K>0\). Write \(\lambda_i\) for the smaller eigenvalue of \(\rho_i\) and \(u_i\) for its unit top eigenvector. Direct diagonalization gives \(\lambda_i=a_i x^2+O(x^4)\) and \(|\langle u_1,u_2\rangle|^2=1-bx^2+O(x^4)\). We show that the optimal binary equal-prior error \(e_k(x)\) satisfies
\[
 \log e_k(x)=-(b+I)L+o(L).
\]

For the upper bound, choose fixed \(s\in(0,1)\) with \(a_1^s a_2^{1-s}=u_*\). Then
\[
\operatorname{tr}(\rho_1^s\rho_2^{1-s})
 =1-\bigl[b+s a_1+(1-s)a_2-u_*\bigr]x^2+o(x^2)
 =1-(b+I)x^2+o(x^2).
\]
The top-top and bottom-bottom eigenspace overlaps are each \(1-bx^2+O(x^4)\). The two remaining terms are \(o(x^2)\) since their overlaps are \(O(x^2)\) and each has a positive power of one smaller eigenvalue. Equality of the two formulas for \(I\) and the condition on \(s\) give the second equality. The finite-sample Chernoff bound \(e_k\le\frac12(\operatorname{tr}\rho_1^s\rho_2^{1-s})^k\) gives the upper exponent in the required joint scaling. [Audenaert et al., The Quantum Chernoff Bound](https://arxiv.org/abs/quant-ph/0610027)

For the lower bound, use the common two-dimensional Schur–Weyl decomposition of the \(k\)-fold tensor. The block indexed by \((k-\ell,\ell)\) carries \(\det^\ell\otimes\operatorname{Sym}^{k-2\ell}\) and has multiplicity \(m_{k,\ell}=\binom k\ell-\binom k{\ell-1}\). Within this block each input is positive and dominates its top-eigenvector summand. After tracing the maximally mixed multiplicity factor the latter has weight \(w_i=m_{k,\ell}\lambda_i^\ell(1-\lambda_i)^{k-\ell}\) and pure direction \(u_i^{\otimes(k-2\ell)}\). Dropping all other positive terms is a lower bound for every test. The exact weighted two-pure-state testing formula therefore gives
\[
e_k(x)\ge\frac{\min(w_1,w_2)}{4}
 |\langle u_1,u_2\rangle|^{2(k-2\ell)}.
\]
The formula follows by taking the two eigenvalues of the difference of weighted rank-one states and using \(1-\sqrt{1-v}\ge v/2\). [Common Schur measurements and Young sectors](https://arxiv.org/abs/quant-ph/0102027)

Take \(\ell=\lfloor u_* L\rfloor\). The multiplicity differs from \(\binom k\ell\) by the relative factor \(1-\ell/(k-\ell+1)=1+O(x^2)\). Since \(\ell=O(L)\), the logarithm of \(\binom k\ell /(k^\ell/\ell!)\) is \(O(\ell^2/k)=o(L)\). Stirling's formula has logarithmic remainder \(O(\log L)=o(L)\) here. Substitution yields \(\log w_i=-L[a_i-u_*+u_*\log(u_*/a_i)]+o(L)=-LI+o(L)\) for each \(i\). The direction overlap supplies \(-Lb+o(L)\). This proves the lower exponent with the parameters varying jointly.

## Exact channel conversion

The decision extracted from any deterministic measure-and-prepare channel has error \(O(x^2)\). At \(K<2/(b+I)\) the discrimination lower bound gives \(e_k/x^2\to\infty\), so such a channel cannot exist. At \(K>2/(b+I)\), the optimal binary test has \(e_k=o(x^2)\), and each conditional error is at most \(2e_k\). Inverting its confusion matrix and checking the positive prepared states by the same relative congruence gives an exact deterministic channel. Increasing \(k\) preserves feasibility because extra copies can be discarded. Applying the two strict margins and taking \(K\to2/(b+I)\) proves the stated asymptote.
