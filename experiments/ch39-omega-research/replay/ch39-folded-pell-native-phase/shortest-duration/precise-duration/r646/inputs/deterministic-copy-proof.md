# Deterministic measure-and-prepare copy cost for pinched two-level seeds

Fix \(m\ge2\), positive distinct slopes \(c_1,\dots,c_m\), known \(0<r<1\), and \(x\downarrow0\). For \(t_i=c_i x\), write
\[
 \rho_i=\frac{1}{1+t_i^2}\begin{pmatrix}1&rt_i\\rt_i&t_i^2\end{pmatrix},
 \qquad \sigma_i=\rho_i^2/\operatorname{tr}(\rho_i^2).
\]
The device is given \(k\) independent copies of one promised input, with unknown label \(i\). Let \(k_{\mathrm{EB}}(x)\) be the least \(k\) for which one deterministic measure-and-prepare channel maps each \(\rho_i^{\otimes k}\) exactly to \(\sigma_i\). The measurement may be collective. With \(\Delta=\min_{i\ne j}|c_i-c_j|\) and natural logarithms,
\[
 \frac{2}{\Delta^2}
 \le\liminf_{x\downarrow0}\frac{k_{\mathrm{EB}}(x)}{x^{-2}\log(1/x)}
 \le\limsup_{x\downarrow0}\frac{k_{\mathrm{EB}}(x)}{x^{-2}\log(1/x)}
 \le\frac{4}{r^2\Delta^2}.
\]
The construction also gives deterministic exact conversion by a general channel at some finite \(k\) for all sufficiently small \(x\). The lower bound concerns measure-and-prepare channels. The unrestricted deterministic optimum remains open. [Finite-candidate postselection problem](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7726432264)

## Lower bound

Set \(z_i=rt_i\), \(\delta_i=(1-r^2)t_i^2\), and write \(\sigma_i=B_i/\tau_i\), where \(\tau_i=\operatorname{tr}(B_i)\) and
\[
 B_i=\begin{pmatrix}1&\mu_i\\\mu_i&\mu_i^2+h_i\end{pmatrix},
 \qquad
 \mu_i=\frac{rt_i(1+t_i^2)}{1+r^2t_i^2},
 \qquad h_i=\frac{\delta_i^2}{(1+r^2t_i^2)^2}.
\]
Let \(v_i=(1,\mu_i)/\sqrt{1+\mu_i^2}\) and \(e_i(q)=\operatorname{tr}[(I-v_iv_i^*)q]\). The target obeys \(e_i(\sigma_i)=h_i/[(1+\mu_i^2)\tau_i]=O(x^4)\). Fix a closest pair \(i,j\). A measure-and-prepare channel has measured outcome \(y\) and prepared state \(q_y\). Decide between \(i,j\) by the smaller of \(e_i(q_y)\) and \(e_j(q_y)\). The smallest eigenvalue of the sum of those two error projectors is \(1-|\langle v_i,v_j\rangle|\). Thus on a wrong decision under label \(i\), its cost \(e_i(q_y)\) is at least \((1-|\langle v_i,v_j\rangle|)/2 = (r^2\Delta^2/4+o(1))x^2\). The analogous bound holds under label \(j\). Linearity and exact output then give decision error \(O(x^2)\) under either label.

Purify each input by \((|00\rangle+t_i|1\rangle(r|0\rangle+\sqrt{1-r^2}|1\rangle))/\sqrt{1+t_i^2}\). The squared pair overlap is \(f=(1+t_it_j)^2/[(1+t_i^2)(1+t_j^2)]=1-\Delta^2x^2+O(x^4)\). Discriminating on the actual input factors cannot be easier than with the purifying systems available. For the pure copies the equal-prior error is \((1-\sqrt{1-f^k})/2\ge f^k/4\), by the two eigenvalues of the difference of the rank-one projectors. Hence \(f^k=O(x^2)\) and the lower limit follows. [Holevo–Helstrom theorem](https://johnwatrous.com/wp-content/uploads/TQI.pdf#page=132)

## Upper bound

Measure \(X\) on each copy and choose a label by the nearest sample mean to its \(X\) expectation, \(2rt_i/(1+t_i^2)\). The minimum spacing is \(2r\Delta x+O(x^3)\). At \(k\ge Kx^{-2}\log(1/x)\) with \(K>4/(r^2\Delta^2)\), Hoeffding's inequality gives maximum misclassification probability \(\varepsilon=o(x^2)\). Let \(P_{ij}\) be the probability of guessing \(j\) under input \(i\). It is row stochastic with \(\|P-I\|_\infty\le2\varepsilon\), where the matrix norm is the maximum absolute row sum. Thus \(P\) is invertible for small \(x\) and \(\|P^{-1}-I\|_\infty\le2\varepsilon/(1-2\varepsilon)\). Define \(q_j=\sum_i(P^{-1})_{ji}\sigma_i\). These have trace 1 because \(P^{-1}\mathbf1=\mathbf1\). [Hoeffding's inequality](https://elliotpaquette.github.io/high-dimensional-probability/lectures/04-tails.html)

To see positivity, apply to each \(q_j\) the congruence which takes \(\sigma_j\) to the identity by subtracting \(\mu_j\) in the lower row, scaling that row by \(h_j^{-1/2}\), and scaling both rows by \(\sqrt{\tau_j}\). Under this congruence \(\sigma_i\) becomes positive with trace
\[
 \frac{\tau_j}{\tau_i}\left(1+\frac{(\mu_i-\mu_j)^2+h_i}{h_j}\right)=O(x^{-2})
\]
uniformly in the fixed label set. Therefore the congruenced \(q_j\) is \(I\) plus a Hermitian matrix of norm \(O(\varepsilon x^{-2})=o(1)\). Every \(q_j\) is a density operator. Preparing \(q_j\) after outcome \(j\) gives exact output \(\sum_jP_{ij}q_j=\sigma_i\). Letting \(K\) decrease to \(4/(r^2\Delta^2)\) gives the upper limit.
