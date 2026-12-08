# Correlations between trace modes preserve the equal-time vacuum obstruction

Take the original marked trace quadratic at constant spatial weight on the aligned expanding radiation background. Its vacuum fluctuation diverges in every centered regular quasifree trace state whose coordinate profile is almost surely Fourier summable with the three-derivative weight. The squared norm divided by \(R^{31}\) tends to infinity. The covariance may mix different trace modes and the state may be mixed. [Research issue #2110](https://github.com/the-omega-institute/trureturing-experiments/issues/2110) · [Original trace coefficient and product-state bound](https://github.com/the-omega-institute/trureturing-experiments/pull/2103)

## The trace restriction and its Gaussian data

Use the adapted real trace variables \(Q_j,P_j\) with \([Q_i,P_j]=i\hbar\delta_{ij}\) and \(\hbar>0\). Let \(k_j\) be their spatial Fourier mode, counted once per real oscillator. Restrict the classical quadratic to the trace sector before quantizing it. For the constant spatial test its trace part at radius \(R\) is the sum over real Fourier blocks on \(|k|\le R\) of
\[
  a(k)P_k^{\mathsf T}P_k
       +\operatorname{Weyl}(Q_k^{\mathsf T}B_kP_k)
       +Q_k^{\mathsf T}D_kQ_k,
 \qquad
 a(k)=\frac{\ell^{-2}|k|^2/6-h^2/2}{2hm_0}.
\]
Here a nonzero Fourier block has the real sine and cosine components. Translation invariance of the background and constant weight prevent mixing of different Fourier blocks in the quadratic, independently of any mixing in the state covariance. By the derivative count in #2103, \(\|B_k\|+\|D_k\|\le C\langle k\rangle^6\), with \(\langle k\rangle=\sqrt{1+|k|^2}\). There is a fixed finite low-mode set beyond which \(a(k)\ge c\langle k\rangle^2\).

In the GNS representation of a centered quasifree trace state let \(\Omega\) be its cyclic vector, and put \(q_j=Q_j\Omega,\ p_j=P_j\Omega,\ \sigma_j=\|q_j\|\). These vectors lie in the one-particle space given by the complex span of linear field vectors. The two-point function gives \(\operatorname{Im}\langle q_i,p_j\rangle=\hbar\delta_{ij}/2\), up to the convention for the linear slot, hence \(\|p_j\|\sigma_j\ge\hbar/2\). It also gives \(\operatorname{Im}\langle p_i,p_j\rangle=0\) because the trace momenta commute. Wick's rule identifies a centered Weyl quadratic on \(\Omega\) with its symmetric two-tensor, with norm \(\sqrt{2}\) times the tensor norm. For example, subtracting the scalar means gives \(\langle (X^2-\omega(X^2))\Omega,(Y^2-\omega(Y^2))\Omega\rangle=2\langle X\Omega,Y\Omega\rangle^2\) for real linear fields \(X,Y\). Polarization gives the mixed terms. These identities use the state's quasifree two- and four-point functions. [Quasifree Wick identity and canonical covariance, Theorems 38 and 39](https://arxiv.org/pdf/math-ph/0511030#page=39)

## Coordinate widths and the momentum pairs

The joint coordinate law is a centered Gaussian law with each marginal of width \(\sigma_j>0\). Put \(d_j=\langle k_j\rangle^3\sigma_j\). Almost-sure finiteness of the weighted Fourier absolute sum is equivalent to \(\sum_j d_j<\infty\), allowing arbitrary correlations. One implication is finite expectation. For the other, take increasing finite sums \(X_n=\sum_{j\le n}\langle k_j\rangle^3|Q_j|\) as classical random variables in the joint coordinate law. Then
\[
 \mathbb E X_n=\sqrt{2/\pi}\sum_{j\le n}d_j,\qquad
 \mathbb E X_n^2\le (\sum_{j\le n}d_j)^2
\]
by Cauchy–Schwarz for the cross terms. If the sum of widths diverges, Paley–Zygmund gives \(\Pr(X_n\ge \mathbb E X_n/2)\ge1/(2\pi)\) for all \(n\). Monotonicity in \(n\) then gives \(\Pr(\lim_n X_n=+\infty)\ge1/(2\pi)\).

Discard the fixed finite low-mode set for the following estimates and define \(Y_R=\sum_{j\le R}a_jp_j\otimes p_j\) with \(a_j=a(k_j)\). The notation \(j\le R\) means a Fourier-radius cutoff. The reality of the momentum Gram matrix gives
\[
 \|Y_R\|^2=\sum_{i,j\le R} a_i a_j\langle p_i,p_j\rangle^2
     \ge \sum_{j\le R}a_j^2\|p_j\|^4,\qquad
 \|Y_R\|\ge L_R^2/\sqrt{N_R},
 \qquad L_R^2=\sum_{j\le R}a_j\|p_j\|^2 .
\]
The second inequality is the trace-to-Hilbert–Schmidt bound on the same \(N_R\)-dimensional weighted Gram matrix. Write \(\delta_R=\sum_{R/2<|k_j|\le R}d_j\). On the final annulus, the CCR give \(a_j\|p_j\|^2\ge cR^8 d_j^{-2}\). The number \(n_R\) of annular oscillators grows like \(R^3\). Jensen's inequality applied to \(x^{-2}\) and \(x^{-4}\) therefore yields
\[
 L_R\ge c R^4 n_R^{3/2}/\delta_R,\qquad
 \|Y_R\|^2\ge c R^{16}n_R^5/\delta_R^4\ge c'R^{31}/\delta_R^4 .
\]

## Bounding the other trace terms

For a fixed Fourier block let the matrices of columns \(q_j,p_j\) be \(\mathsf Q_k,\mathsf P_k\), and assemble them as maps from the cutoff coefficient space to the one-particle space. The weighted map with columns \(\sqrt{a_j}p_j\) has Hilbert–Schmidt norm \(L_R\). The map with blocks \(\mathsf Q_kB_k/\sqrt{a(k)}\) has squared Hilbert–Schmidt norm at most
\[
 C\sum_{j\le R}\langle k_j\rangle^{10}\sigma_j^2
   \le C'\,R^4\sum_j d_j^2.
\]
The mixed pair tensor therefore has norm at most \(C R^2\|d\|_{\ell^2} L_R\) by the Hilbert–Schmidt product inequality and contraction under symmetrization. Its ratio to \(\|Y_R\|\) is at most \(C R^2\sqrt{N_R}\|d\|_{\ell^2}/L_R\), which tends to zero by the annular lower bound and \(N_R=O(R^3)\). The coordinate tensor has norm at most \(C\sum_j \langle k_j\rangle^6\sigma_j^2=C\sum_j d_j^2<\infty\). Fixed low-mode contributions have finite norm as well. It follows that the squared norm of the centered trace quadratic on \(\Omega\), divided by \(R^{31}\), tends to infinity since \(\delta_R\to0\). Scalar energy subtractions leave this centered component unchanged.

## Trace restriction and joint states

The conclusion applies to the trace-restricted quadratic in the quasifree marginal. With a product state between the trace and complementary fields, this centered vector is also the two-trace, complementary-vacuum projection of the full Weyl quadratic. For general joint quasifree states that projection need not isolate the trace terms. For example in a two-mode squeezed state with parameter \(s\ne0\), trace columns can be written
\[
 q=\frac{\cosh(s)e_1+\sinh(s)e_2}{\sqrt 2},
 \qquad
 p=i\frac{\cosh(s)e_1-\sinh(s)e_2}{\sqrt 2}.
\]
They already span the joint one-particle space. The complementary columns are obtained by exchanging \(e_1,e_2\). All cross CCR vanish, yet the trace tensor \(q\otimes q+p\otimes p\) equals the complementary tensor. Their difference vanishes. This illustrates why the trace restriction alone leaves the effect of arbitrary joint trace–field covariance on the full marked quadratic open.

## Replay

    python3 -B ch39-correlated-trace-vacuum.py

The replay checks real momentum Gram matrices, the norm and covariance estimates in a dense finite covariance, and the cancellation in a two-mode squeezed state. The continuum divergence follows from the analytic bounds.
