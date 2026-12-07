# Self-adjoint mixed Wick density on the marked Fourier ray

Use the fixed clock average, transverse spatial average and regular Gaussian of the mixed density construction. Let \(b>0\) be its bracket scale, \(H=L^2(\mathbb T,dx/(2\pi))\) and \(H_0=\{1\}^{\perp}\). For smooth nonnegative \(f\), the equal-weight mixed density on the smooth finite-particle domain has a nonnegative self-adjoint realization given by second quantization of the one-particle Friedrichs extension. The Fourier-cutoff densities converge to it in strong resolvent sense. If \(f,g\) have disjoint supports on the projected circle, all spectral projections of the two realizations commute. [Mixed density construction](https://github.com/the-omega-institute/trureturing-experiments/tree/1e968ce9e000e503e11c7b799df2c74a1e417f79/experiments/quantum-geometry/mixed-wick-density) · [Research issue #1891](https://github.com/the-omega-institute/trureturing-experiments/issues/1891)

## Weighted derivative domain

Put \(D=-i\partial_x\) and let \(S=\operatorname{sgn}(D)\) on \(H_0\). This is a unitary involution. On smooth functions in \(H_0\),
\[
 S |D|M_f|D|S= D M_f D .
\]
On full \(H\) first consider the form of \(D M_f D\). Write \(a=\sqrt f\). If \(M=\|f''\|_\infty>0\), apply the periodic lift of Taylor's upper bound at the increment \(-f'(x)/M\) to obtain \(|f'(x)|^2\le 2M f(x)\). Thus \(|a'|\le\sqrt{M/2}\) on each interval where \(f>0\). The same global Lipschitz bound follows by continuity at the endpoints, where \(a=0\). For \(M=0\) the function is constant.

Define \(T_f u=a u'=(au)'-a'u\) in distributions with maximal domain
\[
 \mathcal D(T_f)=\{u\in H:(au)'-a'u\in H\}.
\]
This operator is closed since convergence of \(u\) in \(H\) gives convergence of \((au)'-a'u\) in distributions. Smooth periodic functions are dense in its graph norm. Indeed, let \(J_\epsilon\) be convolution with a smooth approximate identity \(\rho_\epsilon\) supported near zero. For \(u\in\mathcal D(T_f)\), the difference \(T_fJ_\epsilon u-J_\epsilon T_fu\) has integral kernel
\[
 (a(x)-a(y))\rho_\epsilon'(x-y)+a'(y)\rho_\epsilon(x-y).
\]
The Lipschitz constant and \(\int |z||\rho_\epsilon'(z)|\,dz\) give uniform bounds on the kernel integrals in each variable, and hence on the operator norms on \(H\). The difference tends strongly to zero on smooth \(u\), since \(J_\epsilon u\to u\) in \(H^1\) and \(J_\epsilon T_fu\to T_fu\) in \(H\). Uniform boundedness and density give strong convergence on \(H\). It follows that \(J_\epsilon u\to u\) in the graph norm. The Friedrichs form of \(D M_f D\) is therefore \(q_f[u]=\|T_f u\|^2\) on \(\mathcal D(T_f)\), including smearing functions that vanish on open intervals or at isolated points. Denote its associated operator by \(L_f\). The constants are in its kernel, so \(H_0\) reduces it.

## Cutoff convergence

Let \(P_N\) project onto \(0<|n|\le N\). On \(H_0\) the cutoff \(P_N D M_f D P_N\), extended by zero on the unused modes, has bounded form \(q_{f,N}[u]=\|T_fP_Nu\|^2\). If \(u_N\rightharpoonup u\) in \(H_0\), then \(P_Nu_N\rightharpoonup u\), because the projections converge strongly to the identity there. Along a subsequence realizing a finite lower limit of \(q_{f,N}[u_N]\), take a further subsequence with a weak limit of \(T_fP_Nu_N\) in \(H\). Testing against smooth functions identifies that limit with \(T_fu\). Weak lower semicontinuity bounds \(q_f[u]\) by the lower limit. For any \(u\in\mathcal D(T_f)\cap H_0\), choose smooth mean-zero \(u_j\to u\) in graph norm. For fixed \(j\), \(P_Nu_j\to u_j\) in \(H^1\). Choosing \(j\to\infty\) sufficiently slowly with \(N\) gives a recovery sequence converging strongly to \(u\) with form values tending to \(q_f[u]\).

These are the two Mosco conditions, so the one-particle cutoff converges in strong resolvent sense to \(L_f|_{H_0}\). Conjugation by \(S\) gives the desired one-particle limit for \(|D|M_f|D|\). Strong resolvent convergence of self-adjoint operators implies strong convergence of their unitary groups at each time. Fixed symmetrized tensor powers preserve that convergence and the uniform bound of one extends it to the direct sum of all Fock sectors. Applying the Laplace integral for the resolvents of the resulting unitary groups proves strong resolvent convergence to
\[
 2b\,d\Gamma(S L_f|_{H_0}S).
\]
This agrees with the mixed density on its smooth finite-particle domain. Tensoring with the identity on the other marked degrees of freedom preserves the convergence. [Kuwae and Shioya, Theorem 2.4, and the spectral convergence equivalences in Theorem 2.1](https://doi.org/10.4310/CAG.2003.v11.n4.a1)

## Spectral commutation

On full \(H\), choose disjoint open neighborhoods \(U,V\) of the closed supports of \(f,g\). If \(a=\sqrt f\), both \(a\) and its weak derivative vanish almost everywhere off \(\operatorname{supp}f\). For the projection \(E_Uu=1_Uu\), this gives \(aE_Uu=au\) and \(a'E_Uu=a'u\). The distribution definition yields \(T_fE_Uu=T_fu\) and \(T_f(I-E_U)u=0\) for every \(u\) in the form domain. Thus the form reduces on \(L^2(U)\) and its orthogonal complement, with \(L_f=0\) on the complement. The corresponding result for \(g\) gives independent blocks on \(L^2(U)\) and \(L^2(V)\). The spectral projections commute, and the common kernel of constants allows restriction to \(H_0\). Conjugation by \(S\) and second quantization of the commuting unitary groups then give commuting spectral projections for the mixed densities.

A sharp Fourier cutoff can spoil the commutation. Take a nonzero smooth even \(f\ge0\) supported in \((-r,r)\) for \(r<\pi/8\), and put \(g(x)=f(x-\pi/4)\). Their supports are disjoint. The coefficient \(c=\widehat f(2)>0\) since \(\cos(2x)>0\) on the support. In the \(n=1,-1\) basis the compressed \(|D|M_f|D|\) has diagonal \(\widehat f(0)\) and real off-diagonal entries \(c\). The translated compression has upper entry \(-ic\) and lower entry \(ic\). Their commutator is \(\operatorname{diag}(2ic^2,-2ic^2)\). Thus already at \(N=1\) there are disjoint smearings with noncommuting cutoff spectral measures. The continuum result concerns the spatial supports after the chosen clock smearing and transverse average. Spacetime locality for the unprojected fields remains open.

## Exact error for a degenerate smearing

For \(f=1+\cos x\) and source \(e^{ix}\), only positive modes couple because the matrix entry through the constant mode vanishes. Write the \(n\)-th coefficient of the cutoff resolvent as \(u_n^{(N)}=(-1)^{n-1}v_n/n\), where \(1\le n\le N\). The tridiagonal equation is
\[
 (1+n^{-2})v_n-\tfrac12(v_{n-1}+v_{n+1})=\delta_{n1},\qquad
 v_0=v_{N+1}=0.
\]
The homogeneous solution \(h_n=n^2\) gives a telescoping flux \(h_n v_{n+1}-h_{n+1}v_n\), equal to \(-2\) in each row by the source at \(n=1\). Hence
\[
 u_n^{(N)}=2(-1)^{n-1}n\sum_{j=n}^{N}\frac{1}{j^2(j+1)^2}.
\]
The trigonometric polynomial \(u^{(N)}\) lies in the Friedrichs operator domain. The only residual for \((I+L_f)u^{(N)}=e^{ix}\) is in mode \(N+1\), with magnitude \(1/(N+1)\). Since \(L_f\ge0\), the resolvent at \(-1\) has norm at most one. This proves convergence to \(u=(I+L_f)^{-1}e^{ix}\) and identifies each coefficient by sending \(N\to\infty\) in the formula.

Set \(U_n=\sum_{j\ge n}1/(j^2(j+1)^2)\). Parseval gives
\[
 \|u-u^{(N)}\|^2
 =4 U_{N+1}^2\sum_{n=1}^{N}n^2+4\sum_{n>N}n^2 U_n^2.
\]
Integral comparison gives \(U_n\sim (3n^3)^{-1}\). Both terms are asymptotic to \(4/(27 N^3)\), so \(N^{3/2}\|u-u^{(N)}\|\to\sqrt{8/27}\). This sharp rate concerns the specified source and smearing.

## Replay

The standard-library replay tests the closed expression and exact residual against rational tridiagonal elimination. It also checks the coefficient of the two-mode cutoff commutator.

~~~sh
python3 -B ch39-mixed-wick-friedrichs.py
~~~
