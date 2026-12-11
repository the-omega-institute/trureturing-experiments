# Sharp small-gap rate for the limiting radiation-window commutator

Fix \(z_0>R>0\) in the time coordinate \(z=4\sqrt{\sigma}\). Use smooth nonnegative unit-mass windows \(g,h\) with supports contained, respectively, in
\[
 [z_0-R,z_0-d/2],\qquad [z_0+d/2,z_0+R],\qquad 0<d<R .
\]
Here the displayed supports refer to the windows expressed in the \(z\) coordinate. Let \(S(d)\) be the supremum of the normalized ordered covariance \(|\operatorname{Im}K(g,h)|/\sqrt{K(g,g)K(h,h)}\) in this class. Then
\[
 \lim_{d\downarrow0}\log^2(2R/d)\,[1-S(d)]=\frac{\pi^4}{2}.
\]
The limit concerns the covariance of the limiting fluctuation observables for each fixed pair of windows.

## The compressed kernel

In distance coordinates \(x=z_0-z\), \(y=w-z_0\), the ordered covariance is proportional to the pairing of the profiles \(b_g,b_h\) with \(1/(x+y)\). The variance normalization uses their \(L^2\) norms and gives the ratio of this pairing to \(\pi\|b_g\|_2\|b_h\|_2\). The logarithmic unitary \(Uu(s)=e^{s/2}u(e^s)\) takes the pairing divided by \(\pi\) to compression of the convolution kernel \((2\pi\cosh(s/2))^{-1}\) to an interval of length \(L=\log(2R/d)\).

The Fourier multiplier of this normalized kernel is \(m(\xi)=1/\cosh(\pi\xi)\). For example, writing \(x=e^s\) converts the Fourier integral of the unnormalized kernel to \(\int_0^\infty x^{-1/2-i\xi}(1+x)^{-1}\,dx=\pi/\cosh(\pi\xi)\) by the beta integral. Translation of the log interval has no effect. If \(\lambda_L\) is the norm of the compression to \((0,L)\), positivity of the Fourier multiplier gives
\[
 L^2(1-\lambda_L)=
 \inf_{\|u\|_2=1,\ \mathrm{supp}\,u\subset[0,1]}
 \int_{\mathbb R} L^2[1-m(\xi/L)]\,|\widehat u(\xi)|^2\,d\xi .
 \tag{1}
\]
The transform in (1) is unitary, and \(u\) is extended by zero. This is a Rayleigh quotient after a further unitary dilation of the interval.

For a fixed \(u\in H_0^1(0,1)\) the integral converges to \((\pi^2/2)\int |u'|^2\). The multiplier tends pointwise to \((\pi^2/2)\xi^2\) and is bounded by \(C\xi^2\). The normalized first Dirichlet eigenfunction gives a limit superior at most \(\pi^4/2\).

For the lower bound take approximate minimizers of (1) along any \(L_j\to\infty\), with bounded integrals. The multiplier is bounded below by \(c\min(\xi^2,L_j^2)\), using its quadratic zero at the origin and its positive lower bound away from zero. Consequently for sufficiently large \(j\) the squared Fourier mass beyond \(M\) is at most \(C/M^2\) for each \(M>0\). The \(L^2\) functions are supported in a common compact interval. The Fourier-tail estimate gives uniform continuity under translation in \(L^2\), so the sequence has a strongly convergent subsequence by the \(L^2\) compactness criterion. The limit still has norm one and support in \([0,1]\). On each fixed Fourier interval the multipliers converge uniformly. Passing to the limit there and increasing the interval gives a finite \(H^1\) norm of the zero extension and a lower bound of \((\pi^2/2)\int|u'|^2\) for the limit inferior. A zero extension in \(H^1(\mathbb R)\) with this support belongs to \(H^1_0(0,1)\) on the unit interval. The Dirichlet Poincaré inequality gives the bound \(\pi^4/2\). Thus \(L^2(1-\lambda_L)\to\pi^4/2\), which bounds \(S(d)\) from above by \(\lambda_L\). [Carleman spectrum and Mellin transform](https://arxiv.org/abs/1210.5709)

## Realizing the same rate with nonnegative windows

Choose a fixed nonnegative \(u\in C_c^\infty(0,1)\) of unit \(L^2\) norm. Use only distances \(d/2<x<R/2\) for its profile. In logarithmic distance this is a copy of \(u\) rescaled by \(L'=\log(R/d)=L-\log2\). Explicitly set
\[
 v_d(x)=\frac{x^{-1/2}}{\sqrt{L'}}\,
          u\!\left(\frac{\log(x/(d/2))}{L'}\right) .
\]
Then \(\|v_d\|_2=1\). For each fixed \(u\), the support has maximal distance at most \((R/2)e^{-\eta L'}\) for some \(\eta>0\). Therefore \(c_d=\int v_d\,dx\) is exponentially small in \(L'\) by Cauchy–Schwarz. Let \(r\ge0\) be a fixed smooth unit-integral function supported inside \((R/2,R)\), and put
\[
 Q_d(x)=\int_0^x[v_d(y)-c_d r(y)]\,dy .
\]
The two terms integrate equally, and the first support precedes the second. Hence \(Q_d\) is nonnegative, is bounded by \(c_d\) and is supported inside \((d/2,R)\). Set \(q_g(z_0-x)=Q_d(x)\), \(q_h(z_0+y)=Q_d(y)\), and recover the windows from \(g(\sigma)=4\sigma^2q_g(4\sqrt{\sigma})\) and the corresponding formula for \(h\). Finally rescale each to unit mass. Before this rescaling the profile \(b=q'+q/z\) equals \(-v_d\) on the left and \(v_d\) on the right up to \(O(c_d)\) in \(L^2\). The derivative compensation contributes \(c_d r\), and \(q/z\) has the same bound since \(z\ge z_0-R>0\).

The bounded Carleman operator and the profile norms show that the normalized covariance differs from \(\langle v_d,Cv_d\rangle/\pi\) by \(O(c_d)=o(L^{-2})\). Rescaling the window masses has no effect on that covariance. For each fixed \(u\), the multiplier and dominated convergence in (1) give deficit coefficient \((\pi^2/2)\int|u'|^2\) using \(L'\), and \(L'/L\to1\). Nonnegative smooth compactly supported approximants of the positive first Dirichlet eigenfunction have derivative energies tending to \(\pi^2\) after normalization. Taking the bound for each approximant gives the matching limit superior for \(L^2[1-S(d)]\).

## Profiles of asymptotically optimal windows

Suppose a sequence of admissible pairs has \(L^2(1-{\cal C})\to\pi^4/2\). Reflect their \(b\) profiles into distance coordinates, apply \(U\), divide by their \(L^2\) norms, and dilate the common interval onto \((0,1)\). Denote the two unit profiles by \(u_L,v_L\), choosing the overall sign of \(v_L\) so that their compressed pairing is nonnegative. Write \(T_L\) for the normalized compression on this unit interval and \(\mathcal E_L(u)=L^2(1-\langle u,T_Lu\rangle)\) for unit \(u\). Positivity gives the identity
\[
 L^2(1-\langle u_L,T_Lv_L\rangle)
 =\tfrac12\mathcal E_L(u_L)+\tfrac12\mathcal E_L(v_L)
    +\tfrac{L^2}{2}\langle u_L-v_L,T_L(u_L-v_L)\rangle .
\]
Both energies are bounded below by \(L^2(1-\lambda_L)\). Thus both converge to \(\pi^4/2\). The compactness and lower bound in (1) then force every strong subsequential limit of each profile to be a normalized first Dirichlet eigenfunction, with either sign. The difference satisfies
\[
 \|u_L-v_L\|_2^2
 \le 2(1-\langle u_L,T_Lu_L\rangle)
       +2(1-\langle v_L,T_Lv_L\rangle)
       +\langle u_L-v_L,T_L(u_L-v_L)\rangle
 =O(L^{-2}),
\]
using \(0\le T_L\le I\). After a common sign choice, both profiles therefore converge in \(L^2(0,1)\) to \(\sqrt2\sin(\pi s)\). The physical windows themselves are nonnegative. These signs describe their differentiated profiles.

## Replay

The companion verifies the pinned separated-window calculation and evaluates the deficit for the first Dirichlet profile at seven logarithmic widths. [Separated-window commutator](https://github.com/the-omega-institute/trureturing-experiments/blob/e8d0cba6b61bde57990ddfc763b86f98254c4ee8/experiments/quantum-geometry/radiation-separated-window-commutator/README.md)

~~~sh
python3 -B ch39-radiation-window-gap-rate.py
~~~
