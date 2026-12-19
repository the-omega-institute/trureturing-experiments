# Negative curved tensor noise in the repaired massive source

The repaired signed massive list has nonnegative scalar and tensor spectral cuts in flat space. On its smooth coupled anomaly-radiation branch the signed connected tensor noise takes a negative value on a real, compactly supported homogeneous time test. The result concerns the massive sector and the signed combination of connected out-state covariances with the same species weights as the source. The conformal massless sector has its own covariance. [Repaired list and flat cuts](../anomaly-stencil-midpoints/README.md#finite-construction-with-additional-stencils) · [Smooth coupled branch](https://github.com/the-omega-institute/trureturing-experiments/pull/3588)

## Lightest mass and homogeneous covariance

Use the finite retuning with the original three separated stencils of sufficiently small common width. The largest inverse quadrature node lies in \((1.413,1.414)\), so the smallest original threshold center is near \(0.708\), below the base threshold \(1\). The left threshold of that stencil consists of a pair of mass \(m\) and weights \(+1,-1\), with \(\Delta\xi=\xi_+-\xi_->0\) equal to the positive left stencil strength divided by \(24\). The extra grid of stencils in the retuning starts strictly above the original minimum. By taking its strengths sufficiently small in the finite-dimensional retune, the lowest threshold remains that isolated pair, with a positive mass gap to every remaining entry. [Translated stencil construction](../radiation-out-vacuum/README.md#translated-stencils-cancel-six-orders)

Let \(e\) be a nonzero real symmetric trace-free spatial polarization. At zero spatial momentum the pair-creation part of the unperturbed proper mixed stress \(e^j_i T^i_j\) is proportional to \(a^{-4}(e^{ij}k_i k_j)v_{\xi,k}^2\), with a choice of conjugation that leaves the norm unchanged for real tests. The homogeneous trace, curvature and improvement pieces drop out of the projection. In particular, after spatial integration the improvement Hessian is a total spatial derivative and the connection part is proportional to \(\delta^i_j\). Wick contraction in the out vacuum gives the zero-external-momentum connected variance density
\[
 \mathcal N[h]=K_e\sum_i c_i\int_0^\infty k^6
       \left|\int h(\eta)a(\eta)^{-4}v_{i,k}(\eta)^2\,d\eta\right|^2 dk ,
 \qquad K_e>0 .
\]
The \(k^6\) includes the radial measure and the squared trace-free vertex. The formula is the covariance per comoving volume of the homogeneous mode, or the zero-momentum value of the spatial Fourier-space covariance. Every species integral is finite for a smooth compact time test on the late open ray. The local scalar subtraction changes only the centered observable's expectation and leaves this connected covariance formula invariant. Flat nonnegative spectral cuts apply to the translation-invariant kernels on flat space. Here the curvature-dependent phases enter the exact out modes.

## Late chirp and isolation of the pair

Use conformal time \(\eta\). The fixed-coupling smooth branch has
\[
 a(\eta)=A\eta-\frac{\beta}{6A}\eta^{-3}+O(\eta^{-7}),\qquad
 \frac{a''}{a}=-\frac{2\beta}{A^2}\eta^{-6}+O(\eta^{-10}),\qquad A,\beta>0,
\]
with symbol bounds on the remainders. Set \(\mu=mA\), \(x=\log(\eta/T)\), and choose \(f\in C_c^\infty((0,\ell);\mathbb C)\) for a fixed finite \(\ell\). Define the real test
\[
 h_T(\eta)=(2ma)a^4\eta^{-1}\,2\operatorname{Re}[f(x)e^{i\mu\eta^2}] .
\]
We use \(\widehat f(\lambda)=\int f(x)e^{-i\lambda x}dx\). At the lightest mass set \(\lambda=k^2/\mu\) and denote the time integral in \(\mathcal N[h_T]\) by \(J_{\pm,T}(k)\). Normalize the phase of each out mode by matching the common large-\(\eta\) Weber leading phase, \(\mu\eta^2/2+(k^2/2\mu)\log(\sqrt\mu\eta)\). Then
\[
 e^{i\lambda\log(\sqrt\mu T)}J_{-,T}\longrightarrow \widehat f(\lambda),\qquad
 T^6e^{i\lambda\log(\sqrt\mu T)}(J_{+,T}-J_{-,T})
       \longrightarrow -2iD\,\widehat{wf}(\lambda),
 \qquad w(x)=e^{-6x},\quad D=\frac{\beta\Delta\xi}{mA^3}>0 ,
 \tag{1}
\]
in \(L^2(k^6dk)\). Every higher mass \(J_{i,T}\) tends to zero in that norm faster than any power of \(T^{-1}\).

For the estimates in (1), compare with the high-order adiabatic trials and exact out modes on the smooth branch. For \(k\le T^\delta\), \(\delta=1/10\), each trial at mass \(m\) has standing amplitude \(2ma |v|^2=1+O(T^{-2}(1+k^2))\) and squared phase \(\mu\eta^2+\lambda\log(\sqrt\mu\eta)+O(T^{-2}(1+k^4))\), uniformly for \(x\) in the given support. These estimates follow by expanding \((k^2+m^2 a^2)^{1/2}\) through \(k^2/(2\mu\eta)\) and integrating the subsequent terms from infinity after subtracting the common phase. For the two fields the leading difference of frequencies is
\[
 W_+-W_-=-\frac{6\beta\Delta\xi}{mA^3}\eta^{-7}
                  +O(\eta^{-9}(1+k^2)).
\]
It follows from the difference of curvature potentials divided by the sum of the frequencies. Higher adiabatic terms in this difference cost at least four further powers of \(\eta^{-1}\), and the relative amplitude difference is \(O(T^{-8}(1+k^2))\). Backward phase integration from infinity gives \(v_+^2/v_-^2=1-2iD\eta^{-6}+O(\eta^{-8}(1+k^2))\) for the trials. The comparison to exact modes can be made smaller than these errors by choosing high enough trial order. With \(d\eta/\eta=dx\), the resonant integrals for the two limits in (1) thus have errors \(O(T^{-2}(1+k^4))\) on \(k\le T^\delta\), also for the second expression after scaling. The weighted radial norm of those errors is \(O(T^{-2+(15/2)\delta})=o(1)\).

The same high-order comparison controls the complementary momentum range. The derivative with respect to \(x\) of the resonant phase for \(k\ge T^\delta\) has magnitude bounded below by \(c_{\ell}Tk^2/(T+k)\). Rationalizing the leading difference \(W-\mu\eta\) gives numerator \(k^2+O(T^{-2})\) and denominator comparable to \(T+k\). Higher \(x\)-derivatives of the phase are bounded by a constant times the same scale. For a higher mass, the fixed gap gives a lower bound \(c_{\ell}T(T+k)\) at all momenta, and the carrier with the opposite sign has the same bound at all masses. The normalized trial amplitude and its fixed finite \(x\)-derivatives are \(O(T/(T+k))\). Repeated integrations by parts against the compact envelope therefore make the higher-mass terms, the counter-rotating terms, and the resonant high-momentum tail smaller than any power of \(T^{-1}\) in \(L^2(k^6dk)\). For example on \(T^\delta\le k\le T\) the phase lower bound is at least \(c_{\ell}k^2\), and on \(k\ge T\) it is at least \(c_{\ell}Tk\). The relative squared-mode error from order \(2n\) trials has an absolute bound, after multiplying by \(2ma\), of \(C_{n,\ell}T(T+k)^{-1}[T(T+k)]^{-2n-1}\). Its weighted norm also decays as fast as needed by increasing \(n\). This proves (1) for the exact modes and controls the \(T^6\) magnification in the second limit.

Subtracting the two norms in the isolated pair and using \(k^6dk=(\mu^{7/2}/2)\lambda^{5/2}d\lambda\) now gives
\[
 \lim_{T\to\infty} T^6\mathcal N[h_T]
   = 4D K_e\,\frac{\mu^{7/2}}{2}\,\mathcal Q(f),\qquad
 \mathcal Q(f)=\operatorname{Im}\int_0^\infty
         \lambda^{5/2}\overline{\widehat f(\lambda)}\,\widehat{wf}(\lambda)\,d\lambda .
 \tag{2}
\]
Any common positive scaling of the species weights, such as the positive massive coupling in the Friedmann equation, scales this expression positively.

## Two windows give a negative value

Write \(B(f,g)=\int_0^\infty\lambda^{5/2}\overline{\widehat f}\,\widehat{wg}\,d\lambda\) and \(Q=(B-B^*)/(2i)\) for the Hermitian form of (2). Take a nonzero smooth nonnegative real bump \(g\) supported in \((0,1)\), and its translate \(g_d(x)=g(x-d)\). The second diagonal entry is \(Q(g_d,g_d)=e^{-6d}Q(g,g)\) by the Fourier translation rule. For \(d>1\) the off-diagonal kernel is a function on the disjoint supports. It follows by first inserting \(e^{-\varepsilon\lambda}\) and using the gamma integral before \(\varepsilon\downarrow0\):
\[
 Q(g,g_d)
   =\frac{\Gamma(7/2)e^{-7\pi i/4}}{2i}
     \iint g(x)g(y-d)\frac{w(y)-w(x)}{(y-x)^{7/2}}\,dx\,dy .
\]
In particular
\[
 d^{7/2}Q(g,g_d)\ \longrightarrow\
 -\frac{\Gamma(7/2)e^{-7\pi i/4}}{2i}
       \left(\int wg\right)\left(\int g\right)\ne0 .
\]
The \(2\times2\) determinant is \(e^{-6d}Q(g,g)^2-|Q(g,g_d)|^2<0\) for a sufficiently large fixed \(d\). Choose the complex coefficients of \(f\) in this two-bump space in the negative eigendirection, take \(\ell>d+1\), and keep \(\ell\) fixed. Equation (2) gives strictly negative signed massive noise on the real physical test \(h_T\) for all sufficiently late \(T\). The unequal decay rates of the translated diagonal and off-diagonal entries give the negative determinant. The same argument gives a positive direction.

Thus the connected signed massive tensor kernel itself cannot be the variance kernel of a positive state on Hermitian stress observables for this branch. The existence of a different positive matter realization with the same mean stress remains open.

## Compact spacetime tests

At fixed sufficiently late \(T\), multiply \(h_T(\eta)\) by a real spatial bump \(\chi_R(x)=R^{-3/2}\chi(x/R)\), with \(\|\chi\|_{L^2}=1\). Translation invariance in the spatial variables gives its variance by integrating the time-smeared momentum covariance against \(|\widehat\chi_R(p)|^2\) in the unitary Fourier convention. That covariance is continuous at \(p=0\) and polynomially bounded in \(p\). For \(p\) in any compact set and large internal momentum, both \(|k|\) and \(|p-k|\) are comparable. Repeated time integration by parts in the sum of their trial phases, using the smooth compact support and high-order trial bounds, gives an integrable majorant despite the polynomial vertices. At finite internal momentum mode dependence is continuous, including at zero because the masses are positive. For polynomial growth in external momentum split the internal integral at \(2|p|+C\). The inner region has polynomial volume and mode and vertex bounds on the fixed time support. In the outer region the same large-momentum estimate is uniform. At \(p=0\) this channel equals \(\mathcal N[h_T]\). The trace-free improvement vertex at nonzero \(p\) is proportional to \(e^{ij}p_i p_j\) and obeys the same bounds. Changing variables \(p\mapsto p/R\) and using Schwartz decay now shows that the compact spacetime variance tends to \(\mathcal N[h_T]<0\) as \(R\to\infty\).

## Replay

Run `python3 ch39-curved-signed-tt-noise.py`. It checks the limiting matrix with a separate Fourier quadrature for the diagonal and disjoint-support kernel quadrature for the off-diagonal, at two resolutions. The proof uses large fixed window separation to determine the sign without numerical quadrature.
