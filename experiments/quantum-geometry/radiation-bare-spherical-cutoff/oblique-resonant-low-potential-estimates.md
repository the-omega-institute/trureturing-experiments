# Uniform matching and signed shell estimates at resonance

These estimates supply the common-affine derivative and matching used in the [low-longitudinal potential result](oblique-resonant-low-potential.md). The earlier [separated band](oblique-signed-oscillator-band.md) and [single-boundary strip](oblique-single-boundary-strip.md) use the same fixture.

## Differentiated signed radiation bands in the instantaneous model

Use \(h=|n_1|\), \(z=(m,k)=(n_2,n_3)\), \(t=h/R\), \(w=|z|^2/R^2\) and the signed lattice \(h>0,\ h^2+|z|^2\le R^2\). The preparation is at \(x=1\) with \(S=v_*=a_*=\hbar=P_\perp=1,\ \kappa=1/2,\ A=3,\ \mu=0\) and ray transverse momentum \((1,0)\). Take \(\ell=p/R,\ p,\zeta\in[1,2]\), \(L=(1-3\ell/2)^{-1}\), \(r=1-\ell/2\), \(y=(L^2+3x^{2/3})^{1/2}\), \(f=((y+L)/(2L))^{1-3\ell/2}\), \(c=1/f(1)\), and \(\lambda=c^2/L\). Use \(x_c=(\ell/(R\lambda))^{1/\ell}\), ray longitudinal momentum \(\beta(x_c)\) with \(\beta(x)=x^{1-3\ell/2}/(c^3 f^3)\), and the exact inverse slice \(\xi(x_R)/\xi(x_c)=\zeta\). Thus \(b_R=\lambda R x_R^\ell/\ell\). The derivative fixes \(R,\zeta,n\) and differentiates \(x_R\). Define
\[
 D_j(B)=R^{-3}\sum_{n\in B}[e_j(n)-\mathcal F_j(b_Rh/R)],\qquad
 \mathcal F_L=F,\quad \mathcal F_V=F_L .
\]
Here \(e_L=(\pi/\ell)(|u'|^2+q_L|u|^2)\), \(e_V=(\pi/\ell)(q_L-q_T/2)|u|^2\), \(dT/d\log x=L/y\), \(q_L=h^2 Q\), \(q_T=|z|^2\chi_\perp\), \(Q=\lambda^2 x^{2\ell}f^4\), and \(\chi_\perp=x^{2r}f^{-2}/(Lc)^2\).

### Exact union and charge dependence

Let \(I_R=[\lceil R/4\rceil,\lfloor R/3\rfloor]\cap\mathbb Z\), \(N_R=[0,\lfloor R/512\rfloor]\cap\mathbb Z\), and \(G_R=[\lceil R/256\rceil,\lfloor R/128\rfloor]\cap\mathbb Z\). The R149 separated band is \(I_R\times G_R^2\) in \((h,|m|,|k|)\). The two maximal R150 strips are \(I_R\times N_R\times G_R\) and its transverse exchange. The R151 corner is \(I_R\times N_R^2\). Their disjoint union is \(I_R\times(N_R\cup G_R)^2\) with both longitudinal signs and all allowed transverse signs. A transverse zero has multiplicity one and a nonzero magnitude has multiplicity two. Every point of the union satisfies the strict spherical inequality since \(1/9+2/128^2<1\).

For any charge-independent high cutoff \(H_R\ge1\), intersect this union and its complement with \(h\ge H_R\). In the sphere the complement consists exactly of all allowed transverse modes on \(h\notin I_R\), and of the rows \(h\in I_R\) for which either transverse magnitude lies in \([\lfloor R/512\rfloor+1,\lceil R/256\rceil-1]\) or in \([\lfloor R/128\rfloor+1,\infty)\). For each row the remaining constraint is \(m^2+k^2\le\lfloor R^2\rfloor-h^2\). Replacing this constraint by the strict sphere uses \(\lceil R^2\rceil-1-h^2\) on the right. This geometry includes true interior misses at fixed positive ratios. For example \(R=4096\) gives misses \((1024,9,0)\), \((1024,33,0)\), and \((2048,0,0)\). The stored count uses the actual inclusive sphere and real radii.

The matched reflected factor is \(2\operatorname{Re}(Q_j^{\rm ref}e^{i\theta})\) with \(Q_j^{\rm ref}=A\overline B C_j\) and \(\theta=2[-\arg G_-(h\eta_\ell(R^{-24}))+\Phi(0)]\). Its differentiated amplitude is \(a_j=(Q_j^{\rm ref})_p+i\theta_p Q_j^{\rm ref}\). Changing to \(-\theta\) conjugates both \(Q_j^{\rm ref}\) and \(a_j\). Adding any differentiable phase offset \(\gamma\) requires multiplying both amplitudes by \(e^{-i\gamma}\), as is seen by differentiating. The exact charge phase is \(\Lambda_R=2\eta_\ell(1)\) with \(\Lambda'_R=-2(4/9)R/p^2+O(R^{-1})\). Transverse reflection and exchange preserve \(w\), and \(n_1\mapsto -n_1\) preserves \(h\). These symmetries add equal physical contributions and preserve the union. The carrier is \(e^{ih\Lambda_R}\) for both signs of \(n_1\). At the axis the transverse stationary endpoint supplies \(+i\), which cancels the Hankel factor \(e^{-i\pi/2}\). Writing the opposite phase convention leaves that product invariant.

The separated derivative is \(O(\log(2+R)/R)\). Each one-near strip of width \(W\) is \(O(\min(W+1,\sqrt R)/R)\). The corner bound is \(O(\min(W_2+1,\sqrt R)\min(W_3+1,\sqrt R)/R)\). On the full union the derivative is \(T_j^{[1/4,1/3]}+O(R^{-1/2})\), with \(T_j^I\) defined below. Thus the union has the same pointwise detuning bound as its corner, \(O(M_R(d_R)+R^{-1/2})\) for \(d_R=\operatorname{dist}(\Lambda_R,2\pi\mathbb Z)\) and \(M_R(d)=\min(1,1/(Rd))\), extended to \(1\) at zero. The corner primitive from R152[9] gives the union gap estimate \(O(\min(\Delta p,R^{-2})+\Delta p\,R^{-1/2})\) for profile-subtracted sums. A complete resonance cell retains the \(O(R^{-5/2})\) corner bound and also accrues the separated and strip errors \(O(\Delta p\,R^{-1/2})\). Exact carrier detuning \(1/R\) corresponds to charge offsets of order \(R^{-2}\), and the threshold replay was verified at \(R=4096\). The corner potential derivative and its \(R^{-3}\) divided difference are order one along the certified detuning sequences.

### Extension to the circular rows for fixed \(h/R\ge a>0\)

For any fixed interval \(I=[a,b]\subset(0,1]\), write \(\mathcal S_R(I)=\{n:\ h/R\in I,\ h^2+|z|^2\le R^2\}\), including both signs of \(n_1\). Then uniformly in \(p,\zeta\) and for both observables,
\[
 \partial_pD_j(\mathcal S_R(I))=T_j^I(R,p)+O_a(R^{-1/3}),\qquad
 T_j^I=\frac{4\pi\lambda_0}{3p^2 b_\perp}\operatorname{Re}
       \left\{\frac1R\sum_{h/R\in I}\frac hR C_j^0(h/R)e^{ih\Lambda_R(p)}\right\}.
\]
The sum in \(T_j^I\) uses positive integers. Here \(\lambda_0=4/9\), \(b_\perp=\left.\int_0^1 (L/y)\chi_\perp/(\lambda x^\ell f^2)\,dx/x\right|_{\ell=0}=15-36\log(3/2)>0\), \(H=H_0^{(2)}\), \(C_V^0(t)=(\pi^2/4)t^2 H(t)^2\), and \(C_L^0(t)=(\pi^2/4)t^2[H'(t)^2+H(t)^2]\). The same expansion holds for open longitudinal ends and for the strict sphere.

The R150/R151 matching argument extends to \(a\le t\le 1\) and \(0\le w\le2\). Before the phase increment estimates, the bounds use \(h\asymp R\), \(|z|\lesssim R\), \(\omega\ge h\lambda x^\ell f^2\), and \(b_Rh/R\) in a compact positive interval. These conditions hold here with constants depending on \(a\), also on a fixed enlargement. In the inner interval \(x\le R^{-24}\) the conformal residual divided by \(h^2\) is \(O_a(x^{2-3\ell}+R^{-2}x^{2/3-2\ell})\). On the optical interval \(-24\log R\le s=\log x\le0\), \(\omega=R x^\ell\sqrt{t^2\lambda^2f^4+w x^{-2\ell}\chi_\perp}\) and \(x^\ell\) has a uniform positive lower bound. Scaled \(t,w\) derivatives of the normalized frequency and its \(s\)-derivatives are bounded at every fixed order. Differentiating once in \(p\) at fixed \(s\) costs \(O(\log R/R)\) in those bounds. The optical residual, Hankel matching error and moving inverse-slice bounds therefore retain their powers from R151[7]. In particular
\[
 \partial_p(e_j-\mathcal F_j)=2\operatorname{Re}(a_j e^{i\theta})+O_a(\log(2+R)/R),\qquad
 \theta=\theta_0+R\Psi_R(t,w).
\]
The amplitude \(u_j=a_j/R\) and its required \(t,w\) derivatives are bounded. For the amplitude's \(t\)-derivative, the matching contribution to \(\theta_p/R^2\) is \(-2\lambda_0 t/p^2+O_a(R^{-2}\log^2 R)\) with the same error after a \(t\)-derivative. This follows from the large-positive-argument Hankel symbol estimates at \(h\eta_\ell(R^{-24})\asymp_a R^2\), the linear dependence of this argument on \(h\), and the differentiated optical integral. The preparation factors and slice forms have bounded scaled derivatives in \(t,w\), with \(Q_j^{\rm ref}=O_a(1/R)\) and \((Q_j^{\rm ref})_p=O_a(1/R^2)\) including these derivatives. The pure profile error on the moving slice is smaller than these bounds. Restricting \(\partial_w\int 2\omega (L/y)ds/R\) to \(x\in[1/2,1]\) gives \(\partial_w\Psi_R\ge c_a>0\). The upper and higher derivative bounds follow by integration using a factor \(x^{2r-\ell}\) for each expression with at least one transverse derivative. The optical correction to \(\partial_w\Psi_R\) and its fixed scaled derivatives is \(O_a(R^{-2}\log R)\).

The exact doubled optical phase has a uniform gap to nonzero transverse Poisson frequencies on this full domain. Indeed the gradient in the unscaled transverse variables of the principal optical phase has Euclidean norm at most
\[
 2\int_{-\infty}^0 (L/y)\sqrt{\chi_\perp}\,ds
 \le 3\int_{-\infty}^0 e^{rs}\,ds=3/r\le72/23<\pi.
\]
Here \(y,f\ge1,\ c\ge2/3,\ r\ge23/24\) for \(\ell\le1/12\). The optical correction has transverse gradient \(O_a(R^{-2}\log R)\), and the Hankel match is independent of \(z\). Within each row the only stationary point is the transverse origin.

#### Poisson summation with the sharp disk

For each fixed row set \(\rho=\sqrt{R^2-h^2}\) and \(F_h(z)=\mathbf1_{|z|\le\rho}u_j(t,|z|^2/R^2)e^{i\theta(h,z)}\). The Fourier convention is \(\widehat F_h(l)=\int_{\mathbb R^2} F_h(z)e^{-2\pi i l\cdot z}\,dz\). For \(l\in\mathbb Z^2\setminus\{0\}\),
\[
 |\widehat F_h(l)|\ \le\ C_a\big(R^{1/2}|l|^{-3/2}+|l|^{-2}\big).
\]
To obtain this estimate, scale \(z=Rv\). The scaled phase \(\phi=\Psi_R(t,|v|^2)-2\pi l\cdot v\) has gradient bounded below by \(c|l|\). The integration-by-parts vector field \(\nabla\phi/|\nabla\phi|^2\) and its fixed derivatives are \(O_a(|l|^{-1})\). Integrate once over the disk. In the first boundary term, \(\Psi_R\) is constant around the circle. The remaining angular exponential is a plane wave on the circle with parameter \(2\pi\rho |l|\). Against a \(C^1\) angular amplitude its integral is bounded by the \(C^1\) norm times \(C\min(1,(\rho|l|)^{-1/2})\). This follows by cutting out two arcs of width \((\rho|l|)^{-1/2}\) at the stationary angles and integrating by parts on the remaining arcs. Including the boundary length and the scaling factor gives \(C_a\sqrt{\rho}|l|^{-3/2}\). Integrate the remaining interior term once more. Its boundary and interior integrals are \(O_a(|l|^{-2})\) after rescaling, since the area and circumference of the scaled disk are bounded. These estimates hold as \(\rho\) tends to zero.

Set \(s_0=R^{-1/3}\). Use a smooth compactly supported radial mollifier of mass one, and combine it with its dilation by two in proportions \(4/3,-1/3\) to obtain a kernel with all moments of degrees one through three zero. Scale the kernel to \(s_0\). Off the disk boundary layer of thickness \(O(s_0)\), the difference between \(F_h\) and its convolution is \(O_a(s_0^4)\) inside the disk and zero outside the expanded disk. The fourth derivatives in the unscaled coordinates are bounded, by the frequency and amplitude estimates. The boundary layer has \(O(Rs_0+R^{2/3})\) lattice points uniformly in \(\rho\le R\). To see this, sandwich the disk count between positive mollifications of disk indicators with radii \(\rho\pm 2s_0\). For a disk indicator the divergence theorem gives the Fourier bound \(C\sqrt{\rho}|l|^{-3/2}\) from the same angular estimate. Rapid decay of the mollifier transform gives a nonzero-frequency sum \(O(R^{1/2}s_0^{-1/2})=O(R^{2/3})\). The areas change by \(O(Rs_0+s_0^2)\). The same sandwich bounds strict disks, and disks of radius \(O(s_0)\) have \(O(1)\) points.

Poisson summation of the convolution retains the zero Fourier coefficient. The nonzero frequencies sum to \(O_a(R^{1/2}s_0^{-1/2}+\log(2+s_0^{-1}))=O_a(R^{2/3})\), using the displayed bound and rapid transform decay. Replacing the convolved values by the sharp values costs \(O_a(R^2s_0^4+Rs_0+R^{2/3})=O_a(R^{2/3})\). This gives a row error of \(O_a(R^{2/3})\) for the normalized amplitude \(u_j\). Its contribution to the final derivative after restoring the factor \(R\), summing \(O(R)\) rows and dividing by \(R^3\) is \(O_a(R^{-1/3})\).

#### Axis and circular boundary

The zero coefficient is the radial integral \(\pi R^2 e^{i\theta_0}\int_0^{1-t^2}u_j(t,w)e^{iR\Psi_R(t,w)}\,dw\). Two integrations by parts using \(\partial_w\Psi_R\ge c_a\) give
\[
 i\pi R\left[
 \frac{u_j(t,0)}{\partial_w\Psi_R(t,0)}e^{i\theta_0}
 -
 \frac{u_j(t,1-t^2)}{\partial_w\Psi_R(t,1-t^2)}e^{i\theta(h,\rho,0)}
 \right]+O_a(1).
\]
At \(\rho=0\) the two endpoints coincide. At the axis the R151 computations give \(\partial_w\Psi_R(t,0)=b_\perp/t+O_a(R^{-1})\), \(\theta_0=h\Lambda_R-\pi/2+O_a(R^{-1}\log R)\), and \(u_j(t,0)=(\lambda_0/(3p^2)) C_j^0(t)+O_a(R^{-1})\). These use \(B=-i/(6h)+O_a(R^{-2})\), \(A=1+O_a(R^{-1})\) and the slice forms at \(b_R=1+O(R^{-1})\). After including \(2\operatorname{Re}\) and the two longitudinal signs this gives \(T_j^I\).

For the boundary exponent use
\[
 \theta_B^g(h)=h\Lambda_R-\pi/2+
 2\int_{-\infty}^0\frac L y
 \left(\sqrt{h^2 Q+(R^2-h^2)\chi_\perp}-h\sqrt Q\right)\,ds .
\]
Its difference from the exact boundary phase is \(O_a(\log R/R)\) by the Hankel expansion, the optical correction and the integrable tail below \(R^{-24}\). Apply this replacement after the radial integration, where the normalized contribution is an average of uniformly bounded weights. Since \(\chi_\perp/Q=\beta(x)^2\), \(\beta(1)=1\), and \(d\log\beta/ds=(1-3\ell/2)L/y>0\), one has \(Q>\chi_\perp\) on \(0<x<1\). Differentiating twice in real \(h\) yields
\[
 (\theta_B^g)''(h)=\frac2R\int_{-\infty}^0\frac L y\,
 \frac{\chi_\perp(Q-\chi_\perp)}
 {[t^2Q+(1-t^2)\chi_\perp]^{3/2}}\,ds .
\]
The integral is positive with uniform lower bound on \(x\in[1/4,1/2]\) and upper bound \(C_a\int_{-\infty}^0e^{(2r-\ell)s}ds\). The second derivative is therefore comparable to \(1/R\) throughout \(aR\le h\le R\). For consecutive integer \(h\), the forward increments of \(\theta_B^g\) increase with step comparable to \(1/R\), and span \(O_a(1)\) in total. There are only \(O_a(1)\) intervals where an increment approaches \(2\pi\mathbb Z\) within \(R^{-1/2}\). Each such interval has \(O_a(\sqrt R)\) integers. On each remaining interval, the Abel reciprocal \((e^{iu}-1)^{-1}=-1/2-(i/2)\cot(u/2)\) for the forward increment \(u\) has size and total variation \(O(\sqrt R)\) because \(u\) is monotone within a period. Counting the near intervals and summing by parts on the others gives \(O_a(\sqrt R)\) for every consecutive partial sum in \(h\). An endpoint whose forward step lies outside the row interval costs one term. The ratio \(u_j(t,1-t^2)/\partial_w\Psi_R(t,1-t^2)\) has bounded sup norm and \(t\)-derivative. Discrete Abel summation gives \(O_a(R^{-1/2})\) for its normalized sum. The error in the boundary phase replacement is \(O_a(\log R/R)\). These and the row errors prove the claimed expansion. The R151 corner is thus the only leading contribution to the entire slab \([1/4,1/3]\), and the exact in-slab complement of the original union has signed derivative \(O(R^{-1/3})\).

### Remaining estimate and resonance

For any fixed \(a>0\), the full high sector \(h\ge aR\) is covered by the expansion with \(I=[a,1]\). Abel summation gives \(|T_j^I|\le C_a M_R(d_R)\), so the derivative is \(O_a(R^{-1/5})\) wherever \(d_R\ge R^{-4/5}\). For a nondegenerate fixed interval there is a genuine potential resonance. At exact \(\Lambda_R=2\pi N+\alpha/R\) the limiting real factor is \(\operatorname{Re}\int_I t C_V^0(t)e^{i\alpha t}dt\). This function of real \(\alpha\) is nonzero for some \(|\alpha|<1\). Otherwise its real-analytic continuation along the real line would vanish identically. That would set all Fourier moments to zero for the function equal to \(t C_V^0(t)\) on \(I\) and its conjugate reflection on \(-I\). Polynomial density on \([-1,1]\) then forces this function to vanish almost everywhere, which contradicts \(J_0(t)\ge1-t^2/4>0\) on \(I\). Choosing \(N\) nearest \(\Lambda_R(3/2)/(2\pi)\) makes the resonant charge approach \(3/2\). The \(R^{-3}\) charge advance changes \(h\Lambda_R\) by \(O(R^{-1})\) uniformly, so the order-one derivative persists in the same divided difference. For \(I=[1/4,1/3]\) the R152[7] replay supplies nonzero signs at both \(\alpha=\pm1\) explicitly.

Take any fixed \(0<a<1/4\). For a charge-independent high cutoff \(1\le H_R\le aR\), the only remaining geometry for the high-sector derivative is
\[
 \mathcal A_R(H_R,a)=\{n\in\mathbb Z^3:\ \lceil H_R\rceil\le h\le\lceil aR\rceil-1,\quad m^2+k^2\le\lfloor R^2\rfloor-h^2\}.
\]
Use \(\lceil R^2\rceil-1\) for the strict sphere. The minimal missing high-sector estimate is
\[
 \sup_{(p,\zeta)\in[1,2]^2}\max_{j=L,V}
 \big|T_j^{[a,1]}(R,p)+\partial_pD_j(\mathcal A_R(H_R,a))\big|=o(1),
\]
or \(O(R^{-1/5})\) for the R148 rate. This is equivalent at those rates to the uniform signed high-sector derivative bound, because the established remainder is \(O_a(R^{-1/3})\). Any unresolved sequence after taking all fixed \(a>0\) has \(h/R\to0\). The fixed-\(a\) constants give no estimate uniform as \(a\downarrow0\). In the resonant windows the remaining modes would have to supply the opposite signed potential term. A sector consisting solely of fixed positive \(h/R\) has the obstruction above. To obtain an all-positive-\(h\) Lipschitz estimate use \(H_R=1\) in the displayed condition. For a splitting argument with \(H_R>1\), the rows \(1\le h<H_R\) have the R149 endpoint control \(O((1+\log^2(2+H_R))/R)\), which alone does not furnish a factor \(\Delta p\) at every shrinking gap. The plane \(h=0\) has its separate input. The pure Hankel profile derivative may be restored at cost \(O(1/R)\), since \(b_{R,p}=O(1/R)\) and \(z\mathcal F_j'(z)\) is bounded in its argument range.

The finite replays certify native provenance, the signed geometry and the retained arithmetic fixtures. The sharp circular-row estimate above follows from the analytic matching bounds, Poisson summation and the longitudinal second derivative estimate.


## Common-label derivative on the lower longitudinal slice

Use the R153 fixed instantaneous preparation at \(x=1\). The constants are \(S=v_*=a_*=\hbar=P_\perp=1\), \(\kappa=1/2\), \(A=3\), \(\mu=0\), and the transverse ray momentum is \((1,0)\). Set \(\ell=p/R\), \(\nu=1-3\ell/2\), \(L=1/\nu\), \(r=1-\ell/2\), \(y=(L^2+3x^{2/3})^{1/2}\), \(f=((y+L)/(2L))^\nu\), \(c=1/f(1)\), and \(\lambda=c^2/L\). Put \(x_c=(\ell/(R\lambda))^{1/\ell}\), choose ray longitudinal momentum \(\beta(x_c)\) with \(\beta(x)=x^\nu/(c^3 f^3)\), and use the exact normalized slice \(\xi_\ell(x_R)/\xi_\ell(x_c)=\zeta\). All derivatives below fix \(R,\zeta,n\). In particular \(x_{R,p}=-\partial_p(\xi_\ell/\xi_\ell(x_c))|_{x=x_R}/\partial_x(\xi_\ell/\xi_\ell(x_c))|_{x=x_R}\), with the partial \(p\)-derivative including the prescribed ray momentum. Put \(b_R=\lambda R x_R^\ell/\ell\).

Write \(h=|n_1|>0\), \(z=(n_2,n_3)\), \(t=h/R\), \(w=|z|^2/R^2\), and \(s=\log x\). The oscillator is \(u''+\omega^2u=0\) with \(dT/ds=L/y\), primes in \(T\), \(\omega^2=q_L+q_T=h^2Q+|z|^2\chi\), \(Q=\lambda^2 x^{2\ell} f^4\), \(\chi=\chi_\perp=x^{2r} f^{-2}/(Lc)^2\), and instantaneous state \((1,-i\omega_*)/\sqrt{2\omega_*}\) at preparation. Set \(e_L=\pi(|u'|^2+q_L|u|^2)/\ell\), \(e_V=\pi(q_L-q_T/2)|u|^2/\ell\), and \(D_j(B)=R^{-3}\sum_B(e_j-\mathcal F_j(b_Rt))\) with \(\mathcal F_L=F,\mathcal F_V=F_L\) as in R153. Both longitudinal signs are included and transverse zeros are counted once. Let \(B_R(J)\) contain all rows \(h\in J\) in the inclusive sphere. The strict sphere is also allowed throughout.

Define
\[
 \begin{split}
 \Lambda_R(p)&=2\eta_\ell(1),\qquad d_R(p)=\operatorname{dist}(\Lambda_R(p),2\pi\mathbb Z),\\
 C_V^0(t)&=(\pi^2/4)t^2 H_0^{(2)}(t)^2,\\
 C_L^0(t)&=(\pi^2/4)t^2[H_0^{(2)\prime}(t)^2+H_0^{(2)}(t)^2],\\
 T_j(J;R,p)&=\frac{4\pi\lambda_0}{3p^2 b_\perp}
  \operatorname{Re}\left[\frac1R\sum_{h\in J} tC_j^0(t)e^{ih\Lambda_R(p)}\right],
 \end{split}
\]
where \(\eta_\ell(x)=\int_{-\infty}^{\log x}\sqrt Q L/y\,ds\), \(\lambda_0=4/9\), and \(b_\perp=15-36\log(3/2)>0\). The prime on the Hankel function denotes its argument derivative. Sums in \(T_j\) use positive integers. Let \(q=\log(2+R)\) and \(H_\star=\lceil R^{1/4}\rceil\), the integer row cutoff.

For sufficiently large real \(R\), uniformly in \(p,\zeta\in[1,2]\), in consecutive integer row sets \(J\subset[1,\lfloor R\rfloor]\), and in the choice of sphere,
\[
 \partial_pD_j(B_R(J))=T_j(J;R,p)+O(R^{-1/5}).
 \tag{1}
\]
For \(L\) the range in (1) is \(J\subset[H_\star,\lfloor R\rfloor]\). For \(V\) it is all \(J\subset[1,\lfloor R\rfloor]\). On the common range \(J\subset[H,\lfloor R\rfloor]\), \(H\ge H_\star\) integer, the error is \(O(R^{-1/3}+q^3/H+q^2/\sqrt R)\). An empty row set is allowed.

For any fixed \(0<a<1/4\) and any charge-independent \(1\le K_R\le aR\), the exact R153 complementary set is \(J=[\lceil K_R\rceil,\lceil aR\rceil-1]\cap\mathbb Z\), with \(m^2+k^2\le\lfloor R^2\rfloor-h^2\) or \(m^2+k^2\le\lceil R^2\rceil-1-h^2\) for strict interior. Equation (1) applies as written for \(V\) on this entire set and for \(L\) after imposing \(h\ge H_\star\). Adding the R153 fixed-fraction term \(T_j([\lceil aR\rceil,\lfloor R\rfloor];R,p)\) joins the two axis sums with the same sign. This matches the R153 missing signed combination precisely for \(V\), and for \(L\) when \(\lceil K_R\rceil\ge H_\star\). The \(L\) derivative on the rows \(1\le h<H_\star\) remains open.

### Exact slice and uniform matching

The change \(x=x_c v\) in the normalized affine integrals gives density
\[
 \frac{v^{1-\ell}(L/y(x_cv))f(x_cv)^{-2}}
 {\sqrt{1+v^{2\nu}[f(x_c)/f(x_cv)]^6}}.
\]
Its integral to \(v=x_R/x_c\), divided by the integral to 1, is \(\zeta\). The inverse ratio \(x_R/x_c\) lies in a fixed positive compact interval, because the densities converge uniformly in integral on each fixed compact interval and the limiting integral grows without bound. Differentiating the density is bounded by \(C R^{-1}(1+|\log v|)v^{11/12}\) on \(0<v\le1\) and \(C/R\) on the rest of that compact interval. The terms from \(x_c\) have a factor \(x_c^{2/3}\) times \(O(R\log R)\). The upper-limit density stays positive. Hence \((x_R/x_c)_p=O(1/R)\), \((\log x_R)_p=O(Rq)\), \(x_R\le\exp(-c_0 R\log R)\), \(b_R=1+O(1/R)\) and \(b_{R,p}=O(1/R)\).

Use the current-one exact solution \(v_-\) initialized at \(x_R\) by the longitudinal Hankel column \(G_-(Z)=(\sqrt\pi/2)\sqrt Z H_0^{(2)}(Z)\) and its \(Z\) derivative, in variables \(W=\sqrt{h\sqrt Q}\,u\), \(Z=h\eta_\ell(x)\). At the slice \(Z_R=b_Rt E_g(x_R)\), where \(E_g=1+O(\ell x_R^{2/3})\) is defined by \(\eta_\ell=\lambda x^\ell E_g/\ell\). At fixed \(R,\zeta,h\), \(Z_{R,p}=O(t/R)\). Let \(D_j^-=e_j(v_-)\) and let \(C_j\) be the same quadratic expression with the factors unconjugated. With \(\rho=f(x_R)^2/E_g(x_R)\), \(m_a=(\log(c x^{\ell/2}f))'\), and \(\mathcal H=H_0^{(2)}(Z_R)\), the exact slice state satisfies
\[
 v_-=\frac{\sqrt{\pi}}{2\sqrt{\ell\rho}}\mathcal H,\qquad
 \frac{v_-'}{\sqrt\ell}=\frac{\sqrt\pi}{2\sqrt\rho}
   [\rho Z_R\mathcal H'+(\rho/2-m_a/\ell)\mathcal H],
 \qquad q_L=(\ell\rho Z_R)^2.
\]
The terms \(\rho-1,\rho/2-m_a/\ell,q_T/\ell^2\) and \(Z_R-b_Rt\) with their \(p\)-derivatives are smaller than every prescribed inverse power of \(R\), uniformly for \(1\le h\le R\). This follows from the exponential bound on \(x_R\) and the explicit geometry, including for transverse modes of size \(O(R)\). The small positive argument formulas give \(|\mathcal H|\le C(1+|\log Z_R|)\), \(|\mathcal H'|\le C/Z_R\), and their differentiated versions from the Bessel equation or series. Thus \(D_j^-=\mathcal F_j(b_Rt)+O(R^{-N})\) in \(C^1_p\) for arbitrary \(N\), \(C_j=C_j^0(b_Rt)+O(R^{-N})\), and \(D_j^-,C_j\) have bounded magnitude with \(p\)-derivatives \(O(1/R)\) and \(t\)-derivatives \(O(1/t)\). For \(V\) the magnitudes and the \(p\)-derivatives are bounded by
\[
  C t^2(1+|\log t|)^2+O(R^{-N}).
  \tag{2}
\]
These statements allow fixed transverse derivatives of the superpolynomial errors. The formula extends to real \(h,t,w\) in the differentiation domains used below.

Take \(s_m=-24\log R\). The conformal oscillator for \(W\) has residual, relative to \(1+1/(4Z^2)\), of size
\[
 C\big[(R/h)^2 x^{2-3\ell}+h^{-2}x^{2/3-2\ell}\big]\qquad(x\le e^{s_m}).
\]
This follows from \(q_T/q_L=(|z|/h)^2\beta(x)^2\) and the \(x^{2/3}\) vanishing of the geometric residual after the \(1/(4\eta_\ell^2)\) term is subtracted. Since \(Z_s\le C h x^\ell\), the integral in the Hankel coefficient equation is bounded by \(C[(R^2/h)e^{(2-2\ell)s_m}+h^{-1}e^{(2/3-\ell)s_m}]=O(R^{-15})\) even at \(h=1\). The coefficient matrix is made of products of \(G_\pm\) by the constant Wronskian. Those products are bounded at \(Z>0\), and their \(Z\)-derivatives are \(O(q^2)\) on \(Z\ge c/R\). Fixed-\(s\) differentiation of the geometry adds a factor \(C(1+|s|)/R\) and \(|Z_p|\le ChR\). The weighted integrals with \(|s|\) cost \(O(q)\). The moving lower limit adds a superpolynomial error. The Hankel coefficient transfer therefore differs from identity by \(O(R^{-15})\) with \(p\)-derivative \(O(R^{-12})\), allowing multiplication by the extracted unit Hankel phase and its derivative.

On \([s_m,0]\), \(x^\ell\) is bounded below and \(\omega\ge c h\). In optical time \(d\tau_o/ds=\omega L/y\), the optical state \(U=\sqrt\omega\,u\) has equation \(U_{\tau_o\tau_o}+(1+V_o)U=0\), where \(V_o=3(\omega')^2/(4\omega^4)-\omega''/(2\omega^3)\). The log derivatives of \(\omega\) in \(s\) are bounded to each fixed order. Each fixed-\(s\) \(p\)-derivative in these estimates costs \(Cq/R\). The same estimates with \(w\)-derivatives of order \(k\) cost \((t^2+w)^{-k}\), and one \(t\)-derivative costs \(1/t\). Indeed \(\omega^2/R^2=t^2Q+w\chi\), \(\chi/Q=\beta^2\le1\), \(\chi/(t^2Q+w\chi)\le1/(t^2+w)\), and \(tQ/(t^2Q+w\chi)\le1/t\). All fixed \(s\)-derivatives of the logarithms of \(Q,\chi,L/y\) are bounded, and the same rules follow for repeated derivatives by the product and chain rules. Each \(D_{\tau_o}\) in the bounds costs an additional \(C/\omega\). For example \(D_{\tau_o}^k V_o=O(\omega^{-2-k})\).

For \(h\ge H_\star\) write \(j_o=\sqrt{1+V_o}\), \(a_o=(2j_o)^{-1/2}\), \(\Phi(s)=\int_{s_m}^s j_o\omega L/y\,ds\), and use optical columns \(a_o e^{\mp i\Phi}\). They have Wronskian \(i\) with \(\tau_o\) primes, and residual multiplier \((a_o)_{\tau_o\tau_o}/a_o=O(\omega^{-4})\). The coefficient equation has integrated norm \(O(q/h^3)\). The integrated \(p\)-derivative is \(O(q^3/h^3)\), since \(\Phi_p=O(q^2)\) from \(\omega\le CR\), the fixed-\(s\) derivative bound and the interval length. Removing \(g_m=G_-(Z_m)/|G_-(Z_m)|\), the Hankel state at the match differs from the phase-free optical column by \(O((hR)^{-2}+R^{-15})\). Indeed \(Z_m\asymp hR\), the Hankel modulus and log derivative errors are \(O(Z_m^{-2})\), the relative transverse correction there is \(O((R/h)^2e^{(2-3\ell)s_m})\), and \(V_o(s_m)=O((hR)^{-2})\) since \((\log\omega)'=\ell+O(e^{2s_m/3}+(R/h)^2e^{(2-3\ell)s_m})\). Its \(p\)-derivative is bounded by \(C[(hR)^{-1}+q/(Rh^2)+R^{-12}]\) using \(Z_{m,p}=O(hR)\). These estimates follow in the optical state directly from \(U=\sqrt{\omega/(h\sqrt Q)}W\) and from the chain rule for its \(\tau_o\) derivative.

Put \(\theta=2[-\arg g_m+\Phi(0)]\). With the phases removed from the optical columns at preparation, denote the coefficients of \((1,-i+\gamma_*)/\sqrt2\), \(\gamma_*=\omega_*'/(2\omega_*^2)\), by \(A_*,B_*\). Solving the determinant-\(i\) system gives \(|A_*|^2-|B_*|^2=1\), \(A_*=1+O(h^{-1})\), \(B_*=O(h^{-1})\), and \(B_*=-i\gamma_*/2+O(h^{-2})\). Bounds for their \(w,t,p\) jets follow from the frequency rules above, with \(O(1/R)\) as the \(p\)-derivative factor at preparation. The exact coefficients in \(v_-,\overline{v_-}\) are \(e^{i\theta/2}(A_*+\epsilon_A)\), \(e^{-i\theta/2}(B_*+\epsilon_B)\), with errors bounded by the integrated flow and matching errors. This follows by inverting the gauged preparation matrix, whose determinant is exactly \(i\).

For the phase used in summation define
\[
 \theta_g=h\Lambda_R-\pi/2+R\Psi(t,w),\qquad
 \Psi(t,w)=2\int_{-\infty}^0(L/y)(\sqrt{t^2Q+w\chi}-t\sqrt Q)\,ds .
\]
The identity \(Z_m+\int_{s_m}^0 h\sqrt Q L/y\,ds=h\eta_\ell(1)\), the large-\(Z\) phase \(-\arg g_m=Z_m-\pi/4+O((hR)^{-1})\), and the optical correction \(\int(j_o-1)\omega L/y\,ds=O(q/h)\) give \(\theta-\theta_g=O(q/h)\). Its \(w\)-jets and one \(t\)-derivative obey the same bound with the frequency derivative factors. The optical correction follows by integrating \(C/\omega\), and the omitted transverse phase below \(s_m\) is bounded by \(C(R^2/h)e^{(2r-\ell)s_m}\), with the same jet factors. For the \(t\)-derivative of the Hankel phase correction one can use \((-\arg G_-)'=1+O(Z^{-2})\). Subtracting the constant term in the conformal integrand shows \(\eta_\ell(1)=\lambda_0/\ell+\text{a smooth bounded function of }\ell\) with two bounded derivatives near zero. Therefore \(\Lambda_R'=-2\lambda_0 R/p^2+O(R^{-1})\), \(\Lambda_R''=O(R)\), and \(\theta_p=h\Lambda_R'+O(q^2)\), with the regular \(O(q^2)\) term obeying the same \(w\)-jet factors and one \(t\)-derivative factor \(1/t\). For this last bound the fixed-\(s\) optical integral contributes \(O(q^2)\), the uncorrected longitudinal integral over \([s_m,0]\) has the same bound, and the \(p\)-derivative of the Hankel phase correction is \(O((hR)^{-1})\). Its \(t\)-derivative has the same relative cost by the large-argument expansion of the Hankel log derivative and its argument derivative.

Define
\[
 a_j=(\partial_p+i\theta_p)(A_*\overline{B_*}C_j),\qquad
 U_j=R^{-1}a_j\,e^{i(\theta-\theta_g)} .
\]
The exact derivative on each mode is
\[
 \partial_p(e_j-\mathcal F_j(b_Rt))=2\operatorname{Re}(RU_j e^{i\theta_g})+
    O(Rq^3/h^2+R^{-8}).
 \tag{3}
\]
The differentiated diagonal error is bounded by the slice estimates and the preparation coefficients. The error in the reflected coefficient costs \(O(hR)\) times the undifferentiated coefficient error plus its \(p\)-derivative. This gives (3) from the preceding transfer estimates. For all \(h\ge H_\star\),
\[
 |U_j|\le C,\quad |\partial_w^k U_j|\le C_k(t^2+w)^{-k},\quad
 |\partial_t U_j|\le C/t
 \tag{4}
\]
for \(k\le4\). In particular \(\theta_p=O(hR)\) cancels the factor \(h^{-1}\) from \(B_*\) after division by \(R\). At the axis \(\omega_*=h/L\) and \((\omega'/\omega)_*=2/3+O(1/R)\). Hence \(B_*=-i/(6h)+O(h^{-2}+(Rh)^{-1})\). Together with the slice formulas and the phase correction this gives \(U_j(t,0)=(\lambda_0/(3p^2))C_j^0(t)+O(q^2/h)\). The coefficient is positive because \(i\theta_p\,\overline B_*\) has a positive leading real factor.

### Sharp transverse disks and the two endpoints

Write \(\rho_h=\sqrt{R^2-h^2}\) and consider the Fourier transform with convention \(e^{-2\pi i l\cdot z}\) of \(\mathbf1_{|z|\le\rho_h}U_j e^{i\theta_g}\). In scaled Cartesian variables \(v=z/R\),
\[
 \left|\nabla_v\Psi(t,|v|^2)\right|\le 2\int_{-\infty}^0(L/y)\sqrt{\chi}\,ds
 \le3/r\le72/23<\pi.
\]
For Cartesian derivatives of order \(k\ge2\), the principal phase \(\Psi(t,|v|^2)\) is bounded in derivative by \(C_k t^{1-k}\). This follows by differentiating \(\sqrt{t^2Q+|v|^2\chi}\), factoring \(\sqrt Q\) and using \(\chi/Q\le1\), retaining at least \(\chi/Q\) as an integrable \(s\)-factor for \(k\ge2\). Cartesian derivatives of \(U_j\) of order \(k\) cost \(Ct^{-k}\) by (4). Consequently fixed derivatives through order four of \(U_j e^{i\theta_g}\) in unscaled Cartesian coordinates are bounded, since \(Rt=h\ge1\).

For \(l\ne0\), the scaled phase \(\phi=\Psi(t,|v|^2)-2\pi l\cdot v\) has gradient at least \(c|l|\). Integrate twice by parts using \(X=\nabla\phi/|\nabla\phi|^2\). Its derivatives through order two are \(O(t^{-k}|l|^{-1})\) in order \(k\), and the second boundary and interior terms after unscaling are \(O(t^{-2}|l|^{-2})\). In the first boundary term the radial phase and \(U_j\) are constant around the circle. The radial part of \(\nabla\phi\) there has constant magnitude bounded by \(72/23\) and a radial unit direction. The angular \(C^1\) norm of the first boundary amplitude is thus \(O(|l|^{-1})\), uniformly in \(t\). The circular plane wave with parameter \(2\pi\rho_h |l|\) contributes \(O(\min(1,(\rho_h |l|)^{-1/2}))\) by removing arcs of size \((\rho_h |l|)^{-1/2}\) around the two stationary angles and integrating by parts off those arcs. The first boundary term is bounded by \(C\sqrt{\rho_h}|l|^{-3/2}\). Thus the nonzero coefficient is \(O(\sqrt R|l|^{-3/2}+t^{-2}|l|^{-2})\).

Use the radial mollifier of R153 with moments through order three zero, supported at scale \(s_0=R^{-1/3}\). Poisson summation of the convolution bounds the nonzero frequencies by \(O(R^{2/3}+t^{-2}q)\), using rapid decay of the mollifier Fourier transform. Its zero coefficient is the original integral. The change of the sharp lattice sum is \(O(R^{2/3})\), since the unscaled fourth derivatives are bounded and the boundary layer has \(O(Rs_0+R^{2/3})\) points. The layer estimate follows by sandwiching the disk counts with positive mollifications at radii \(\rho_h\pm O(s_0)\). The disk Fourier transform is bounded by \(C\sqrt{\rho_h}|l|^{-3/2}\) by the same first boundary estimate with constant amplitude. The sum of nonzero frequencies is \(O(\sqrt R\,s_0^{-1/2})\), and the areas differ by \(O(Rs_0+s_0^2)\). Disks of radius \(O(s_0)\) contribute \(O(1)\), including radius zero. The sandwich applies to inclusive and strict disks. Normalizing (3), the accumulated Poisson error is bounded by \(C(R^{-1/3}+q/H)\) when \(h\ge H\), because \(R^{-2}\sum_{h\ge H}t^{-2}\le C/H\).

The zero frequency is the radial integral in \(w\) on \([0,1-t^2]\) times \(\pi R^2 e^{i(h\Lambda_R-\pi/2)}\). Restriction to \(x\in[1/2,1]\) gives \(\Psi_w\ge c>0\). Throughout the integral, the explicit formula for \(\Psi_w\) and \(\chi/(t^2Q+w\chi)\le1/(t^2+w)\) give \(|\Psi_{ww}/\Psi_w|\le C/(t^2+w)\) and \(|\Psi_{www}/\Psi_w|\le C/(t^2+w)^2\). Put \(W_j=U_j/\Psi_w\). Two integrations by parts give
\[
 i\pi R\big[W_j(t,0)e^{i(h\Lambda_R-\pi/2)}-
            W_j(t,1-t^2)e^{i\theta_B(h)}\big]+O(t^{-2}),
 \qquad \theta_B(h)=\theta_g(t,1-t^2).
\]
In the remainder the boundary values of \(\partial_w W_j/\Psi_w\) are \(O(t^{-2})\), and the integral of its derivative is bounded by \(C\int_0^1(t^2+w)^{-2}dw\le C/t^2\). The contribution of the remainder is \(O(1/H)\). At the axis \(\Psi_w=b_\perp(\ell)/t\), with \(b_\perp(\ell)=\int_{-\infty}^0 (L/y)\chi/\sqrt Q\,ds=b_\perp+O(1/R)\) by differentiation under the integral. At \(\ell=0\) the change \(y=\sqrt{1+3x^{2/3}}\) gives \(b_\perp=9\int_1^2 (y-1)^2/(y+1)^2\,dy=15-36\log(3/2)\). The two signs of \(n_1\), the factor \(2\operatorname{Re}\) in (3), and \(i e^{-i\pi/2}=1\) give \(T_j(J;R,p)\). The normalized error of the axis replacement is \(O(q^2/R)\), since \(t/h=1/R\).

At the circular endpoint \(W_j(t,1-t^2)\) is bounded and its total \(t\)-derivative is bounded by \(C/t\). This uses (4), \(\Psi_w\ge c\), and log derivative bounds \(C/t\) in \(t\) and \(C/(t^2+w)\) in \(w\) from the explicit \(\Psi_w\) integral. In the boundary phase the linear term in \(h\) has zero second derivative. Differentiation under the integral yields
\[
 \theta_B''(h)=\frac2R\int_{-\infty}^0(L/y)
 \frac{\chi(Q-\chi)}{[t^2Q+(1-t^2)\chi]^{3/2}}\,ds,\qquad
 c/R\le\theta_B''(h)\le C/(Rt).
\]
The lower bound follows on \(x\in[1/4,1/2]\) where \(Q>\chi\). For the upper bound when \(t\le1/2\), use \(d\log\beta/ds=\nu L/y\), \(\chi=Q\beta^2\), and bounded \(\sqrt Q\). The integral is bounded by \(C\int_0^1 \beta(t^2+(3/4)\beta^2)^{-3/2}d\beta\le C/t\). For \(t\ge1/2\) use the same substitution and the lower bound \(t^2\ge1/4\). The integer forward phase increments therefore increase by at least \(c/R\) and span \(O(q)\) on \(h\ge H\). Only \(O(q)\) periods meet that range. In each period \(O(\sqrt R)\) steps lie within \(R^{-1/2}\) of a winding. On the other steps \((e^{iu}-1)^{-1}=-1/2-(i/2)\cot(u/2)\) for the increment \(u\) has size and variation \(O(\sqrt R)\) on each period component. The first difference identity and summation by parts give \(O(q\sqrt R)\) for all consecutive partial sums of \(e^{i\theta_B(h)}\). An end step outside the phase domain costs one term. Applying Abel summation to the boundary weight of total variation \(O(q)\) yields \(O(q^2/\sqrt R)\) for its normalized contribution. The rowwise error in (3) contributes \(O(q^3/H)\). Combining the errors proves (1) for both observables on \(h\ge H_\star\).

### Potential estimate for the bottom rows

For \(1\le h<H_\star\) use the same slice and inner match, with the simpler optical columns \(2^{-1/2}e^{\mp i\Phi_0}\) and \(\Phi_0(s)=\int_{s_m}^s\omega L/y\,ds\). The integrated coefficient norm in this basis is uniformly bounded. To see it, put \(\sigma=(|z|\beta/h)^2/[1+(|z|\beta/h)^2]\). Since \(d\log\beta/dT=\nu\), the first two \(T\)-derivatives of \(\log\omega\) are \((\log\sqrt Q)'+\nu\sigma\) and \((\log\sqrt Q)''+2\nu^2\sigma(1-\sigma)\). The first purely longitudinal term is \(O(\ell+x^{2/3})\), and the second is \(O(x^{2/3})\). Thus \(|V_o|\omega\le C(\ell^2+x^{2/3}+\sigma)/\omega\). The first two terms integrate to \(C/h\) on \([s_m,0]\). For the last term use \(\omega\ge c h\sqrt{1+v^2}\) there with \(v=|z|\beta/h\). Changing variables via \(dT=dv/(\nu v)\) gives \(C h^{-1}\int_0^\infty v(1+v^2)^{-3/2}dv=C/h\), and the term vanishes if \(|z|=0\). The signed coefficient flow and its inverse are bounded by Gronwall. Differentiating that flow costs \(O(q^3)\). Indeed the derivative of the density factors \(V_o,\omega,L/y\) can be bounded using the coarse fixed-\(s\) bound \(Cq/(R\omega)\) on the differentiated residual density, and \((\Phi_0)_p=O(q^2)\) multiplies the integrable undifferentiated density.

The gauged Hankel match to these columns at \(s_m\) has bounded data and derivative by the same large-\(Z_m\) estimates. The instantaneous optical data and their \(p\)-derivatives at preparation are bounded. Removing the explicit conjugate phases at preparation leaves coefficients whose magnitudes are bounded and whose \(p\)-derivatives are \(O(q^3)\), since the current fixes the determinant of the gauged matrix. The extracted phase \(2[-\arg g_m+\Phi_0(0)]\) has \(p\)-derivative bounded by \(C hR\). Apply (2) to the exact energy expression in these coefficients. As \(q^3\le CRh\) for all sufficiently large \(R\), this gives
\[
 |\partial_p(e_V-\mathcal F_V(b_Rt))|
 \le C hR\,t^2(1+|\log t|)^2+O(R^{-8}).
\]
Counting \(O(R^2)\) transverse entries in each signed row and dividing by \(R^3\) yields \(O(q^2 H_\star^4/R^2)=O(q^2/R)\) for any subset of the bottom rows. Their contribution to \(T_V\) is \(O(q^2 H_\star^4/R^4)\) by the Hankel bound. This proves (1) on all positive-\(h\) potential rows. The \(L\) profile contains a bounded term at zero from \(t^2H_0^{(2)\prime}(t)^2\), which leaves \(L\) outside this bottom-row argument.

### Detuning, gaps and exact physical resonance

The functions \(tC_j^0(t)\) have bounded variation up to \(t=0\) by the same small-argument estimates. Geometric-series summation and one Abel step give \(|T_j|\le C M_R(d_R)\), where \(M_R(d)=\min(1,1/(Rd))\) and \(M_R(0)=1\). Thus on the proved row ranges \(|\partial_p D_j|\le C[M_R(d_R)+R^{-1/5}]\), and the \(R^{-1/5}\) derivative rate holds when \(d_R\ge R^{-4/5}\). The pure profile derivative is \(O(R^{-1})\) after normalization, since \(b_{R,p}=O(R^{-1})\) and \(t\mathcal F'_j(b_Rt)\) is bounded. The same conclusions include the raw energies at the stated rate.

For a common-label gap \(\Delta p=p_+-p_-\ge0\), integrate (1). Integration by parts in \(p\) using \(|\Lambda'_R|\asymp R\), \(\Lambda_R''=O(R)\) bounds the integral of the individual carrier with smooth prefactor \(p^{-2}\) by \(C/(hR)\). The boundedness of \(C_j^0(t)\) and \(t/h=1/R\) give a sum bounded by \(C/R^2\). Direct integration gives \(C\Delta p\). Therefore the gap residual is bounded by \(C[\min(\Delta p,R^{-2})+\Delta p R^{-1/5}]\). The \(C\Delta p R^{-1/5}\) precision holds for \(d_R\ge R^{-4/5}\) throughout the gap, or for \(\Delta p\ge R^{-9/5}\) with any winding behavior. All bounds hold for the exact moving slices at the same \(\zeta\).

There is an obstruction at the exact center even for the entire signed \(h>0\) potential. For each large \(R\) take \(N_R\) nearest to \(\Lambda_R(3/2)/(2\pi)\), and let \(p_R\) satisfy \(\Lambda_R(p_R)=2\pi N_R\). The slope gives an interior solution with \(p_R\to3/2\). The expansion implies the full off-plane potential derivative at that charge tends, uniformly in \(\zeta\), to
\[
 \frac{4\pi\lambda_0}{3(3/2)^2b_\perp}\frac{\pi^2}{4}
 \int_0^1 t^3[J_0(t)^2-Y_0(t)^2]\,dt .
\]
This limit is strictly positive by the following rational bound. For \(0<t\le1\), \(3/4\le J_0(t)\le1\). The nonlogarithmic harmonic-number series in \((\pi/2)Y_0\) alternates with decreasing absolute terms, and lies in \([0,t^2/4]\). Using \(0\le\gamma\le1\) and \(1/2\le\log 2\le3/4\) in the logarithmic term gives \(|Y_0(t)|\le(2/\pi)(\log(1/t)+3/4)\). The integral of the squared last parenthesis against \(t^3\,dt\) is \(17/64\). Hence the displayed Bessel integral exceeds
\[
 (9/64)-(4/9)(17/64)=13/576 .
\]
For any cutoff \(K_R\le aR\), \(a<1/4\), the same proof for the truncated potential gives a positive uniform asymptotic lower bound, by replacing \(9/64\) by \((9/64)(1-a^4)\) in the integral inequality. Uniform Riemann-sum errors for all such lower ends follow from bounded variation. The same nonzero limit for the full potential holds for the divided difference on \([p_R,p_R+R^{-3}]\), since \(h\Lambda_R\) changes by \(O(R^{-1})\) uniformly and (1) is uniform. Both longitudinal signs contribute identically. Reversing the phase convention conjugates the complete complex contribution and preserves its real part. The original uniform \(o(1)\) signed cancellation condition on the off-plane maximum therefore fails for \(V\). The exact complementary estimate keeps the longitudinal axis sum and gives uniform decay of the remainder after subtracting it.

Equation (1) follows from the analytic estimates. The standalone check
computes exact signed shell counts and rational constants. It samples the
affine and phase brackets with finite-precision decimal arithmetic and
compares two truncations of the Bessel integral. The asymptotic result uses
the uniform matching and bottom-row estimates above. Its onset radius is
unspecified. Separate provenance records bind the earlier transition and
matching calculations to their source. The earlier transition calculation
studies a fixed corner of the shell.
