# The first two-matter threshold of the free tensor shell

In the flat retuned clock-and-rod fixture, the free tensor shell meets the two-light continuum first, at $K_{\rm LL}\simeq2.0059324597$. The mixed and two-heavy channels open at $K_{\rm HL}\simeq3.8146694953$ and $K_{\rm HH}\simeq6.0461752346$. The first onset of the sum of the three order-$\kappa^2$ matter spectral weights has power $5/2$. [Free tensor branch](https://github.com/the-omega-institute/trureturing-experiments/pull/1579) · [Mixed channel](https://github.com/the-omega-institute/trureturing-experiments/pull/1599) · [Research issue #1601](https://github.com/the-omega-institute/trureturing-experiments/issues/1601)

## The same-species energy minima

Use the mass-squared and gradient pencil from the mixed cut. For either species let $E_\alpha(r)=\sqrt{\lambda_\alpha(r^2)}$, where
$$
 t=r^2-13/16,\quad D=\sqrt{t^2+36},\qquad
 \lambda_{\rm H,L}(r^2)=5/2+t/2\pm D/4 .
$$
The free tensor squared energy is $K^2+9/25$. The positive radial velocities force the pair threshold to the collinear segment $p+q=K$, $p,q\ge0$. This follows by removing transverse momentum and clamping the longitudinal momentum to that segment. [Collinear threshold configurations](https://doi.org/10.1103/PhysRevD.67.124012)

For the heavy mode the radial curvature is everywhere positive. With $x=r^2$ and primes on $\lambda$ denoting derivatives in $x$,
$$
 E_\alpha''(r)=
 \frac{\lambda_\alpha'(\lambda_\alpha-x\lambda_\alpha')
       +2x\lambda_\alpha\lambda_\alpha''}{\lambda_\alpha^{3/2}}.
$$
The expectation $\lambda_\alpha-x\lambda_\alpha'$ of the positive mass matrix is positive. The heavy $\lambda_{\rm H}''=9/D^3$ is also positive. This gives a unique heavy equal split for every $K$.

For the light mode, the negative radial curvature at $r^2=85/16$ excludes a global convexity argument. For $r\le4/3$ the positive part of the curvature numerator dominates its negative part. Use $D\ge6$, $-13/16\le t\le (4/3)^2-13/16$ and
$$
 \lambda_{\rm L}'=1/2-t/(4D),\qquad
 \lambda_{\rm L}-x\lambda_{\rm L}'=67/32-(36-(13/16)t)/(4D).
$$
The accompanying rational replay checks this comparison. For $0<K\le201/100$, if $p<q$ and $q\le4/3$ then convexity gives $E_{\rm L}'(p)<E_{\rm L}'(q)$. If $q>4/3$, split its allowed radii at $8/5$. In each interval $[a,b]$, the velocity of $q$ is at least $a\lambda_{\rm L}'(b^2)/E_{\rm L}(b)$ by monotonicity of the derivative in $x$ and of the energy in $r$. The other radius obeys $p\le201/100-a<4/3$ and its velocity is at most $E_{\rm L}'(201/100-a)$. The replay compares these nonnegative bounds by rational enclosures of the radicals. This proves $E_{\rm L}'(p)<E_{\rm L}'(q)$ on the entire half segment $p<q$. The equal split is its unique minimum and has positive radial curvature near the first crossing.

## Exact thresholds and ordering

Set $A=639/100$. At an equal split the difference of squared energies between the tensor and the two-particle configuration is $2t-A+D$ for the light mode and $2t-A-D$ for the heavy mode, with $t=(K/2)^2-13/16$. Solving the sign-specific equations gives
$$
 K_{\rm LL}=2\sqrt{\frac{13}{16}+\frac{2A-\sqrt{A^2+108}}3},\qquad
 K_{\rm HH}=2\sqrt{\frac{13}{16}+\frac{2A+\sqrt{A^2+108}}3}.
$$
The first root lies between $2.00$ and $2.01$ in the proven light equal-split range. The heavy root lies between $6.04$ and $6.05$. The tensor-minus-equal-split squared gap has derivative $2K(1-\lambda'_\alpha)>0$. Thus each channel stays kinematically open after its crossing, since the equal split remains an admissible trial momentum even if it no longer minimizes the light branch. Below its crossing the proven equal-split minimum exceeds the tensor energy.

At each fixed $K$ the exact thresholds in energy satisfy $F_{\rm LL}(K)<F_{\rm HL}(K)<F_{\rm HH}(K)$. Replacing one heavy energy by the strictly smaller light energy at a minimizing split of the higher channel proves each strict inequality. The three interval brackets locate the strict ordering of their crossings on the tensor shell.

## Polarization and spectral weights

Use a nonzero real transverse traceless external polarization $e$ of unit Frobenius norm, and the Wightman Fourier convention of the mixed cut. In the mixed-channel integral replace both energies and eigenvectors by species $\alpha$, and replace its prefactor $\kappa^2/(16\pi^2)$ by $\kappa^2/(32\pi^2)$. The identical species allow a single assignment to the two contraction lines. The two Wick pairings still contribute.

The eigenvectors may be chosen proportional to $(1,u(r))$ and $(-u(r),1)$ with $u(r)>0$, so $v_\alpha(r)^{\mathsf T}Cv_\alpha(s)>0$ for all same-species pairs. At any energy strictly above a pair minimum the transverse displacement of a minimizing pair reaches that energy on a regular patch. The polarization factor is nonzero at an open set of its azimuths. The cut therefore has positive weight for nonzero coupling. At either same-species crossing the minimizing pair is collinear and the longitudinal and transverse Hessian eigenvalues $\mathcal A,\mathcal B,\mathcal B$ are strictly positive. The leading density above threshold at fixed $K$ is
$$
 \frac{\kappa^2\,c_\alpha(K/2)^2}
 {60\pi E_\alpha(K/2)^2\sqrt{\mathcal A}\,\mathcal B^3}
 [2(\Omega-F_{\alpha\alpha}(K))]^{5/2},\qquad
 c_\alpha(r)=\lambda_\alpha'(r^2).
$$
The phase-space shell contributes power $1/2$ in the excess energy. The squared transverse polarization contributes power $2$. The strict squared-gap derivative lets the same powers be read in $K-K_{\alpha\alpha}$ along the tensor shell. Below the next channel's threshold the sum equals the light-pair contribution. A renormalized pole and any extra contributions from nonmatter modes require further calculation.

~~~sh
python3 ch39-aether-diagonal-cut.py
~~~
