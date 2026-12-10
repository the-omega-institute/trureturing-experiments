# Displaced backgrounds and the exceptional nonlinear ultraviolet scale

The exact sound-polarized logarithmic areal symbol has two critical double scalings on fixed finite Fourier backgrounds. A nonzero linear coefficient of the high-frequency momentum slope gives the scale \(\hbar_N N^4\). Its identically vanishing case consists exactly of homogeneous backgrounds on a one-parameter curve, where the nonlinear product gives the scale \(\hbar_N N^3\).

## Exact setup

Retain the sine and cosine modes of wave numbers \(1,\ldots,N\) on the circle of length \(2\pi\), normalized by \(1/\sqrt\pi\). The means of the log-radius and momentum profiles are prescribed real constants. Use the fixed reference sound polarization and notation of the homogeneous double-scaling result. [Homogeneous double scaling](https://github.com/the-omega-institute/trureturing-experiments/blob/44e7f65f545e020c0d11b3fec50d02692dc22f1b/experiments/quantum-geometry/radiation-areal-double-scaling/README.md)

Write \(q=q_0+f_N,\ s=P/R_*=s_0+v_N,\ u=se^{-q}\), where \(q_0,s_0\) are fixed real trigonometric polynomials, including their prescribed means. Their degree is independent of \(N\). The Gaussian fluctuations \(f_N,v_N\) have zero mean and the precise covariance of the sound coherent vacuum at \(\hbar_N=h\). Equivalently these samples are the coherent density of the vacuum displaced to the fixed classical coefficient point. The nonzero modes of the background specify a Weyl translation in each finite oscillator space.

Let \(\ell_N=\frac23 f_N-v_N\). In each retained real mode, with frequency \(\omega_k=k/\sqrt3\), the sound-normalized Gaussian coefficients \((Q_c,P_f)\) are independent with variance \(h\), and
\[
 f_k=\frac{3\sqrt{\omega_k}P_f/2-2\mathcal H_*Q_c/\sqrt{\omega_k}}{C_*},
 \qquad
 \ell_k=\frac{2\mathcal H_*Q_c}{3C_*\sqrt{\omega_k}} .
\]
Here \(C_*=\sqrt3 Ma_*\mathcal H_*>0\) and \(R_*=-W_0>0\) refer to the fixed homogeneous reference of the polarization. The exact energy remains
\[
 H_N(t)=\mathcal H(t)\int_0^{2\pi}\left[
        R_*e^q + C(t)e^{u-q} E_*(\alpha e^{q-u} L)\right]dx ,
 \qquad C(t)=\frac{3M^2m_*a(t)^2}{R_*},\quad \alpha=\frac{R_*}{m_*},
 \qquad L=\tfrac23q_x-u_x ,
                                                                    \tag{1}
\]
with \(m_*=C_{\rm mat}D_0^{4/3}>0\). The exact dimensionless rest-law function satisfies \(E_*(0)=1\), \(E_*'(d)=v(d)\in(-1,1)\), and \(|d|\le E_*(d)\le1+|d|\). It is strictly convex since the constitutive relation \(d=\frac43v(1-v^2)^{-1/3}\) is strictly increasing with finite positive derivative on \((-1,1)\).

The small-profile assumption throughout is
\[
                           hN^2\log N\longrightarrow0 .          \tag{2}
\]
As before, put \(a_N=\sqrt h\,N\). Parseval, Gaussian tails, and a uniform spatial grid with the trigonometric Bernstein bound give
\[
 \begin{aligned}
 \|f_N\|_\infty+\|v_N\|_\infty&=O_{\mathbb P}(a_N\sqrt{\log N})=o_{\mathbb P}(1),\\
 \|f_N\|_2+\|v_N\|_2&=O_{\mathbb P}(a_N),\\
 \|f_{N,x}\|_2+\|v_{N,x}\|_2&=O_{\mathbb P}(a_N N),\\
 \|\ell_N\|_2&=O_{\mathbb P}(\sqrt{h\log N}),\qquad
 \|\ell_{N,x}\|_2=O_{\mathbb P}(a_N).
 \end{aligned}                                                     \tag{3}
\]
All profile norms here are spatial. Thus \(q\to q_0\) and \(u\to u_0=s_0e^{-q_0}\) uniformly in probability.

## The linear coefficient and its classification

Set
\[
 L_0=\tfrac23q_{0,x}-(s_0e^{-q_0})_x,\qquad
 D(x)=\tfrac23-e^{-q_0(x)}(\tfrac23-s_0(x)).
\]
The exact signed slope of (1) has the expansion
\[
                            L=L_0+D(x) f_{N,x}+\mathcal R_N,       \tag{4}
\]
where
\[
              \|\mathcal R_N\|_1
                  =O_{\mathbb P}\big(a_N+a_N^2 N\sqrt{\log N}\big).
                                                                    \tag{5}
\]
To see this, omit the index \(N\) from the fluctuations. The exact expression
\[
 L=\tfrac23(q_{0,x}+f_x)
        +e^{-q_0-f}\big[(s_0+\tfrac23f-\ell)(q_{0,x}+f_x)
                        -s_{0,x}-\tfrac23 f_x+\ell_x\big]
\]
has \(f_x\)-coefficient \(D\) when its profile fluctuations are set to zero. The change of that coefficient is bounded by \(C e^{\|f\|_\infty}( |f|+|\ell| )\), with the bounded fixed background absorbed into \(C\). Multiplication by \(f_x\) gives an \(L^1\) bound \(O_{\mathbb P}(a_N^2 N)\) times a tight factor. Terms containing only the fixed derivatives have \(L^1\) differences \(O_{\mathbb P}(a_N)\). The extra \(\ell_x\) term also has \(L^1\) norm \(O_{\mathbb P}(a_N)\). These bounds imply (5), with the displayed harmless larger factor \(\sqrt{\log N}\).

In particular, \(D\equiv0\) holds if and only if
\[
                       s_0=\tfrac23(1-e^{q_0}).                  \tag{6}
\]
If this holds for finite real trigonometric profiles, \(p(x)=1-\frac32s_0(x)=e^{q_0(x)}\) is a strictly positive real trigonometric polynomial. The identity \(p_x=q_{0,x}p\) excludes a nonconstant \(q_0\). Indeed let \(m\ge1\) be its maximal positive Fourier degree and \(n\ge0\) the maximal nonnegative degree of \(p\). Their top coefficients, at degrees \(m,n\), are nonzero. The coefficient of \(q_{0,x}p\) at degree \(m+n\) equals \(im\,\widehat q_0(m)\widehat p(n)\ne0\), whereas \(p_x\) has degree at most \(n\). This contradiction forces \(q_0\) constant and then (6) forces \(s_0\) constant. Hence the exceptional backgrounds form precisely the homogeneous real curve (6). With both prescribed means zero its sole member is \(q_0=s_0=0\). This uses only finite trigonometric degree.

## Nonexceptional backgrounds

Suppose \(D\not\equiv0\). Put \(r_N=\sqrt{h}\,N^2=a_N N\) and
\[
 A=\frac9{8\sqrt3\,\pi C_*^2},\qquad \sigma=\sqrt{A/2}.
\]
As in the homogeneous double-scaling result, \(Z_N=f_{N,x}/(\sqrt h\,N^2)\) is a stationary real Gaussian field with variance tending to \(A/2\), and its lagged covariance satisfies
\[
 \int_0^{2\pi}|\mathbb E[Z_N(x)Z_N(x+\theta)]|^2d\theta=O(1/N).
\]
This follows from Parseval and the per-mode coefficient bound \(O(1/N)\) for the normalized derivative covariance. Equation (5) implies \(\|\mathcal R_N\|_1=o_{\mathbb P}(r_N)\), since \(a_N/r_N=1/N\) and (2) holds for the other term.

Assume first \(hN^4\to\lambda\in[0,\infty)\). The deterministic limiting energy is
\[
 \begin{split}
 H_{\lambda}^{\rm lin}(t)=\mathcal H(t)\int_0^{2\pi}
 \big[ R_*e^{q_0(x)}
    + C(t)e^{u_0(x)-q_0(x)}
       \mathbb E E_*\big(\alpha e^{q_0(x)-u_0(x)}
                    (L_0(x)+\sigma\sqrt{\lambda}D(x)X)\big)\big]dx ,
 \end{split}                                                      \tag{7}
\]
where \(X\) is a standard normal.

To prove this, (4)–(5) give an \(L^1_x\) error \(o_{\mathbb P}(1)\) when the slope is replaced by \(L_0+r_N D Z_N\). Uniform convergence of \(q,u\), boundedness of \(\|L\|_1\) in probability, and the global Lipschitz bound for \(E_*\) allow replacing both exponentials of the constitutive part by their fixed background values. Changing \(r_N\) to \(\sqrt\lambda\) causes a vanishing \(L^1_x\) error by tightness of \(\|Z_N\|_1\).

The limit of the resulting spatial average follows from the Gaussian covariance argument also for this spatially varying test. More explicitly, write its constitutive integrand as \(F(x,z)\) with \(F\) continuous in both variables and \(|F(x,z)|\le C(1+|z|)\) uniformly in \(x\). For each \(x\), \(\mathbb E F(x,Z_N(x))\to\mathbb E F(x,\sigma X)\), with a uniform integrable bound. The covariance of \(F(x,Z_N(x))\) and \(F(y,Z_N(y))\) approaches zero uniformly over the pairs \(x,y\) whose Gaussian cross-covariance has absolute value at most \(\varepsilon\), on taking \(N\to\infty\) followed by \(\varepsilon\downarrow0\). One can prove uniformity by taking subsequences of \(x,y\) in the compact circle, using convergence of Gaussian covariance matrices to diagonal ones and the uniform fourth moment bound for the tests. The remaining pairs have area \(O(1/(N\varepsilon^2))\) and bounded test covariance. Thus the variance of the spatial integral tends to zero, and the expectation tends to (7). We obtain \(H_N(t)\to H_{\lambda}^{\rm lin}(t)\) in probability, uniformly in time on compact expanding reference intervals.

At \(\lambda=0\), (7) is the exact classical energy of the background. For \(\lambda>0\) the strict convexity of \(E_*\) gives a strictly larger energy, because \(D\not\equiv0\) on a set of positive measure. The strict excess is from Jensen's inequality for the centered nonzero normal fluctuation.

If \(hN^4\to\infty\) under (2), then \(r_N\to\infty\). Divide (1) by \(r_N\). The rest contribution from \(C(t)e^{u-q}\) is bounded in probability, and the absolute leading slope has cancellation of the two reciprocal exponential factors by \(|d|\le E_*(d)\le1+|d|\). The same spatial variance argument for \(|D(x) Z_N(x)|\), together with (4) and (5), gives
\[
 \frac{H_N(t)}{r_N}\longrightarrow
   3M^2 a(t)^2\mathcal H(t)\sqrt{\frac A2}\sqrt{\frac2\pi}
       \int_0^{2\pi}|D(x)|dx                                     \tag{8}
\]
in probability, uniformly in time. The right-hand side is positive on every strictly expanding slice of the stated type. This proves that the \(\hbar_N N^4\) scale is critical at every nonexceptional finite background within (2).

## Exceptional homogeneous backgrounds

Now let \(q_0,s_0\) be constants satisfying (6). Write \(u_0=s_0e^{-q_0}\) and
\[
                       \gamma_0=\tfrac23(1+e^{-q_0})>0.
\]
Since \(L_0=D=0\), the next nonlinear term is needed. With \(\ell=\ell_N,\ f=f_N\) the exact identity is
\[
 L=\tfrac23(1-e^{-f})f_x
             +e^{-q_0-f}\big[(\tfrac23 f-\ell) f_x+\ell_x\big].
\]
Taylor expansion, (3), and Cauchy–Schwarz give
\[
 \|L-\gamma_0 f f_x-e^{-q_0}\ell_x\|_1
  =O_{\mathbb P}\big(
           hN^2\sqrt{\log N}
          +hN^3 a_N\sqrt{\log N}\big).
                                                                    \tag{9}
\]
For example the three product remainders \(f^2 f_x,\ell f_x,f\ell_x\) are bounded respectively by \(\|f\|_\infty\|f\|_2\|f_x\|_2,\ \|\ell\|_2\|f_x\|_2,\ \|f\|_2\|\ell_x\|_2\), multiplied by uniform constants and a tight exponential factor. This gives (9). If \(hN^3\) is bounded below by a fixed positive number, then \(a_N=o(hN^3)\). Thus \(L-\gamma_0 f f_x=o_{\mathbb P}(hN^3)\) in \(L^1_x\). If \(hN^3\to0\), then \(L\to0\) in \(L^1_x\) in probability.

Let \(hN^3\to\lambda\in[0,\infty)\). By the two-component spatial Gaussian limit of the homogeneous result, the limiting energy is
\[
 \begin{split}
 H_{\lambda}^{\rm nl}(t)=2\pi\mathcal H(t)
       \left[R_*e^{q_0}+C(t)e^{u_0-q_0}
              \mathbb E E_*\left(\alpha e^{q_0-u_0}
                       \frac{\gamma_0 A\lambda}{\sqrt2}XY\right)\right],
 \end{split}                                                      \tag{10}
\]
where \(X,Y\) are independent standard normals. Indeed the normalized fields \(f/a_N,\ f_x/(a_NN)\) have vanishing lagged covariance in squared integral, limiting pointwise diagonal variances \(A,A/2\), and exactly zero pointwise cross-covariance. The same probability estimates for the exponential factors and the constitutive Lipschitz bound transfer (9) to the energy. Strict excess holds for each \(\lambda>0\). For \(hN^3\to\infty\) under (2), the corresponding positive normalized limit is
\[
 \frac{H_N(t)}{hN^3}\longrightarrow
        2\pi\cdot3M^2a(t)^2\mathcal H(t)
                        \frac{\gamma_0 A}{\sqrt2}\frac2\pi .       \tag{11}
\]
All limits (10)–(11) are in probability and uniform in time on compact expanding reference intervals. Thus the exceptional homogeneous curve retains the nonlinear critical scale, including its nonzero constant shifts.

## Displaced finite occupation inputs

Identify the cutoff Hilbert spaces by the normalized sound occupation modes. Fix a classical displacement given by \(q_0,s_0\), with its constants prescribed as the cutoff-independent means and with its remaining finite coefficient vector translated by the finite oscillator Weyl operator. This translation depends on the Planck scale in normalized oscillator coordinates. In the translated representation, the coherent probability of the vacuum is exactly the Gaussian law used above. The coherent density of any fixed finite Hermite superposition is its fixed squared polynomial factor in finitely many normalized complex variables times that law.

Let \(B_N=\operatorname{AW}_{h}((1+H_N)^{-1})\). After conjugation by this displacement, either finite limit (7) or (10) gives uniform strong convergence of \(B_N\) to the scalar \((1+H_{\rm lim}(t))^{-1}\). To see this, the bounded reciprocal symbol converges in \(L^4\) vacuum probability by boundedness and convergence in probability. The fixed polynomial factor has a bounded fourth moment. Coherent isometry and Cauchy–Schwarz therefore give norm convergence on each fixed finite Hermite input, with uniformity on the compact reference interval. Density and the unit norm bound extend it to the whole fixed Fock representation (extend the finite operators by identity tensor factors), including uniform convergence on each fixed finite occupation code. In the divergent cases (8) and (11) the same proof gives the zero strong limit. The continuous resolvent function \(B\mapsto B(1-(1+i)B)^{-1}\) passes these limits to the inverse Hamiltonian resolvent.

The strong limits describe displaced frozen spectral readouts at the stated joint scalings. The chosen coherent representation remains fixed at the homogeneous reference reading, while the smooth area coefficients vary in time as in (1). Raw energy convergence is in probability, using the bounded reciprocal for the operator limit.

## Replay

The NumPy companion checks the pinned homogeneous replay, the finite Fourier cancellation and its variation on displaced profiles, and both exact signed-slope identities. It evaluates the nonlinear constitutive integral at a nonconstant displaced background, a nonexceptional homogeneous background and an exceptional shifted homogeneous background. The samples are finite numerical diagnostics for the limiting formulas (7) and (10).

With fixed reference coefficients as in the homogeneous replay, the three fixtures are \((q_0,s_0)=(0.7\cos x,0.5\sin 2x)\), \((-0.3,0.6)\), and \((-0.3,\frac23(1-e^{-0.3}))\). The first two use \(\lambda=64\) on the \(hN^4\) scale, and the third uses \(\lambda=16\) on the \(hN^3\) scale. The limiting energies divided by \(2\pi\mathcal H\) are approximately \(3.05114,4.03090,3.86007\), respectively. At \(N=2048\), the medians over 192 draws are \(3.05222,4.03116,3.86765\). The script also checks the subcritical approximation at smaller \(\lambda\) and spatial grid refinement.

~~~sh
python3 -B ch39-radiation-areal-displaced-scaling.py
~~~

Use the optional `--baseline` argument for the pinned homogeneous replay when it is outside the sibling layout.
