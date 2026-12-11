# Fixed longitudinal horizon mixing at large transverse momentum

On the positive-area homogeneous radiation branch, a minimally coupled test scalar has a universal mode-conversion limit near its null horizon. With a fixed nonzero longitudinal wave number and transverse wave number tending to infinity, the incoming conformal positive-frequency mode acquires a strictly positive negative-frequency occupation at each fixed regular early slice. Its limit is the imaginary-order Bessel coefficient
\[
                       \frac1{e^{2\pi |k|/\nu}-1}.
\]
The incoming horizon complex structure is consequently inequivalent to the regular-slice oscillator complex structure on a transversely periodic spatial section.

## The exact background and scalar modes

Use the positive-area homogeneous expanding radiation solution with \(a=a_c+s\), \(s>0\), \(a_c>0\), \(R=K_0s\), \(K_0=C\lambda>0\), and \(\nu=K_0/(2M^2a_c)>0\). The conformal time has the exact form
\[
 \eta=\frac{3}{2\nu}\left(\log s+\frac{s}{a_c}\right),
                    \qquad s e^{s/a_c}=e^{2\nu\eta/3}.
\]
The longitudinal scale is \(b_x=D s^{3/2}a^{-1/2}\), with \(D=\lambda^{3/2}K_0^{3/2}>0\), and the metric is
\[
              g=b_x^2(-d\eta^2+dx^2)+a^2(dy^2+dz^2).
\]
The endpoint is at \(\eta=-\infty\). [Exact positive-area null extension](https://github.com/the-omega-institute/trureturing-experiments/blob/f34c632c6c6c10294cb977d96df10918b6a0cba4/experiments/quantum-geometry/radiation-positive-area-null-extension/README.md)

Take the scalar equation \((\Box_g-\mu^2)\Psi=0\) with constant real mass \(\mu\ge0\), using the test-field approximation on this fixed metric. For longitudinal wave number \(k\ne0\) and transverse vector \(\mathbf k_\perp\), write \(K=|\mathbf k_\perp|\). Substituting the expansion
\[
        \Psi=a^{-1}\chi(\eta)e^{ikx+i\mathbf k_\perp\cdot(y,z)}
\]
gives the canonical scalar equation and normalized Wronskian
\[
 \chi''+\omega_K^2\chi=0,\qquad
 \omega_K^2=k^2+K^2F^2+U,\qquad
 F=b_x/a,\quad U=\mu^2 b_x^2-a''/a,
 \qquad \chi\bar\chi'-\chi'\bar\chi=i.                             \tag{1}
\]
Indeed the determinant density equals \(b_x^2a^2\), so the original scalar amplitude has the first-derivative coefficient \(2a'/a\). The spatial longitudinal coefficient is \(k^2\), and the transverse one is \(K^2b_x^2/a^2\).

The analytic inversion of \(s e^{s/a_c}=e^{2\nu\eta/3}\) at zero shows that for \(\eta\to-\infty\)
\[
 F(\eta)=D a_c^{-3/2} e^{\nu\eta}
                        (1+O(e^{2\nu\eta/3})),\qquad
 U(\eta)=O(e^{2\nu\eta/3}).
                                                                    \tag{2}
\]
These estimates hold after every fixed finite number of \(\eta\)-derivatives, with the leading exponential differentiated in the first formula. This follows because \(F/e^{\nu\eta}\), \(a\), and \(U\) are analytic in \(e^{2\nu\eta/3}\) near zero. In particular on a fixed finite early regular interval \((-\infty,\eta_0]\) one has \(F>0\), \(|F^{(j)}|\le C_jF\), and bounded \(U^{(j)}\) with the indicated endpoint decay for every fixed \(j\). Moreover \(F'/F\ge\nu/2\) on a sufficiently early subinterval. A fixed \(\eta_0\) is arbitrary within the smooth expanding branch, since the finite extension of the interval only changes these bounds by bounded constants.

For each \(K\), choose the normalized incoming solution of (1) with \(\chi(\eta)\sim e^{-i|k|\eta}/\sqrt{2|k|}\), \(\chi'(\eta)\sim-i|k|\chi(\eta)\), as \(\eta\to-\infty\). It is uniquely constructed by the Volterra equation with free oscillator frequency \(|k|>0\), since \(K^2F^2+U\) is integrable at the horizon for each fixed \(K\). The real coefficient conserves the displayed Wronskian.

The horizon null coordinate is \(\phi=x+\eta\). For signed \(k<0\), the incoming full field has leading phase \(e^{ik\phi}\) and approaches the continuous positive-side horizon scalar mode. For signed \(k>0\) its leading phase has the other longitudinal orientation. Thus the incoming conformal positive-frequency prescription on all \(k\ne0\) includes the regular chiral sector \(k<0\); the two sectors should be kept distinct. The conclusion below already holds on each fixed signed negative \(k\).

## Shift to the limiting oscillator

Put \(F_*=Da_c^{-3/2}\), and for large \(K\) define \(\eta_K\) by \(K F_* e^{\nu\eta_K}=\nu\). Then \(\eta_K\to-\infty\). In the shifted time \(t=\eta-\eta_K\), change the incoming solution by its constant phase \(e^{i|k|\eta_K}\). The shifted solution shares the incoming free phase \(e^{-i|k|t}\). For each fixed \(T<\infty\), equations (2) give convergence of the shifted oscillator coefficient on \((-\infty,T]\),
\[
 \omega_K^2(t+\eta_K)\longrightarrow
                         \omega_\infty^2(t)=k^2+\nu^2 e^{2\nu t}.
                                                                    \tag{3}
\]
More precisely the differences of the non-free coefficients are bounded there by
\[
 C_T e^{2\nu\eta_K/3}(e^{8\nu t/3}+e^{2\nu t/3}),
\]
for all sufficiently large \(K\). They tend to zero in \(L^1((-\infty,T])\) and uniformly on compact time sets. The same estimates hold for their derivatives within these sets. The free-frequency Volterra kernel \(\sin(|k|(t-r))/|k|\), and its \(t\)-derivative, are bounded. Gronwall's integral inequality applied first to the shifted solutions and then to their differences yields convergence at fixed \(T\) of both the incoming \(\chi\) and its derivative to the normalized incoming solution of (3). Equivalently they converge uniformly on every fixed compact shifted-time interval. This establishes convergence across the transition where the transverse frequency grows from small to large.

At each fixed \(T\), the limiting frequency is strictly positive. Hence the instantaneous oscillator coefficients of the shifted solution at \(T\) converge in modulus to those of the limiting solution. To connect this comparison with a regular slice, the interval from \(\eta_K+T\) to \(\eta_0\) grows as \(K\to\infty\). A uniform adiabatic estimate on this remaining interval is needed.

## Uniform late-oscillator estimate

Choose \(T\) sufficiently large and then \(K\) sufficiently large. On \(\eta\in[\eta_K+T,\eta_0]\), equation (2) and the exact positivity of \(F\) give
\[
 KF\ge c e^{\nu T},\qquad
 \omega_K\asymp KF,\qquad
 |\omega_K'|+|\omega_K''|\le C\omega_K .
                                                                    \tag{4}
\]
The first estimate follows initially from \(F'/F\ge\nu/2\) near the horizon and \(KF(\eta_K+T)\asymp e^{\nu T}\). Farther along the fixed regular interval it follows from a positive lower bound of \(F\) and large \(K\). The remaining estimates follow by differentiating \(\omega_K^2\) in (1) and using the uniform derivative bounds on \(F,U\). Thus \(\omega_K\) is real positive on the entire indicated interval.

Use the instantaneous coefficients with accumulated oscillator phase \(\vartheta(\eta)=\int_{\eta_K+T}^{\eta}\omega_K(r)\,dr\):
\[
 \begin{split}
 \chi&=\frac{\alpha e^{-i\vartheta}+\beta e^{i\vartheta}}{\sqrt{2\omega_K}},\\
 \chi'&=-i\sqrt{\omega_K/2}(\alpha e^{-i\vartheta}-\beta e^{i\vartheta}).
 \end{split}
\]
These are two algebraic equations defining \(\alpha,\beta\) from the Cauchy pair. Differentiating them and using (1) gives
\[
 v'=\mathcal M v,\qquad v=(\alpha,\beta)^{\mathsf T},\qquad
 \mathcal M=\frac{\omega_K'}{2\omega_K}
       \begin{pmatrix}0&e^{2i\vartheta}\\ e^{-2i\vartheta}&0\end{pmatrix}.
\]
The oscillations in the off-diagonal entries are essential on the long interval. Define the matrix \(\mathcal S\) with zero diagonal, entry
\(\mathcal S_{12}=(\omega_K'/(4i\omega_K^2))e^{2i\vartheta}\), and entry \(\mathcal S_{21}=\overline{\mathcal S_{12}}\). From (4),
\[
 \mathcal S'=\mathcal M+\mathcal R,\qquad
 \|\mathcal S\|+\|\mathcal R\|\le C/(KF),\qquad
                       \|\mathcal M\|\le C .
\]
The derivative remainder consists of differentiation of the scalar prefactor, bounded using \(\omega_K''\) and \((\omega_K')^2\). The choice of large \(T\) ensures \(\|\mathcal S\|\le1/2\). Set \(v=(1+\mathcal S)w\). The exact transformed system is
\[
             w'=(1+\mathcal S)^{-1}(\mathcal M\mathcal S-\mathcal R)w .
\]
The integral of its coefficient norms is bounded by \(C\int_{\eta_K+T}^{\eta_0}(KF)^{-1}d\eta\). On the early part \(F'/F\ge\nu/2\), and integrating the reciprocal exponential gives at most \(C/[KF(\eta_K+T)]\). The remaining fixed compact interval contributes \(O(K^{-1})\). Therefore
\[
          \int_{\eta_K+T}^{\eta_0}\frac{d\eta}{KF}
                        \le C e^{-\nu T}+O(K^{-1}).
\]
Using also the bound on \(\mathcal S\) at the endpoints, Gronwall gives
\[
 \|v(\eta_0)-v(\eta_K+T)\|
             \le C(e^{-\nu T}+K^{-1})\|v(\eta_K+T)\| .           \tag{5}
\]
The constants can be chosen independent of \(T\) large and \(K\) sufficiently large for this fixed \(T\). The same proof for \(\omega_\infty(t)=\sqrt{k^2+\nu^2e^{2\nu t}}\) gives an \(O(e^{-\nu T})\) bound on the change of its coefficients between \(T\) and any later time, or their limiting moduli as \(t\to+\infty\).

The instantaneous negative-frequency occupation of any normalized solution at a given reading is the phase-independent quantity
\[
                 |\beta|^2
               =\frac{|\chi'|^2+\omega^2|\chi|^2}{2\omega}
                                                   -\frac12 .
\]
At the lower endpoint of (5), its limiting value as \(K\to\infty\) is the corresponding Bessel-mode occupation at \(T\). These occupations stay bounded as \(T\to+\infty\) by the exponential comparison estimate just established. Taking \(K\to\infty\) for fixed \(T\) in (5), followed by \(T\to\infty\), therefore reduces the actual slice occupation to the exact exponential-oscillator coefficient.

## Imaginary-order Bessel coefficient

Put \(x=e^{\nu t}>0\), \(\kappa=|k|/\nu>0\). The limiting oscillator equation (3) becomes
\[
                  x^2\chi_{xx}+x\chi_x+(x^2+\kappa^2)\chi=0 .
\]
It is Bessel's equation of order \(-i\kappa\). The small-argument series for \(J_{-i\kappa}\) gives the normalized incoming solution
\[
 \chi_\infty(t)=\frac{2^{-i\kappa}\Gamma(1-i\kappa)}{\sqrt{2|k|}}
                                            J_{-i\kappa}(x).
\]
Indeed its leading factor is \(x^{-i\kappa}/\sqrt{2|k|}\), with matching derivative. This verifies the Wronskian normalization by its horizon limit.

The fixed complex-order large-argument expansions for \(J_{-i\kappa}\) and its derivative give, writing \(A=2^{-i\kappa}\Gamma(1-i\kappa)/\sqrt{2|k|}\),
\[
 \chi_\infty(t)=\frac A{\sqrt{2\pi x}}
     \left[e^{-\pi\kappa/2}e^{i(x-\pi/4)}
                       +e^{\pi\kappa/2}e^{-i(x-\pi/4)}\right]
                                     +O(x^{-3/2}).
\]
The analogous leading derivative follows from the derivative expansion and \(dx/dt=\nu x\), with error \(O(x^{-1/2})\) in \(t\)-derivative. The incoming solution has asymptotic positive oscillator amplitude proportional to \(e^{\pi\kappa/2}\), while the negative amplitude is proportional to \(e^{-\pi\kappa/2}\). Because the late phase \(\int\omega_\infty dt\) equals \(x\) plus a constant and \(O(x^{-1})\), and \(\omega_\infty/x\to\nu\), their asymptotic squared magnitudes are in ratio \(e^{-2\pi\kappa}\). Conservation of the normalized Wronskian yields \(|\alpha_\infty|^2-|\beta_\infty|^2=1\). Thus
\[
                   |\beta_\infty|^2=\frac1{e^{2\pi\kappa}-1}.
\]
The same normalization follows directly from
\(|\Gamma(1-i\kappa)|^2=\pi\kappa/\sinh(\pi\kappa)\). The Bessel series, its differentiated asymptotic expansion and gamma identity are the standard special-function formulas. [Bessel definitions](https://dlmf.nist.gov/10.2) · [Large-argument expansions](https://dlmf.nist.gov/10.17) · [Gamma modulus](https://dlmf.nist.gov/5.4)

Combining this with (5) proves the large transverse-momentum limit at the actual fixed regular slice,
\[
                 \lim_{K\to\infty}|\beta_{k,K}(\eta_0)|^2
                                =\frac1{e^{2\pi|k|/\nu}-1}>0 .   \tag{6}
\]
Any fixed-order regular-slice adiabatic frame whose transformation from the instantaneous oscillator frame tends to the identity in modulus as \(K\to\infty\) has the same occupation limit. For instance the first derivative WKB Cauchy frame changes the derivative by \(-\omega_K'/(2\omega_K)\) times its amplitude, so its normalized coefficient change is \(O(\omega_K^{-1})=O(K^{-1})\) by (4) at the fixed regular slice.

## Consequences for mode counting

With periodic transverse coordinates, there are infinitely many transverse wave numbers tending to infinity. Fix just one nonzero signed longitudinal wave number, for example a negative \(k\) so that the incoming horizon branch is continuous in the null coordinate. Equation (6) gives a strictly positive lower bound on the negative-frequency squared magnitude for all sufficiently large transverse wave numbers in that sequence. Consequently their sum diverges. The off-diagonal Bogoliubov map between the full incoming conformal positive-frequency complex structure on nonzero \(k\) and the regular-slice oscillator complex structure is not Hilbert–Schmidt. The Shale implementability criterion excludes unitary equivalence of these bosonic Fock representations. The longitudinal zero mode, whose horizon indicial structure is different, plays no role in this obstruction. The regular chiral incoming sector alone already contributes the divergent transverse sum.

The limit concerns a minimally coupled free test scalar on the exact smooth positive side of the homogeneous radiation metric. It is a mode-conversion and representation result in the specified reference slicing. It requires no stress-energy backreaction assumption or continuation of the scalar equation beyond the horizon.

## Replay

The companion uses NumPy, SciPy and mpmath. It evaluates the actual conformal coefficients from the homogeneous radiation branch by the positive real Lambert W inverse, verifies the normalized Bessel limit at fixed imaginary orders, and integrates incoming modes at increasing transverse wave number to a common regular slice. With \(a_c=\nu=D=1\), \(\mu=0.4\), and \(\eta_0=-2\), the numerical occupations at \(K=2048\) for \(|k|=0.25,0.5\) are approximately \(0.26377,0.04502\), against the respective limits \(0.26243,0.04517\). The replay checks their normalized Wronskians and a refinement of numerical tolerances. The incoming initial data in the replay start at a finite shifted time of \(-24\). The infinite-time boundary and limiting transverse occupation follow from the analytic Volterra and uniform tail estimates.

~~~sh
python3 -B ch39-radiation-null-horizon-transverse-mixing.py
~~~

Use the optional `--source` argument for the pinned null-geometry manuscript when it is outside the sibling layout.
