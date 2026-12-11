# Scale-invariant proper-time growth in the linear radiation model

Use the homogeneous continuum radiation geometry, its minimally coupled massless scalar reference, and the causal energy constraint with fixed classical radiation normalization. Include fixed local curvature couplings in the convention
\[
 G_{ab}+\alpha E_{R^2,ab}+\beta E_{R_{cd}R^{cd},ab}=\kappa T_{ab},\qquad
 E_{R^2,ab}=2RR_{ab}-\tfrac12g_{ab}R^2
                +2g_{ab}\Box R-2\nabla_a\nabla_b R .
\]
Each \(E\) is the inverse-metric variation of the corresponding curvature action divided by the volume density. Set \(\alpha_{\rm eff}=\alpha+\beta/3\) and \(\mathfrak h=\hbar/(4\pi^2)\). Take the compact nonpositive external variation and regular initial time of the late-growth experiment. The local curvature terms change just one multiplication coefficient of the integrated causal equation. Finite-interval solvability and the growing upper and lower bounds still hold.

In background proper time \(t=A\eta^2/2\), the resulting relative scale-factor perturbation has
\[
 u(t)\asymp t^{-3/4}e^{p_*t},\qquad
 p_*^2\log(p_*/\mu)=\mathcal C,\qquad
 \mathcal C=\frac{24}{\kappa\mathfrak h},
 \qquad
 \mu=\sqrt2 M\exp\!\left(\frac{19}{30}-\gamma_{\rm E}
                            +\frac{144\alpha_{\rm eff}}{\kappa\mathfrak h}\right).
 \tag{1}
\]
The linear scalar curvature variation has the same proper-time exponential and power. Here \(p_*>0\) is unique. Both \(\mu\) and \(p_*\) are invariant under a change of Hadamard scale accompanied by the prescribed shift of the finite coupling.

## The curvature term in the energy constraint

On conformally flat metrics the four-dimensional Gauss–Bonnet and Weyl-squared identities give \(E_{R_{cd}R^{cd}}=E_{R^2}/3\). In the common proper comoving frame the energy component of \(E_{R^2}\) is
\[
 E_{R^2,00}=2RR_{00}+R^2/2+6H\dot R .
\]
The background has \(R=0\), \(H=1/(A\eta^2)\), and \(R_{00}=3H^2\). With \(V=u''+2u'/\eta\), the curvature variation is \(\delta R=6V/(A^2\eta^2)\). Therefore
\[
 \delta(a^4 E_{R^2,00})=36\left(\frac{V}{\eta^2}
              +\eta\left(\frac{V}{\eta^2}\right)'\right)
                  =36(V/\eta)' .
\]
The background value is zero, so variation of the prefactor contributes zero. This calculation uses a proper energy component before multiplying by \(a^4\). The retarded energy variation in the reference prescription is
\[
 E=-\tfrac12 (Z/\eta)'+\frac{\mathfrak h}{60\eta^3}u',
 \qquad
 Z=\frac{\mathfrak h}{2}\big[\mathcal K_T V
                      +(\log(\sqrt2 M A\eta T)+19/30)V\big].
\]
Integrating \(6A^2(\eta u)'+36\alpha_{\rm eff}(V/\eta)'=\kappa(E+S)\) with vanishing incoming data replaces \(Z\) by \(Z+72\alpha_{\rm eff}V/\kappa\). The sign and the Volterra kernel of the remaining integral are unchanged. The multiplication coefficient consequently shifts by \(144\alpha_{\rm eff}/(\kappa\mathfrak h)\). On each regular finite interval this is a bounded additional operator. For global comparison the subtraction length \(T>0\) can still be chosen to make the multiplication coefficient nonnegative. The coefficient of the exponential and the two-sided bounds follow from the same comparisons with this shifted coefficient.

## Scale change and size of the rate

Let \(M\mapsto e^\sigma M\). At fixed metric the conformal Wick variation shifts by \(\mathfrak h\sigma V/2\), and the energy shifts by \(-\mathfrak h\sigma(V/\eta)'/4\). Thus
\[
 \alpha_{\rm eff}\mapsto
 \alpha_{\rm eff}-\frac{\kappa\mathfrak h}{144}\sigma
\]
leaves the entire linearized constraint invariant. This also follows from the trace shift \(-\hbar\sigma\,\Box\,\delta R/(96\pi^2)\) and \(\operatorname{tr}E_{R^2}=6\Box R\). No change of the causal source or incoming data is needed. The same value of \(\mu\) follows directly from (1).

The conformal comparison rate \(k_*\) satisfies
\(\log(A\mu/k_*)+24A^2/(\kappa\mathfrak h k_*^2)=0\). The exponent in proper time is \(p_*=k_*/A\). In terms of the positive real branch of the Lambert function,
\[
 p_*=\sqrt{\frac{2\mathcal C}{W(2\mathcal C/\mu^2)}} .
\]
To see uniqueness and the scale dependence directly, the function \(p\mapsto p^2\log(p/\mu)\) increases strictly for \(p\ge\mu\) and ranges from zero to infinity there. In particular \(p_*>\mu\), and implicit differentiation gives
\[
 \frac{d\log p_*}{d\log\mu}
    =\frac{1}{1+2\log(p_*/\mu)} .
\]
Every positive finite \(\mu\) gives a growing response under the stated source and initial-time conditions. A given proper-frequency range \(0<p\le\Lambda\) contains this rate precisely when \(\mu\le \Lambda\exp(-\mathcal C/\Lambda^2)\). This comparison concerns the full linear equation with its finite curvature terms. Its use at a particular frequency requires the validity range of the specified effective model.

## Replay

The companion checks the variation of the curvature energy in exact rational arithmetic. It also solves the proper-time rate equation at three finite couplings, compares the scale-compensated rates, and checks the frequency-range condition.

~~~sh
python3 -B ch39-radiation-retarded-counterterms.py
~~~

[Sharp radiation growth](https://github.com/the-omega-institute/trureturing-experiments/blob/69f8ea1409ca2d2061b4fcce3cd88080b741bd6a/experiments/quantum-geometry/radiation-retarded-growth/README.md) · [Fixed curvature convention](https://github.com/the-omega-institute/trureturing-experiments/blob/1caccab38a33138400243672bad1e60fc2749231/experiments/quantum-geometry/radiation-log-profile-response/README.md)
