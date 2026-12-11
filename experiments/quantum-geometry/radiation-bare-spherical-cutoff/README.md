# Bare spherical cutoff on the charged LRS radiation background

## Statement and preparation hypotheses

Fix the expanding prescribed LRS Bianchi I geometry with metric
\(-dt^2+b^2dX_1^2+a^2(dX_2^2+dX_3^2)\), \(v=ba^2\) and positive constants
\(S=v(H_b-H_a),\kappa,A,v_*,a_*,\hbar\). Radiation has density
\(A v^{-4/3}/(3\kappa)\) and the homogeneous scalar has conserved
\(J=v\dot\varphi\ne0\) and density \(J^2/(2v^2)\). The endpoint is \(v=0,t=0\).
For the fixed minimally coupled test mass \(\mu\ge0\), define
\[
 L=\sqrt{S^2+3\kappa J^2/2},\quad
 \ell=\frac23(1-S/L)=\frac{\kappa J^2}{L(L+S)},
 \quad 0<\ell\le 1/12,\quad r=1-\ell/2 .
\]
At \(x=v/v_*\le1\), the background obeys
\[
 y=\dot v=\sqrt{L^2+Av_*^{2/3}x^{2/3}},\quad g=(y+L)/(2L),\quad
 f=g^{S/L},\quad c=a_*/f(1),\quad a=c x^{\ell/2}f,\quad b=v_*x/a^2 .
\]
The fixed-volume preparation time \(t_*(J)=\int_0^{v_*}dv/y\) depends on \(J\).

Use coordinate periods \(2\pi\) and retain the signed integer vectors
\(0<|n|\le R\), \(R\ge2\). For each pair \(\{n,-n\}\) use two independent
real modes of coordinate mean square one (cosine and sine), with the
per-mode oscillator and \(\hbar\) normalization of #3027. This convention
counts each signed integer vector once. The observable is the sum of these
spatially averaged per-mode bare ratios. Write \(h=|n_1|\),
\(K=(n_2^2+n_3^2)^{1/2}\),
\(\Omega^2=h^2/b^2+K^2/a^2+\mu^2\), \(\Pi=v\dot\chi\).
Each mode solves the test KG equation with
\[
 \chi_*=(2v_*\Omega_*)^{-1/2},\qquad
 \Pi_*=-i v_*\Omega_*\chi_* .
\]
All physical data other than \(J\) and the mode index are fixed. Take the
endpoint at each fixed finite \(R,J\) before sending \(R\to\infty\).

Let \(m_{\rm ax}=\hbar\kappa/[\pi(L+S)]\) and let \(\mathscr S_R\) denote
the endpoint summed bare ratio against the homogeneous charge stress,
in either the comoving energy or the longitudinal affine-null component.
With \(\alpha=\ell/r\le2/23\),
\[
 \frac{\mathscr S_R}{m_{\rm ax}}=
 \frac{4\pi}{3}R^3+\frac{\pi r}{\ell}R^2+
 O\left(R^{2+\alpha}\log^2(2+R)+\frac{R^{9/5}}{\ell}\right).
 \tag{1}
\]
The constants in this estimate are independent of \(R\ge2\) and
\(0<\ell\le1/12\). The relative error against the sum of the two positive
leading terms is uniformly \(O(R^{-21/23}\log^2(2+R)+R^{-1/5})\).
The cubic and planar terms are leading equivalents of their respective
sectors. At fixed \(\ell\) the cubic-sector error bound can exceed \(R^2\).
For every sequence \(R\to\infty\) in range,
\[
 \begin{array}{ll}
 \ell R\to\infty:&\mathscr S_R/(m_{\rm ax}R^3)\to4\pi/3,\\
 \ell R\to d\in(0,\infty):&
 \mathscr S_R/(m_{\rm ax}R^3)\to4\pi/3+\pi/d,\\
 \ell R\to0:&\ell\mathscr S_R/(m_{\rm ax}R^2)\to\pi .
 \end{array}
\]
These are equivalents for growing cutoffs. At each fixed nonzero charge
the full endpoint bare mode sum diverges.

For fixed \(J\) in range and \(0<t\le t_*(J)\), the instantaneous comoving
bare sum satisfies
\[
 \lim_{R\to\infty}\frac{\mathscr S_R^{\rm inst}(t,J)}
 {m_{\rm ax}R^4}
 =\frac{\pi v(t)}{\ell L}\int_{|z|\le1}
 \sqrt{z_1^2/b(t)^2+(z_2^2+z_3^2)/a(t)^2}\,d^3z>0 .
 \tag{2}
\]
It follows that the endpoint approximation fails uniformly over the
cutoffs at fixed charge. This claim concerns the prescribed bare
coordinate cutoff and the endpoint-first subtraction described below.

## Exact oscillator and endpoint ratio

Put
\[
 P=hc^2/L,\quad Q=Kv_* /(Lc),\quad U=\mu v_*/L,\quad
 x_0=\max(1,Q)^{-1/r},\quad p=P x_0^\ell,\quad
 T=\log(x/x_0)-3\log g,\quad u=\sqrt L\chi .
\]
Differentiation gives \(d\log g/d\log x=(y-L)/(3y)\), hence
\(dT/d\log x=L/y\) and \(dT/dt=L/v\). The KG equation
\(\dot\Pi=-v\Omega^2\chi\) becomes
\[
 u''+w^2 u=0,\quad
 w^2=(v\Omega/L)^2=P^2x^{2\ell}f^4+Q^2x^{2r}f^{-2}+U^2x^2,\quad
 (u,u')_*=(1,-iw_*)/\sqrt{2w_*}.
\]
Primes denote \(T\) derivatives. The unit current
\(i(\bar u u'-\bar u'u)=1\) is conserved. Using
\(S/L=1-3\ell/2\), \(x=x_0e^Tg^3\) and \(\beta=\min(1,Q)\) yields
\[
 w^2=g^4(p^2e^{2\ell T}+\beta^2 e^{2rT})
       +U^2x_0^2e^{2T}g^6.\tag{3}
\]
Because \(S\le L\le8S/7\), \(c,y/L,g,f\) and their reciprocals have
uniform bounds, as do their first two logarithmic derivatives in \(x\).
In particular \(g-1=O(x^{2/3})=O(x_0^{2/3}e^{2T/3})\).
Differentiating the nonnegative terms of \(w^2\) twice gives
\(|w'|+|w''|\le Cw\), since \(D_T=(y/L)D_{\log x}\).

For each fixed finite mode and fixed \(\ell>0\), \(w^2\) decays
exponentially at the past end. In the free affine basis \((1,T)\),
variation of constants has integrable coefficient norm
\(O((1+T^2)w^2)\). Its coefficient limit has exponentially small
polynomially weighted tails, so \(u=C_0+DT+o(1)\), \(u'=D+o(1)\).
The limiting coefficient map is invertible by the integrable matrix
equation, and defines a real solution \(F\) with affine data \((1,0)\).
The conserved Wronskian gives \(D=Fu'-F'u\).
Since \(v=Lt(1+O(t^{2/3}))\), \(D=\sqrt L B\) with
\(B=\lim_{t\downarrow0}t\dot\chi\). The current also gives
\(i(\bar C_0 D-\bar D C_0)=1\).

The averaged vacuum kinetic energy is
\(\hbar |B|^2/(2t^2)(1+o(1))\).
The spatial gradient squares are of orders
\(O(t^{-2+2\ell}(1+|\log t|)^2)\) and
\(O(t^{-\ell}(1+|\log t|)^2)\), and the mass term is
\(O((1+|\log t|)^2)\). Multiplication by \(t^2\) sends all three to zero.
For a longitudinal affine-null vector with \(dt/d\xi=b^{-1}\),
the corresponding gradient and kinetic squares have an additional
factor \(b^{-2}\). The averaged cross term vanishes by periodicity.
Consequently both endpoint ratios are
\(m=\hbar L^2|B|^2/J^2\), and
\[
 M=m/m_{\rm ax}=\pi|D|^2/\ell.\tag{4}
\]
Linearity of the finite sum now identifies \(\mathscr S_R/m_{\rm ax}\)
with \(\sum M\).

## Large longitudinal parameter

We give the quantitative R116 estimate used in #3027. The local
conjugate WKB basis is
\(a_w\exp(\mp i\int w\,dT)\), \(a_w=(2w)^{-1/2}\).
Its state determinant has unit modulus. Each residual equals
\(a_w''/a_w\) times the trial wave, so the induced coefficient norm
is bounded by \(C(|w''|/w^2+|w'|^2/w^3)\le C/w\).
The initial instantaneous state differs from the positive column in
coefficient norm by \(O(1/w_*)\) up to phase. For \(Q>1\), use
\(\sigma=\log(x/x_0)\ge0\) on \([x_0,1]\).
There \(w\ge c_1\max(p,e^{r\sigma})\) and \(dT\le d\sigma\).
For \(p\ge1\),
\[
 \int_{T(x_0)}^{T_*}\!rac{dT}{w}
 \le C\int_0^\infty\frac{d\sigma}{\max(p,e^{r\sigma})}
 = C(1+\log p)/(rp).
\]
For \(Q\le1\), \(x_0=1\) and the integral is zero.
In both cases \(w_*\gtrsim p\). Gronwall gives a positive WKB column
plus coefficient error \(O((1+\log p)/p)\) at the split for large \(p\).

On \(0<x\le x_0\), define \(d\eta=dt/b\) with \(\eta(0)=0\)
and \(\psi=a\chi\). For \(h>0\), let \(P_0=L/c^2\),
\(F_g=(y/L)f^{-2}\), \(s=\log x\). Then
\[
 D_\eta=P_0x^{-\ell}F_gD_s,\quad
 \eta=P_0^{-1}x^\ell E/\ell,\quad
 E=\ell x^{-\ell}\int_0^x z^{\ell-1}F_g(z)^{-1}dz.
\]
Uniformly, \(E\asymp1\) and
\(E-1=O(\ell x^{2/3}/(\ell+2/3))\) by integration of
\(F_g^{-1}-1=O(x^{2/3})\). Denote \(m_f=D_s\log f,n_g=D_s\log F_g\).
Direct differentiation gives
\[
 \frac{a_{\eta\eta}}a=P_0^2x^{-2\ell}F_g^2
 \left[-\ell^2/4+D_sm_f+m_f^2+n_g(\ell/2+m_f)\right].
\]
The three logarithmic derivative quantities
\(m_f,D_sm_f,n_g\) are \(O(x^{2/3})\). Cancellation of the
\(-\ell^2/4\) contribution against \(1/(4\eta^2)\) leaves
\(\left|a_{\eta\eta}/a+1/(4\eta^2)\right|\le Cx^{2/3-2\ell}\).
The equation for \(\psi\) is
\[
 \psi_{\eta\eta}+(h^2+1/(4\eta^2)+\mathcal R)\psi=0,\quad
 \mathcal R=K^2b^2/a^2+\mu^2b^2-(a_{\eta\eta}/a+1/(4\eta^2)).
\]
The three contributions integrated in \(d\eta\) have powers
\(x^{2/3-\ell-1}\), \(K^2x^{2r-\ell-1}\), \(\mu^2x^{2-\ell-1}\).
Their denominators \(2/3-\ell,2r-\ell,2-\ell\) stay positive
uniformly. As \(Qx_0^r\le1\) and \(Ux_0\le C\),
\[
 h^{-1}\int_0^{\eta(x_0)}|\mathcal R|d\eta
 \le C/h+(C/P)(Q^2x_0^{2r-\ell}+U^2x_0^{2-\ell})
 \le C/h+C/p .
\]

In \(z=h\eta\), the rescaled state \(W=\sqrt h\,\psi\) has
unit-current Hankel columns \(G_-=(\sqrt\pi/2)\sqrt z H_0^{(2)}(z)\),
\(G_+=\overline{G_-}\) for the unperturbed equation. They have
bounded values on \(z>0\) (small-argument \(\sqrt z\log z\) and
large-argument constant amplitude), and a constant determinant.
Variation of constants therefore costs integrated norm
\(\le C h^{-1}\int|\mathcal R|d\eta\) and gives limiting
coefficients \(d_-,d_+\) at zero.
With \(w_L=h a^2/L\), the exact matching state is
\[
 W=\sqrt{w_L}u,\qquad W_z=w_L^{-1/2}(u'+(\log a)'u).
\]
At \(x_0\), \(w_L\asymp p\), \(w/w_L=1+O(p^{-2})\),
\((\log a)'\) is bounded, and \(z=pE(x_0)/\ell\gtrsim p\).
The large-argument Hankel derivative and value asymptotics give
coefficients \((1,0)+O((1+\log p)/p)\) up to phase at the match.
Since \(p\le Ch\), the preceding integral is small uniformly for
large \(p\). At the endpoint \(a/\sqrt\eta\to\sqrt{L\ell}\),
\(\log z=\ell\log t+O(1)\). The Hankel logarithm gives
\(D=-i\sqrt{\ell/\pi}(d_--d_+)\); the affine asymptotic already
proved identifies the coefficient of \(\log t\) by division by
\(\log t\), using convergence of the Hankel coefficients.
Thus for some fixed \(p_B\ge1\) and all \(p\ge p_B\),
\[
 |M-1|\le C((1+\log p)/p+1/h).\tag{5}
\]
This proof applies throughout the stated range including fixed charge.

## Bounded longitudinal parameter

For \(0\le p\le p_B\), use \(\lambda=p/\ell\),
\(N=(1+\lambda)^{-1/2}\) and \(T_c=\min(0,T_*)\).
The regular solution for \(q_L=p^2e^{2\ell T}\) is
\(F_L=J_0(\lambda e^{\ell T})\), including \(p=0\).
The standard Bessel estimates
\(|J_0(z)|+|J_1(z)|\le C(1+z)^{-1/2}\) for \(z\ge0\)
follow from the convergent power series on a compact interval and
large-argument expansions. Since
\((F_L'^2+q_L F_L^2)'=q_L'F_L^2\ge0\),
at \(T\le0\) one has
\(|F_L'|\le CpN\), \(|F_L|\le CN(1+p|T|)\).
The retarded Green kernel for \(q_L\) has
\(G(s,s)=0,\partial_TG(s,s)=1\). It solves the same oscillator in
the source variable with terminal derivative of modulus one.
Backward energy then yields \(|G(T,s)|\le T-s\). Integration
in the target variable gives
\(|\partial_TG(T,s)|\le 1+p_B^2(T-s)^2/2\) for \(s\le T\le0\).
By (3), \(V=w^2-q_L=O(e^{2s/3})\) on \(s\le T_c\); here
\(2r\ge23/12\) and \(x_0\le1\).
The regular solution satisfies
\[
 F(T)=F_L(T)-\int_{-\infty}^T G(T,s)V(s)F(s)\,ds.
\]
The affine past condition justifies this equation by taking the initial
time to \(-\infty\) at fixed mode. Equivalently its Volterra solution
has the regular affine past data. Divide by \(1+|T|\) and apply
Gronwall with majorant \(C(1+|s|)^2 e^{2s/3}\), since
\((T-s)(1+|s|)/(1+|T|)\le(1+|s|)^2\).
It follows that \(|F(T)|\le CN(1+|T|)\). The derivative kernel
bound and integrability of its polynomial majorant yield
\(|F'(T_c)|\le CN\). Also \(T_*\ge-3\log g_*\), so
\(|F(T_c)|\le CN\).

If \(T_c=T_*\), the nonzero lattice gap with fixed preparation
geometry gives \(0<c_0\le w_*\le C\) (the upper bound follows
from (3) and \(p\le p_B\)). The exact instantaneous state has
bounded norm. If \(T_*>0\), then \(Q>1\),
\(w\ge e^{rT}\) on \([0,T_*]\), \(1\le w(0)\le C\) and
\(\int_0^{T_*}w^{-1}dT\le1/r\). The WKB coefficient estimate
gives \(|u(0)|+|u'(0)|\le C\).
In both cases the Wronskian in (4) gives
\[
 |D|\le CN,\qquad M\le C/(\ell+p).\tag{6}
\]
The argument includes pure transverse modes and all nonzero lattice
vectors of bounded \(p\). It neither assumes \(P\ge1\) nor replaces
the phase \(p/\ell\) by a limiting value.

## Transverse plane

For \(h=0\) and sufficiently large \(K\), \(Q>1\),
\(x_0=Q^{-1/r}\), and \(w_0=e^{rT}\). Set
\[
 F_0=J_0(e^{rT}/r),\qquad
 H=\frac{\sqrt\pi}{2\sqrt r}H_0^{(2)}(e^{rT}/r).
\]
These solve the pure transverse oscillator. The Bessel Wronskian
gives current one for \(H\); its small-argument expansion yields
\(H'(-\infty)=-i\sqrt{r/\pi}\).
By (3),
\[
 |w^2-w_0^2|\le
 C(x_0^{2/3}e^{(2r+2/3)T}+x_0^2e^{2T}).\tag{7}
\]
Here \(r\in[23/24,1)\). On \(T\le0\) the free regular
Volterra equation has kernel \((T-s)w^2(s)\) bounded by a uniformly
integrable majorant \((-s)w^2(s)\). Gronwall bounds \(F,F_0\)
uniformly. Subtracting the equations, the forcing has supremum
\(\le C\int_{-\infty}^0(-s)|w^2-w_0^2|ds=O(x_0^{2/3})\).
Gronwall and differentiation give
\((F,F')(0)=(F_0,F_0')(0)+O(x_0^{2/3})\).

For the future comparison let \(Z=\frac14\log(1/x_0)\).
For large \(K\), uniformly \(0<Z<T_*=\log(1/x_0)-3\log g_*\).
The WKB integral on \([Z,T_*]\) and initial mismatch are
\(O(e^{-rZ})\); the pure model's large-argument expansion
gives the same error for \(H\) in its positive WKB basis.
Match phases at \(Z\). In the state norm
\(w_0^{1/2}|u|+w_0^{-1/2}|u'|\) the exact WKB column differs from
the pure WKB column by
\(O(e^{-rZ}+|w^2/w_0^2-1|(Z))\), by bounded logarithmic
derivatives and the amplitude and phase derivatives of the columns.
The Hankel state matrix and its inverse have uniformly bounded norm
in these scaled coordinates. Evolving in \((H,\bar H)\) on
\([0,Z]\), the coefficient norm is \(\le C|w^2-w_0^2|e^{-rT}\)
since \(|H|\le Ce^{-rT/2}\). Its integral is bounded by
\[
 C(x_0^{2/3}e^{(r+2/3)Z}+x_0^2e^{(2-r)Z}).
\]
All exponents of \(x_0\) in the bounds are positive uniformly.
The WKB term has exponent \(r/4\ge23/96\). The relative
frequency error at \(Z\) has exponents
\(1/2,2-(2-2r)/4\ge95/48\) for the second.
The transfer integral has exponents
\(2/3-(r+2/3)/4\ge1/4\) and
\(2-(2-r)/4\ge167/96\). Each exceeds \(1/5\).
Hence the propagated state at zero equals \((H,H')(0)\) up to a
unit phase and \(O(x_0^{1/5})\) in absolute norm there. Combining
with the regular state and its conserved Wronskian,
\[
 |D|^2=r/\pi+O(x_0^{1/5}),\qquad
 M=r/\ell+O(K^{-1/5}/\ell).\tag{8}
\]
Indeed \(Q\asymp K\) uniformly and \(r\le1\) gives
\(x_0^{1/5}=Q^{-1/(5r)}\le CK^{-1/5}\) for large \(K\).
For the remaining bounded nonzero lattice \(K\), (6) gives
the same estimate after increasing the constant. This proof covers
\(P=0\) directly.

## Uniform sum

On the nonzero lattice with \(h\ge1\), \(K\le R\),
\(c_1 h R^{-\alpha}\le p\le C h\) because \(Q\asymp K\) when
\(K>0\), and \(p=P\max(1,Q)^{-\alpha}\). Combine (5), (6)
to bound \(|M-1|\le C R^\alpha\log(2+R)/h\).
For bounded \(p>0\), use \(1+C/(\ell+p)\le C'/p\).
There are two slices at \(|n_1|=h\), each with \(O(R^2)\)
integer points. The harmonic sum gives
\[
 \sum_{h>0}|M-1|\le C R^{2+\alpha}\log^2(2+R).
\]
Unit lattice cells enclose balls between radii \(R-\sqrt d/2\)
and \(R+\sqrt d/2\), giving counts
\(4\pi R^3/3+O(R^2)\) in the off-plane sector after deleting the
plane, and \(\pi R^2+O(R)\) on the plane after deleting the origin.
The dyadic annuli \(2^j\le K<2^{j+1}\) have \(O(2^{2j})\)
points. Their weighted count in (8) is
\(\sum_{K\le R}K^{-1/5}=O(R^{9/5})\) over the plane.
Equation (1) follows. The off-plane relative bound is
\(O(R^{-1+\alpha}\log^2(2+R))\) and the plane relative bound is
\(O(R^{-1/5})\), since \(r\ge23/24\). Dividing by the sum of
the two leading terms gives the asserted uniform relative estimate.
For finite or zero limiting \(\ell R\), \(\ell\to0\) and
\(r\to1\); dividing (1) by the corresponding normalization yields
the three crossover limits.

## Positive-time bare obstruction

For the same state and comoving component at positive time, the exact
normalized per-mode ratio is
\[
 M_{\rm inst}=\frac{\pi}{\ell}(|u'|^2+w^2|u|^2).
\]
The unit current implies \(2|u'||u|\ge1\), hence the quantity in
parentheses is at least \(w\).
On the compact time interval \([t,t_*]\) at fixed \(J\),
\(w\asymp_{t,J}|n|\) for \(|n|\ge1\).
The WKB integral over that interval (whose length in \(T\) is
\(\int_t^{t_*}L/v\,dt\), independent of the mode's translated
clock) is \(O_{t,J}(|n|^{-1})\), and so is the initial mismatch.
The positive WKB column has exact energy
\(w+(w'/w)^2/(8w)\). Its scaled state norm is bounded uniformly.
A coefficient error of order \(|n|^{-1}\) changes that energy by
\(O_{t,J}(1)\), via the cross term and squared error. For the mass
correction, rationalizing the square root gives
\(w=(v/L)\sqrt{h^2/b^2+K^2/a^2}+O_{t,J}(|n|^{-1})\).
Summing the energy error costs \(O_{t,J}(R^3)\).
The homogeneous part divided by \(R^4\) is the Riemann sum
on the lattice of mesh \(1/R\) of a continuous function times the
indicator of the unit ball. The sphere boundary has measure zero,
so the limit is (2). The integrand is positive away from the origin.

For any sequence \(0<t_j\le t_*\), \(t_j\downarrow0\) at fixed
charge, choose increasing \(R_j\ge j\) large enough that
\(\mathscr S_{R_j}^{\rm inst}/(m_{\rm ax}R_j^3)>j\); (2) ensures
such a choice at each \(t_j\). Equation (1) gives
\(\mathscr S_{R_j}/(m_{\rm ax}R_j^3)\to4\pi/3\).
At fixed positive time and charge, any subtraction of the endpoint
expression of (1), including its entire exact endpoint sum, leaves
the positive quartic leading equivalent (2).

## Relation to #3027 and scope

The pinned #3027 head 67154a938e987fdcaaa2d8399062e5cb9cc0c787
uses the same geometry, oscillator, instantaneous state, endpoint order
and per-mode ratios. Its joint limit has \(J\to0,h\to\infty\).
The quantitative axis estimate is justified for fixed charge by
(5), rather than by taking a joint limit as a uniform bound.
Its deep theorem requires \(P\ge1\), so \(h=0\) needs (8).
The critical phase is retained in #3027. Equation (6) controls it
without a phase average. #3027's 12 lattice fixtures have \(Q>1\),
\(P\ge1\), and \(S=\kappa=A=v_*=a_*=\hbar=1,\mu=1/5\).
The proof here uses all fixed positive data and \(\mu\ge0\).
The coordinate-sphere cutoff, common per-mode normalization, and
unit-current state prescription are essential hypotheses.
The homogeneous mode, zero charge, a mode-dependent preparation slice,
covariantly renormalized stress, an arbitrary Hadamard subtraction
and backreaction are outside this theorem. A different normalization
of the spatial action or a change of the cutoff region requires
corresponding changes in the constants. The finite-time claim is for
the comoving observable, and the endpoint claim covers both specified
components.

Source records: [directional model and normalization](../radiation-charged-joint-directional/README.md).
The proof uses standard [Bessel Wronskians](https://dlmf.nist.gov/10.5),
[power series](https://dlmf.nist.gov/10.8), and
[large-argument expansions](https://dlmf.nist.gov/10.17).

## Reproduce

Run `python3 -IB replay.py` in this directory (Python standard library
and GNU/Linux libm). The script checks rational identities,
lattice counting and the matching exponents exactly. It prints
finite lattice diagnostics for normalized fixture data, including
endpoint off-plane and plane values and the exact-slice energy sum.
Floating-point RK4, finite past cutoff, and their sensitivity checks
are diagnostic calculations. The analytic proof supplies the infinite
past limit and uniform asymptotics.

The [moving-cutoff estimate](moving-cutoff.md) gives a joint scaling regime in which the bare sums approach these endpoint sums.

For \(Rx^\ell/\ell\) in a compact positive interval, the
[critical Hankel profile](critical-cutoff.md) describes the bare comoving sum
and controls the error from retaining the exact transverse endpoint.

The [slowly diverging Hankel profile](slow-hankel.md) extends this window.
The [longitudinal affine-null transfer](affine-null.md) derives the exact
affine map and conditional moving-null estimates, including the nested
limits, using the same prepared model and cutoff.

The [oblique affine-null transfer](oblique-null.md) gives angle-uniform
conditional estimates and two witnesses with degenerating longitudinal
momentum. Its exact replay is oblique-check.py.

The [intermediate oblique regime](intermediate-oblique.md) derives the
scaling threshold for longitudinal momentum that vanishes along a ray
sequence. Its exact arithmetic replay is intermediate-oblique-check.py.

The [joint weak-charge borderline](oblique-borderline.md) gives the sharp
divergence criterion for the oblique balance and the mixed limit at a
positive finite Hankel argument. Its exact arithmetic replay is
oblique-borderline-check.py.

The [compact finite-Hankel remainder](oblique-compact-remainder.md)
bounds the error on compact affine-label intervals inside the exact
finite-cutoff domain. The arithmetic replay checks the exponents and
dependence on the charge-radius product.

The [matched-ratio finite difference](oblique-compact-monotonicity.md)
quantifies the decrease at fixed preparation and exact common slices
when the finite-cutoff error is smaller than the limiting difference.

The [full affine-weight difference](oblique-affine-weight-difference.md)
uses the same exact labels to quantify the increase in full weight
under an explicit finite-cutoff separation.
