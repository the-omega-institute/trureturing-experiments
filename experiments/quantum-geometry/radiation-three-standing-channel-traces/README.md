# Boundary distributions and weak radial amplitudes of three-standing radiation

For the actual three-standing radiation polynomial in the strict neighborhood after the first mixed transition, the moving outgoing references define square-integrable boundary traces for every fixed bulk input. The linear test of each normalized lower-shift amplitude determines its entire weak radial profile. Every incoming boundary test vanishes for the forward lower-shift family. The traces give a lower bound on the time-resolved total dissipation and leave an explicit positive norm remainder.

[Actual moving quantum references](https://github.com/the-omega-institute/trureturing-experiments/blob/0419af6b8aed7758e1c5bef6b5dda9ca8e6b37aa/experiments/quantum-geometry/radiation-three-standing-moving-loss/README.md) · [Strict outgoing angular and radial measures](https://github.com/the-omega-institute/trureturing-experiments/blob/f75eeba69c3509875e21c9061caca79ffb823ff9/experiments/quantum-geometry/radiation-three-standing-dissipation-profile/README.md)

## The real moving frame and oscillator weight

Use the increasing analytic drift time, with real physical generator \(A(t)\) and lower-shift solution \(u_\delta(t)=U_\delta(t,s)\psi\) for a fixed source and input. Work on a compact strict time interior after \(s\), within the first three-standing transition neighborhood. Let \(W=1+N_1+N_2+N_3\) in the original oscillator chart and \(v_\delta=\sqrt\delta W u_\delta\). The established lower-shift construction gives
\[
 \sup_t\|u_\delta\|\le\|\psi\|,\qquad
 \int\|v_\delta\|^2dt\le C\|\psi\|^2,\qquad
 u_\delta\longrightarrow u(t)=V(t,s)\psi\quad\text{in }L^2_t(H).
 \tag{1}
\]
The time measure \(\mu=-\partial_t\|u\|^2\) is the weak limit of the nonnegative lower-shift dissipation densities on the time interior.

For either pole \(j=o,i\) use a smooth real metaplectic \(M_j(t)\) that maps the longitudinal axis to that normalized radial pole, preserves the odd and even standing-mode subspaces, and has uniformly definite transverse quadratic on the compact interval. The chirped symmetric-pole chart from the moving reference construction has these properties. The proof also applies after a smooth canonical shear that fixes the normalized pole and preserves the standing-mode splitting. Its moving chart has coordinates \(x,\eta,U\), with the pole on \(x\) and two transverse pairs \(U\). Set
\[
 H_j=M_j^* A M_j-iM_j^*M_j',\qquad
 Q_j=M_j^* A' M_j,\qquad W_j=M_j^* W M_j .
\]
The derivative in \(Q_j\) is taken at fixed physical quadratures, and the metaplectic connection in \(H_j\) is real quadratic. Write \(g_j\ne0\) for the coefficient of the longitudinal quartic \(x^3\eta\) in \(H_j\), \(d_j>0\) for the coefficient of \(x^4\) in \(Q_j\), and \(w_j>0\) for the coefficient of \(x^2\) in \(W_j\). The signs are \(g_o>0>g_i\). The angular dissipation theorem states that every forward normalized phase-space measure is on the two antipodal lifts of the outgoing pole. The normalized polynomial \(W^{-1}A'W^{-1}\) therefore acts on \(v_\delta\), in integrated squared norm, by the scalar \(d_o/w_o^2\) up to a vanishing error. This follows by testing the normalized squared error, whose homogeneous symbol vanishes at those two lifts. In particular
\[
 2(d_o/w_o^2)\|v_\delta(t)\|^2dt
                 \ \rightharpoonup\ \mu(dt).
 \tag{2}
\]

For a fixed pole, end \(\sigma=\pm1\), and two-oscillator index \(\boldsymbol n\), denote the moving-frame reference by
\[
 f_j(t,x)=\chi_\sigma(x)r^{-3/2+i\nu_{j,\boldsymbol n}(t)}
   \bigl(\phi_{j,\boldsymbol n}(t)+r^{-1}\psi_{j,\boldsymbol n,\sigma}(t)\bigr),
 \qquad r=|x|,\quad \nu_{j,\boldsymbol n}=-\lambda_{j,\boldsymbol n}/g_j .
\]
Here \(\chi_\sigma\) vanishes near zero and on the opposite end. The eigenvectors and first correction are the actual affine oscillator eigenvectors and corrected tails, including the \(x^2\eta\)-linear-transverse term. The incoming references are constructed using the reversed generator, which gives the same cancellation equations for the original \(H_i-i\partial_t\) after reversing time. All fixed transverse seminorms are bounded in time. The reference is Hilbert-continuous and \(F_j=(H_j-i\partial_t)f_j\) is Hilbert-continuous. Define the physical boundary distribution by
\[
 B_{j,\boldsymbol n,\sigma}
 =\langle M_j F_j,u\rangle
                -i\partial_t\langle M_j f_j,u\rangle .
 \tag{3}
\]
The inner product is antilinear in its first slot. The combined residual in this definition is Hilbert-valued in the real moving frame, with no separate assumption on the physical time derivative of \(M_j f_j\).

## The normalized cutoff test

Let \(c(t,z)\) be smooth with compact support in \(z\ge0\), equal to one near zero, or a smooth test of compact support in the interior \(z>0\). The adjusted statements below hold for either constant value \(c(t,0)\in\{0,1\}\). Put \(z=\delta x^2\). Test the forward shifted equation against \(M_j c f_j\). The upper-shift generator on the test slot is \(H_j+i\delta Q_j+O(\delta^2)\) in these same real coordinates, with a degree-four polynomial remainder. The combined moving-frame test residual is \(cF_j+E_{j,\delta}\), where
\[
 E_{j,\delta}=[H_j,c]f_j+i\delta Q_j(c f_j)-i c_t f_j
                                  +\delta^2 E_\delta^w(c f_j).
\]
For the time derivatives here \(x\) is held fixed in the real moving chart. Equation (1) and dominated convergence give, in distributions,
\[
 c(t,0) B_{j,\boldsymbol n,\sigma}
     =-\lim_{\delta\downarrow0}
       \langle (\sqrt\delta W_j)^{-1}E_{j,\delta},
                              M_j^*v_\delta\rangle .
 \tag{4}
\]
The formula follows by differentiating the scalar test pairing. At each positive shift the test is Schwartz and smooth in time, so the Hilbert triple product rule applies.

The normalized test has the following leading term, uniformly on the compact time interval:
\[
 (\sqrt\delta W_j)^{-1}E_{j,\delta}
 =\frac{i\sqrt\delta}{w_j}\chi_\sigma(x) r^{1/2+i\nu_{j,\boldsymbol n}}
           (d_j c-2g_j c_z)(t,\delta x^2)\phi_{j,\boldsymbol n}
       +o_H(1) .
 \tag{5}
\]
Indeed, the pure derivative \(g_j(x^3\eta)^w=g_j(x^3D_x-3ix^2/2)\) contributes \(-2i\delta g_jx^4 c_z\) in the commutator. The pure quartic of \(Q_j\) contributes \(+i\delta d_j x^4c\). Both act on the leading amplitude. The \(x^2\eta A_1(U)\) term has one less longitudinal increment after differentiation and contributes only to the normalized remainder. All derivative-containing terms other than \(g_j x^3D_x\) have increment at most one by the frozen raising-term enumeration, which remains valid after the quadratic connection. In the Weyl expansion normal reordering preserves the increment \(a-b\) of \(x^a D_x^b\). On the support of \(c_z\) the radius is comparable to \(\delta^{-1/2}\) and every derivative of \(c(t,\delta x^2)\) of order \(k>0\) costs \(O(r^{-k})\). Thus a commutator term of increment at most one contributes \(O(r^{-1/2})\) in transverse norm on that shell before normalization. The \(r^{-1}\) reference correction in the principal commutator also gives this bound, since \(\delta r^2=O(1)\) there.

For the upper shift the only increment-four term is the displayed pure quartic. The remaining increment at most three gives an error bounded by \(C\delta r^{3/2}\) on \(r\le C\delta^{-1/2}\), including the first inverse-radius correction to the pure quartic. The degree-four Taylor remainder is bounded by \(C\delta^2 r^{5/2}\) on the same region. Derivatives of the radial test in time give a term \(O(r^{-3/2})\) on a comparable shell. Apply \(\sqrt\delta W_j\) to the proposed leading term in (5). Its \(w_jx^2\) multiplication supplies exactly the required two leading terms. Every remaining monomial in the weight has increment at most one and gives \(C\delta r^{3/2}\) or smaller, including cutoff derivatives. For all remainder vectors use the dual estimate
\[
 \|W_j^{-1}h\|\le C\|\langle x\rangle^{-2}h\|.
\]
It follows from \(\|\langle x\rangle^2 W_j^{-1}\|\le C\), because linear symplectic covariance and the quadratic oscillator estimates give the uniform graph equivalence with the oscillator in the moving chart. The squared error after division by \(\sqrt\delta\) from the first power is bounded by \(C\delta(1+|\log\delta|)\). The Taylor remainder contributes \(C\delta^2\) and the shell terms also tend to zero, since \(r\) on the shell is comparable to \(\delta^{-1/2}\). At fixed bounded \(r\) all error terms are \(O(\delta)\). This proves (5) as a Hilbert-norm statement for each fixed channel.

## Vanishing incoming distribution and outgoing weak profiles

For \(j=i\) the vector in (5) is asymptotically angularly localized at the incoming lift in fixed physical quadratures. In the \(M_i\) chart its norm is bounded, the mass on bounded \(x\) tends to zero, the transverse second moments remain bounded, and the integrated squared longitudinal momentum norm is \(O(\delta(1+|\log\delta|))\) by differentiating \(r^{1/2+i\nu}\) and its radial test. Husimi smoothing adds bounded second moments. These properties force every positive angular limit to lie at the indicated pole. Equivalently choose a smooth order-zero angular separator which equals one near the incoming directions and zero near the outgoing directions. The separator kills \(v_\delta\) asymptotically by the forward angular theorem and acts as the identity asymptotically on \(M_i\) applied to (5). For the second assertion metaplectic covariance pulls the separator to the real \(M_i\) chart and the preceding fixed normal moment and escaping position bounds evaluate its squared error there. Moving bounded-phase remainders are compact and vanish on the weak-null sequences in integrated norm. Transfer the separator in (4) to obtain \(B_{i,\boldsymbol n,\sigma}=0\).

For \(j=o\), on the end \(x=\sigma\sqrt{z/\delta}\) set
\[
 b_{\delta,\boldsymbol n,\sigma}(t,z)
 = (2\sqrt{\delta z})^{-1/2}|x|^{-i\nu_{o,\boldsymbol n}(t)}
      \langle\phi_{o,\boldsymbol n}(t),M_o(t)^*v_\delta(t,x)\rangle_\perp .
 \tag{6}
\]
At each time the phases, the transverse orthonormal expansion, and the radial half-density give a unitary transformation of \(v_\delta\) to the countable family of radial amplitudes. They form a bounded family in \(L^2(dt\,dz;\ell^2)\) on compact interiors by (1). Take any weak subsequential limit \(b\). In these coordinates the test (5) converges strongly in the same time-radial Hilbert norm to \(i(d_o c-2g_oc_z)/(\sqrt2 w_o)\) in its single channel, because \(\sqrt\delta r^{1/2}(2\sqrt{\delta z})^{-1/2}=1/\sqrt2\) and \(\chi_\sigma\to1\) on \(z>0\). From (4) and antilinearity we obtain in distributions
\[
 c(t,0) B_{o,\boldsymbol n,\sigma}(t)
 =\frac{i}{\sqrt2 w_o(t)}
              \int_0^\infty(d_o c-2g_o c_z)(t,z)b_{\boldsymbol n,\sigma}(t,z)\,dz .
 \tag{7}
\]
Use interior tests to conclude \(2g_o\partial_z b+d_o b=0\) distributionally on \((0,\infty)\) for almost every time. One can use a countable dense set of smooth radial tests and then all compact smooth time tests to obtain the same full-measure set. Multiplication by the exponential integrating factor therefore gives \(b_{\boldsymbol n,\sigma}(t,z)=C_{\boldsymbol n,\sigma}(t)e^{-d_o z/(2g_o)}\). Inserting a cutoff equal to one near zero into (7) and integrating by parts gives
\[
 \boxed{\displaystyle
 b_{\boldsymbol n,\sigma}(t,z)
 =\frac{w_o(t)}{i\sqrt2\,g_o(t)}
         B_{o,\boldsymbol n,\sigma}(t)\,e^{-d_o(t)z/(2g_o(t))}.}
 \tag{8}
\]
This determines every weak subsequential limit, and gives the full weak profile limit. The argument uses linear reference tests and applies to the actual \(x^2\eta A_1\) term even though it does not commute with finite transverse projections.

For a nonnegative compact smooth time weight, weak lower semicontinuity in the all-channel Hilbert space, with weight \(2d_o/w_o^2\), gives from (2) and (8)
\[
 \boxed{\displaystyle
   \left(\sum_{\boldsymbol n,\sigma}
         \frac{|B_{o,\boldsymbol n,\sigma}(t)|^2}{g_o(t)}\right)dt
         \ \le\ \mu(dt).}
 \tag{9}
\]
Thus the boundary traces are locally square integrable and their flux has the exact weak-profile normalization. The difference in (9) is precisely the possible loss of weighted norm in the weak profile limit. Identifying it as zero requires a strong compactness or another norm comparison. Time reversal applies the same argument to the original incoming pole with speed \(|g_i|\).

## Replay

Run the accompanying standard-library Python script. It enumerates the longitudinal increments of all 35 degree combinations, checks the normalized annular error powers with rational arithmetic, and verifies 160 exact normalization identities for the exponential test integrals and flux. The actual trace existence and weak convergence use the estimates above and the pinned three-standing coefficients and moving references.
