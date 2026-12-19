# Completeness of the four-standing incoming well channels

For the actual four-standing precritical quartic Weyl model, the kernel of the forward weak endpoint consists exactly of the two known incoming oscillator families. Write \(U(t,t_0)\) for the strict precritical propagator, \(T=\operatorname{s-lim}_{t\uparrow c} U(t_0,t)\) for the adjoint endpoint isometry, and \(P_{\rm out}\) for the fixed-source projection onto the sum of the two moving-well families. Then
\[
                              \ker T^*=\operatorname{ran}P_{\rm out}.         \tag{1}
\]
The proof uses a bounded longitudinal observable on the remaining positive-cubic rays. Its derivative controls both inward and turning packets. The small outward portion on which that sign can fail is already subject to capture. The result concerns the stated quartic model at its first threshold.

The inclusion \(\operatorname{ran}P_{\rm out}\subseteq\ker T^*\) and the exact identity of the outer sector with the two oscillator families are known. For a fixed \(f\in\ker T^*\cap\ker P_{\rm out}\) put \(h=c-t\), \(\sigma=-\log h\), and \(\psi_h=U(t,t_0)f\). Let \(\mu_h\) be the coherent-state measure of \(\psi_h\) in the fixed physical oscillator. It has mass \(\|f\|^2\). The earlier results put its logarithmic-time average at \(hz=0\), exclude \(|z|\le M h^{-2/3}\) at every fixed \(M\) and exclude the complement of any neighborhoods of the two positive-cubic ray orientations. They also give, for large fixed \(L\),
\[
   \limsup_{h\downarrow0}
       \|\mathbf1_{(-\infty,-L)}(h^2 A(c-h))\,\psi_h\|
                               \le C L^{-1}\|f\|.                     \tag{2}
\]
[Outer completeness and origin average](https://github.com/the-omega-institute/trureturing-experiments/pull/2735) · [Cubic-scale spectral tail](https://github.com/the-omega-institute/trureturing-experiments/pull/2784) · [Bounded cubic radii](https://github.com/the-omega-institute/trureturing-experiments/pull/2786)

## Angular variables and negative energy

Use a fixed canonical chart on either positive-cubic ray, with \(x>0\) oriented along it. Write \(\eta,U\) for its normal variables. In the mixed-row-free critical chart, the critical quartic is
\[
 -x^2(a\eta^2+B(U))+xC_3(\eta,U)+C_4(\eta,U),\qquad a>0,\quad B>0 .
\]
The critical pure longitudinal cubic is \(Cx^3\), \(C>0\). Let
\[
 y=\eta/\sqrt x,\qquad Z=U/\sqrt x,\qquad v=h x,\qquad
 F_{\rm en}(t,x,y,Z)=A(t,x,\eta,U)/x^3,\qquad Q(y)=C-a y^2.
\]
The letter \(A\) on phase space denotes the full Weyl symbol. On bounded \(y,Z\), \(x\ge M h^{-2/3}\), \(hx\le2\delta\), the actual rows give
\[
 \begin{split}
 F_{\rm en}&=Q(y)-B(Z)-\kappa v+O(x^{-1/2}+h\sqrt x+h+h^2x),\\
 \partial_y F_{\rm en}&=-2ay+O(x^{-1/2}+h\sqrt x+h),\\
 x\partial_x F_{\rm en}\big|_{y,Z,t}
       &=-\kappa v+O(x^{-1/2}+h\sqrt x+h+h^2x).
 \end{split}                                                        \tag{3}
\]
Here \(\kappa>0\) is the quartic opening. Each error estimate holds after fixed angular derivatives and logarithmic radial derivatives. The three-normal critical quartic term and the one-normal cubic term cost \(O(x^{-1/2})\) in \(A/x^3\). The opening with one normal factor costs \(O(h\sqrt x)\) and the next pure opening term \(O(h^2x)\). The other polynomial rows have smaller orders. In angular time \(d\omega/dt=x^{3/2}\) the exact longitudinal derivatives are
\[
 \frac{1}{x}\frac{dx}{d\omega}=F_{{\rm en},y},\qquad
 \frac{dy}{d\omega}=-3F_{\rm en}-x\partial_x F_{\rm en}
                                          +\tfrac12 Z\cdot\partial_Z F_{\rm en}.
\]
The latter follows by differentiating \(\eta/\sqrt x\), which cancels the term containing \(y F_{{\rm en},y}\). By (3),
\[
              \frac{dy}{d\omega}
           \le -Q(y)+4e+4\kappa\delta+o(1)
                        \quad\text{where }F_{\rm en}\ge-2e          \tag{4}
\]
at fixed \(M,\delta,e>0\) and small \(h\). In fact \(dy/d\omega=-2F_{\rm en}-Q(y)+2\kappa v+o(1)\). The supercubic outward proof supplies the angular and spectral cutoff estimates. This proof uses the outward version with SHA-256 `81f91749ebca4d0b288f8dbeef3e5ddbff9ac53491d27e1e5fffd390b8f7ad47`. [Supercubic outward bounds](https://github.com/the-omega-institute/trureturing-experiments/pull/2792)

We record the energy exclusions needed for this observable. Inside a fixed narrow cone about the current ray and with \(x\ge M h^{-2/3}\), \(hx\le2\delta\), the regions
\[
 \{ |y|+|Z|\ge D\},\qquad
 \{ |y|+|Z|\le 2D,\ F_{\rm en}\le-e\}                              \tag{5}
\]
have upper limiting coherent probability at most \(C L^{-2}\|f\|^2\) for an appropriate large fixed \(D\) and \(M^3\gg 1+L/e\). The constant in this bound can be taken independent of \(M,L,\delta\) for the fixed angular cutoffs and fixed \(e\). To see it, use the weight and scaled Weyl coordinates
\[
 G=1+h^2p_c(z)+h^2\langle z\rangle^3+h^3\langle z\rangle^4,\qquad
                                      Y=h^{1/3}z.
\]
Here \(p_c=-A_4(c)\) is the critical nonnegative quartic with its quadratic sum of squares and ray-normal estimates. Near the ray \(p_c\asymp x^2(\eta^2+|U|^2)\). On the first detector guard choose \(p_c/x^3\) large. Then \(h^2p_c\) absorbs a fixed fraction of \(G+L+1\) and the cubic, giving \(h^2 A\le-L-1-dG\). On the second detector guard use \(F_{\rm en}\le-e/2\) and bounded normals in \(y,Z\). Then \(G\lesssim h^2 x^3\) and \(h^2x^3\ge(M/2)^3\) on enlarged guards. The same energy gap follows for \(M\) sufficiently large. Radial cutoffs, bounded angular factors, and the transition of a cutoff in \(p_c/x^3\) all have bounded \(Y\) derivatives. For the quotient this follows on its transition from \(|(\eta,U)|\asymp\sqrt x\) and \(h^{-1/3}x^{-1/2}\le C M^{-1/2}\). Every portion of a detector's support where its transition can occur can be covered using these same bounds. All derivatives of bounded-angular \(F_{\rm en}\) obey them by the polynomial expansion.

On each guard the right Weyl factorization of the detector by \(h^2A-E\) for \(E\ge-L\) is thus the same reciprocal construction as in the bounded cubic-radius proof. The reciprocal has weight \((G+|E|)^{-1}\), the full direct symbol has weight \(G+|E|\), and an arbitrarily long product expansion gives \(O(h^{2N/3})\) remainder in operator norm. The total eigenvalue count in this energy window is \(O_L(h^{-8})\) by \(C_0-h^3 A\ge1+d h^4 W^2\), \(W=1+\sum N_j\). Cauchy–Schwarz over the eigenbasis gives norm \(o(1)\) on the window. Each Weyl detector has asymptotic norm bounded by its bounded anti-Wick symbol norm plus \(o(1)\), by the scaled Gaussian comparison. Its squared expectation differs from that anti-Wick square by \(o(1)\). Applying (2) proves (5).

## An observable for both directions of motion

Fix small thresholds \(b_0,f_0>0\) from the outward estimate. Choose \(q_*>0\) so small that
\[
  4q_*<\min(b_0,f_0,C/4).
\]
The exceptional angular region will have \(y<0\) and \(Q(y)\le 2q_*\). On \(F_{\rm en}\ge-2e\) and within the stated radial range, its points have \(B(Z)\le b_0\), \(F_{\rm en}\le f_0\), and \(y\le-p_0<0\) for fixed \(p_0\). This follows from \(F_{\rm en}+B=Q(y)-\kappa v+o(1)\) by taking \(e\) sufficiently small. The entire exceptional region is covered by the outward estimate after discarding the narrow negative energy floor. More explicitly, the intermediate outward transport uses the plateau \(h A/x^{3/2}\ge-u/2\), with fixed \(u>0\). The complementary floor on these bounded angular shells has limiting probability bounded by \(C(\delta^2+L^{-2})\|f\|^2\) from the fixed-reading comparison with (2), for \(M\) sufficiently large at fixed \(L\). At higher radii \(x\ge\tfrac12 h^{-17/20}\), the bounded negative angular momentum estimate gives the same upper bound. It follows that the exceptional region within \(M h^{-2/3}\le x\le 2\delta/h\) has upper limiting mass
\[
                                  C(\delta^2+L^{-2})\|f\|^2 .        \tag{6}
\]
At each evaluation of this bound the outward estimate uses that reading as its strict reference time. Orthogonality to the transported well projection is preserved by the exact propagator.

Choose the negative function \(F(y)=-\exp(-k y)\) on a fixed interval containing the bounded angular guard, with \(k>0\) to be specified. Fix \(y_*>0\) so small that \(Q(y)\ge C/2\) for \(|y|\le y_*\). Choose a finite bound \(D_1\) for \(|y|\) on that guard. The main derivative satisfies
\[
 -\tfrac32 F_{{\rm en},y} F(y)+F'(y)\frac{dy}{d\omega}
 =e^{-k y}\left(-3ay+k\,\frac{dy}{d\omega}+o(1)\right).               \tag{7}
\]
For \(y\le0\) outside the exceptional region, \(Q(y)>2q_*\) and (4) gives \(dy/d\omega\le-q_*\) for \(e,\delta\) sufficiently small. Choose \(k q_*>6 aD_1\). Then the expression in parentheses has a strictly negative uniform bound on this sector, including near \(y=0\). For \(0\le y\le y_*\), use \(Q(y)\ge C/2\) in (4). For \(y\ge y_*\) on the energy gate, (3) and \(B\ge0\) imply \(Q(y)\ge-2e-o(1)\). Therefore \(dy/d\omega\le6e+4\kappa\delta+o(1)\). Reduce \(e,\delta\) so that \(k(6e+4\kappa\delta)<a y_*\). On this sector the term \(-3ay\) dominates as well. Thus (7) is \(\le-\gamma\) for a fixed \(\gamma>0\) on the energy gate outside the exceptional region. All choices of \(q_*,k\) and a sufficiently small upper bound on \(e,\delta\) precede the choice of \(L,M\).

Choose smooth cutoffs \(\chi_{\rm in},\chi_{\rm out}\) taking values in \([0,1]\). Let \(\chi_{\rm in}(h^{2/3} x/M)\) be zero up to \(1\) and one from \(2\) on. Let \(\chi_{\rm out}(hx/\delta)\) be one up to \(1\) and zero from \(2\) on. Use a nonnegative compact angular cutoff \(\chi_{\rm ang}(y,Z)\) with a plateau containing the allowed angular range, and a nondecreasing \(g(F_{\rm en})\) equal to zero for \(F_{\rm en}\le-2e\) and one for \(F_{\rm en}\ge-e\). Choose the angular cutoff transition at sufficiently large \(ay^2+B(Z)\), so that \(g\) vanishes on a neighborhood of that transition in the radial support, by (3). In particular there are no transverse cutoff derivatives on the energy gate. The bounded real observable symbol is
\[
 b(\sigma,z)=\frac{F(y)}{h x^{3/2}}\,
                   \chi_{\rm in}\chi_{\rm out}\chi_{\rm ang}g .
\]
It is extended by zero away from \(x>0\). For both rays, its small-\(h\) support lies in the chosen ray cones, and these supports are disjoint.

The physical logarithmic-time material derivative is \(D_\sigma=h(\partial_t+\{\cdot,A\})\). For the factor in front of the cutoffs,
\[
 D_\sigma\!\left(\frac{F(y)}{h x^{3/2}}\right)
        =\frac{F(y)}{h x^{3/2}}
               -\tfrac32 F_{{\rm en},y}F(y)+F'(y)\frac{dy}{d\omega}.
\]
Its first term has the favorable sign because \(F<0\). On the transition of either radial cutoff its full derivative times the prefactor is bounded uniformly in \(\sigma,M,L,\delta\) for fixed \(e\) and the angular cutoffs. Indeed the logarithmic material derivative of its argument is the argument times \(-2/3+hx^{3/2}F_{{\rm en},y}\) or \(-1+hx^{3/2}F_{{\rm en},y}\), respectively. On the \(g\) transition the differentiated factor is also bounded, since
\[
                 \frac{D_\sigma F_{\rm en}}{h x^{3/2}}
                =\frac{A_t}{x^{9/2}}-3F_{\rm en}F_{{\rm en},y}.
\]
Thus \(D_\sigma b\) is uniformly bounded on its support and at most \(-\gamma\) where all cutoffs are one outside the exceptional region. On the rest of its support only the compact cubic inner ramp, the outer ramp, the negative energy detector region, and the exceptional region can contribute a positive derivative. Constants in these bounds are uniform in the late-time arguments with parameters fixed, and the limiting derivative bounds can be chosen uniformly over all sufficiently small \(\delta\) and sufficiently large \(M,L\) at a fixed \(e\).

## Quantization and contradiction

At each fixed strict time \(b\) is smooth with compact phase support. Every fixed phase derivative there costs at most \(O(x^{-1/2})\) per normal derivative, and \(O(x^{-1})\) per axial derivative. Derivatives of \(F_{\rm en},F_{{\rm en},y}\) and \(dy/d\omega\) have this bound by (3) and their polynomial forms. The product rule expression for \(D_\sigma b\) has bounded amplitudes and the same fixed derivative costs. This uses the inactive angular transitions before differentiating, so no fast transverse factor remains. The quantized expectation of the material derivative differs from its coherent-state integral by \(o(1)\|f\|^2\). Indeed all bounded-symbol seminorms of the Weyl minus anti-Wick difference are \(O(\sup x^{-1})=O(h^{2/3})\) up to fixed constants. Apply the centered physical unit Gaussian Taylor estimate followed by bounded-symbol Weyl calculus. The exact commutator also has a third Moyal row with size bounded by
\(Ch x\, (h x^{3/2})^{-1}x^{-3/2}=C x^{-2}\), including the fixed number of differentiated bounds used for its norm. Higher Moyal terms vanish because \(A\) is polynomial of degree four. These estimates prove the integrated expectation identity first on the strict common graph, then on all Hilbert inputs by density. Finally \(\|b^w\|\le C M^{-3/2}\) for all small \(h\), by the same uniform derivative estimates for \(b\) itself.

Sum both ray observables and integrate along \(\psi_h\) on \(\sigma\in[S,S+1]\). The difference of endpoint expectations has absolute value at most \(C M^{-3/2}\|f\|^2\). The mass where the material derivative does not provide the negative bound consists of the regions already estimated. The lower radial region is a fixed multiple of the cubic radius, so its probability tends to zero by the bounded cubic-radius theorem. The upper region lies at a fixed positive distance from \(hz=0\), so its integrated mass tends to zero by the logarithmic-time outer result. The complement of the two fixed ray cones has probability tending to zero. Inside the cones the excluded broad angular and negative energy regions are covered by (5). The remaining exceptional near-outward-root region is covered by (6). In particular the same estimates control the positive derivative on the transition supports. These claims hold for each fixed set of thresholds before \(S\to\infty\). Applying (7) on the rest of the mass, conservation of \(\|\psi_h\|\) therefore yields
\[
 \gamma\|f\|^2\le C\left(M^{-3/2}+\delta^2+L^{-2}\right)\|f\|^2 .
\]
Fix \(F\) and \(e\) as above, then choose \(\delta\) small, \(L\) large, and finally \(M\) large depending on \(L\) and the chosen energy margins. These choices make the right-hand coefficient less than \(\gamma\). Hence \(f=0\), proving (1).

Consequently the bulk and two outgoing-from-bulk norm channels give the exact identity
\[
    \|f\|^2=\|T^* f\|^2+\|P_1 f\|^2+\|P_2 f\|^2
\]
at the fixed initial reading, where \(P_1,P_2\) are the two orthogonal Cook range projections. The endpoint defect has no further components in this four-standing model.

## Replay

The standard-library replay pins the four inputs and checks the leading angular identity, all three signed sectors and the orders in the Weyl remainder. The analytic estimates and global conclusion are in the written proof.

~~~sh
python ch39-radiation-four-standing-kernel-closure.py
~~~
