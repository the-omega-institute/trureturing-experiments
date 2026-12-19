# Positive energy drift across a two-standing-mode radiation transition

Consider the marked ADM radiation model on the coordinate \(2\pi\)-torus, on the regular zero-circulation inversion-even branch with the homogeneous prescribed log-volume clock. Retain two standing scalar Fourier modes on the same axis, with wave numbers one and two. Take their actual integrated cubic and quartic trace-Hamiltonian coefficients in the fixed linear curvature oscillator coordinates. These two oscillators form a finite spatial projection of the interacting Hamiltonian. Their cubic includes the interaction of two wave-number-one legs and one wave-number-two leg. [Exact quartic jet](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md) · [Zero-circulation scalar slice](https://github.com/the-omega-institute/trureturing-experiments/blob/603d9d48acb45203c3ba63d53a95a477675b7fb0/experiments/quantum-geometry/marked-radiation-relabeling-slice/README.md)

We give an exact polynomial certificate for a principal-symbol transition and positive energy drift in the genuinely coupled two-oscillator Hamiltonian. The first negative-ellipticity threshold occurs exactly at \(X=\zeta/4\), where \(\zeta\) is the first single-standing discriminant root. On a rational interval around this threshold the quartic changes from negative definite to indefinite while an exact discounted time derivative is positive definite. The lower-shift variational construction therefore extends to this two-mode interaction and yields uniqueness of the joint weak real occupation-limit family across the transition. The occupation limit refers to the full two-oscillator Hilbert space.

## Planar trace constraint and physical canonical coordinates

On a reference slice take \(a=a_{\rm rad}t\), with positive \(a_{\rm rad}\), \(h=1/(a_{\rm rad}t^2)\), \(V=a^3\), \(M=M_P\), \(\Pi_*=M^2 Vh\), and \({\cal V}=(2\pi)^3\). The conformal Hamiltonian is \(-2ah\int T\,d^3x\), where \(T=\gamma_{ij}\pi^{ij}\). The product \(ah\Pi_*{\cal V}=M^2 a_{\rm rad}^2{\cal V}\) is constant in conformal time. Put
\[
 \begin{split}
 u(x)&=A_1\cos x+A_2\cos(2x),\\
 \widehat p(x)&=(W_1+XA_1/2)\cos x+
                         (W_2+2XA_2)\cos(2x),\qquad X=t^2.
 \end{split}
\]
The logarithmic shape is \(S=u\,\mathrm{diag}(2,-1,-1)\) and its exact canonical momentum is \(P=\Pi_*\widehat p\,\mathrm{diag}(2,-1,-1)/6\). All Fourier coefficients depend only on \(x=x^1\). The gravitational momentum density is longitudinal and has vanishing mean by inversion symmetry, so the vector-momentum solve on the local relabeling slice gives zero. This is the same exact planar chart used for the single-standing quartic.

Write \(\Theta=T/\Pi_*\) and \(D=t\partial_x\). At homogeneous background \(\Theta_0=-3\). The dimensionless remaining scalar density, through degree four in the amplitudes, is
\[
 0=\frac{\widehat p^2-\Theta^2}{3}
      -\frac{e^{-2u}}2\left(2D^2u-\frac72(Du)^2\right)+3
      +\frac18e^{-2u} C^2-\frac1{768}e^{-4u}C^4+O(\epsilon^5),
 \qquad C=\widehat p Du-\frac23D(\widehat p+\Theta).
\tag{1}
\]
Here the common formal amplitude is \(\epsilon\), and the trace is solved on the regular branch. The pressure expansion follows from the fixed positive material rest law \(m_0=3M^2 Vh^2\), enthalpy \(s=4m_0/3\), and normal energy \({\cal E}({\mathscr S})=m_0+{\mathscr S}/(2s)-{\mathscr S}^2/(12s^3)+O({\mathscr S}^3)\). This includes the quartic pressure contact and all Fourier means. At every trace order \(j\), the only term with the new coefficient \(\Theta_j\) in the density is \(2\Theta_j\). Thus if \(B_j\) denotes the degree-\(j\) residual evaluated using the lower trace coefficients, then
\[
 \Theta_j=-B_j/2,\qquad F_j=-2\langle\Theta_j\rangle=\langle B_j\rangle.
\]
The angular brackets denote the coordinate spatial mean. By the regular local trace graph and its finite-order residual comparison, these coefficients are the Taylor coefficients of the actual reduced Hamiltonian in the retained directions. [Exact trace graph](https://github.com/the-omega-institute/trureturing-experiments/pull/2131) · [Prescribed log-volume Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/blob/d9d5625ec0a8db2424350613b9aab35727f89d0e/experiments/quantum-geometry/local-volume-clock/README.md) · [Single-standing planar normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md)

The dimensionless coefficients \(A_j,W_j\) are related to the fixed real oscillator quadratures \(q_j,\xi_j\) by
\[
 A_j=\alpha\sqrt{\omega_j}(\xi_j-2 b_j q_j),\qquad
 W_j=-3\alpha\sqrt{\omega_j}(\xi_j-b_j q_j),\qquad
 b_j=(\omega_j t)^{-1},\quad \omega_j=j/\sqrt3,
\tag{2}
\]
where \(\alpha=(3M c a_{\rm rad})^{-1}\sqrt{2/{\cal V}}\), \(c=1/\sqrt3\). The normalized cosine is \((2/{\cal V})^{1/2}\cos(jx)\). This is precisely the fixed curvature oscillator chart used for the prior single-mode calculation. It is invertible in every retained mode at \(t>0\). Its time-dependent linear canonical generator adds a quadratic term and gives the free oscillator Hamiltonian. The higher homogeneous terms are obtained by the substitution (2).

## Exact cubic and quartic coefficients

For completeness, the finite Fourier algorithm used to obtain the coefficients is as follows. Let \(d\) act on a Fourier coefficient with signed frequency \(k\) by multiplication by \(k\), so that the ordinary derivative is \(i d\). Write \(w=W_1\cos x+W_2\cos 2x\) and \(p=\widehat p=w-\Theta_1\), where
\[
 \Theta_1=-X d^2u/2,\qquad C_1=-2 d w/3,\quad
 C_2=p\,du-\frac23d\Theta_2,\quad C_3=-\frac23d\Theta_3 .
\]
In this notation the actual momentum row coefficients at each positive amplitude degree are \(i\sqrt X C_j\). Expansion of the curvature in (1) gives
\[
 R_2=X(4u d^2u+\tfrac72(du)^2),\quad
 R_3=X(-4u^2d^2u-7u(du)^2),\quad
 R_4=X(\tfrac83u^3d^2u+7u^2(du)^2).
\]
Consequently
\[
 \begin{split}
 B_2={}&(p^2-\Theta_1^2)/3-R_2/2-XC_1^2/8,\\
 B_3={}&-2\Theta_1\Theta_2/3-R_3/2
                 -X(2C_1C_2-2uC_1^2)/8,\\
 B_4={}&-(2\Theta_1\Theta_3+\Theta_2^2)/3-R_4/2\\
       &\ -X(2C_1C_3+C_2^2-4uC_1C_2+2u^2C_1^2)/8
                   -X^2 C_1^4/768 .
 \end{split}
\tag{3}
\]
These are finite exact Fourier convolutions. In particular \(p^2-\Theta_1^2=w^2-2w\Theta_1\) has degree at most one in \(X\). Thus \(\Theta_2,C_2\) have degree at most one, \(\Theta_3,C_3\) at most two and \(F_4\) at most three. This justifies exact interpolation in \(X\) of the rational Fourier calculations.

The integrated cubic polynomial is
\[
\begin{split}
 F_3={}&(3X/8+3X^2/4) A_1^2A_2
       +(11X^2/72)A_1^2 W_2\\
 &-(X^2/36)A_1 W_1 A_2
       -(13X/72+7X^2/216) A_1 W_1 W_2\\
 &-(X/9+X^2/108) W_1^2 A_2
       -(X/36) W_1^2 W_2 .
\end{split}
\tag{4}
\]
In particular the cubic is nonzero at every \(X>0\). Momentum conservation uses the signed relation \(1+1-2=0\); the identity winding and collinear parity conditions do not suppress it.

Write \(f_X(A,W)\) for the following single-mode quartic:
\[
 \begin{split}
 f_X(A,W)={}&(-X/16-307X^2/1536+55X^3/1152)A^4\\
 &+(-77X^2/576-77X^3/3456)A^3W\\
 &+(29X/288+5X^2/1152+5X^3/1728)A^2W^2\\
 &+(X/108+X^2/432-X^3/15552)AW^3\\
 &+(-1/288+X/2592-X^2/5184-X^3/46656)W^4 .
 \end{split}
\]
The actual two-mode quartic has exactly the spatial selection structure
\[
 F_4=f_X(A_1,W_1)+f_{4X}(A_2,W_2)
       +\sum_{i,j=0}^2 m_{ij}(X) A_1^{2-i} W_1^i A_2^{2-j}W_2^j .
\tag{5}
\]
Four signed spatial momenta from the retained classes have sum zero only with an even number from each class. The table gives the mixed coefficients in (5). A row lists the coefficients of \(1,X,X^2,X^3\) in the indicated polynomial.

| \(i,j\) | \(1\) | \(X\) | \(X^2\) | \(X^3\) |
|---|---:|---:|---:|---:|
| 0,0 | 0 | \(-5/8\) | \(-451/96\) | \(365/144\) |
| 0,1 | 0 | 0 | \(-73/36\) | \(-73/216\) |
| 0,2 | 0 | \(7/48\) | \(7/108\) | \(25/2592\) |
| 1,0 | 0 | 0 | \(-71/72\) | \(-329/432\) |
| 1,1 | 0 | \(25/36\) | \(-11/108\) | \(5/81\) |
| 1,2 | 0 | \(2/27\) | \(5/432\) | \(-1/1944\) |
| 2,0 | 0 | \(1/6\) | \(73/432\) | \(5/81\) |
| 2,1 | 0 | \(1/54\) | \(5/108\) | \(-1/486\) |
| 2,2 | \(-1/72\) | \(5/1296\) | \(-1/324\) | \(-5/5832\) |

These coefficients follow from (3) keeping all spatial Fourier modes, including the trace mean at each intermediate order. The accompanying exact replay computes all six cubic and 19 quartic amplitude monomials using signed rational Laurent coefficients, and checks interpolation at an additional rational point. The pure branches agree with the single-standing formula at \(X\) and \(4X\).

## Exact first negative-ellipticity threshold

Let \(\zeta\) be the first positive discriminant zero of the binary quartic \(f_Y\). The pinned single-standing Sturm calculation isolates it in \((0.109821495,0.109821498)\). The leading coefficient of \(-746496f_Y(1,r)\) is \(16(Y^3+9(Y-1)^2+153)>0\) for \(Y\ge0\), so there is no root at infinity. In the first open interval \(0<Y<\zeta\) the binary quartic is strictly negative off zero. At \(Y=\zeta\) it is nonpositive with a single repeated real projective zero, and immediately above this value it has positive directions. [Pinned single-mode certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md)

Write \(F=F^{(1)}+F^{(2)}+M\), where the two pure binary quartics are \(F^{(1)}=f_X(A_1,W_1)\) and \(F^{(2)}=f_{4X}(A_2,W_2)\). The mixed term \(M\) is homogeneous of degree two in each pair. It remains to exclude an earlier mixed-direction zero at \(0<X<\zeta/4\).

Use the scaling \(s=X^{1/4}\) and \(A_i=a_i/s\), with \(W_i=w_i\). The coefficient table shows that every nonzero quartic monomial \(X^j A_1^{e_1}W_1^{e_2}A_2^{e_3}W_2^{e_4}\) satisfies \(4j\ge e_1+e_3\). Each scaled polynomial extends polynomially to \(s=0\). Its value there is
\[
 F|_{s=0}
 =-\frac{a_1^4}{16}-\frac{a_2^4}{4}
 -\frac{5a_1^2a_2^2}{8}
 -\frac{w_1^4+w_2^4}{288}-\frac{w_1^2w_2^2}{72}.
\]
This removes the small-\(X\) degeneration of the raw shape coordinates. Let \(s_{\max}=0.40705852\), which satisfies \(4s_{\max}^4>0.109821498\) by rational arithmetic.

For both amplitude pairs nonzero, divide each pair by its own maximum absolute coordinate. Each quartic term is even in each pair, so change either overall sign as needed. The normalized pair has one coordinate equal to \(+1\) and its other coordinate in \([-1,1]\). This gives four product charts. In each chart the replay proves the pointwise disjunction
\[
 M\le0\qquad\text{or}\qquad 4F^{(1)}F^{(2)}-M^2>0
 \tag{*}
\]
on the full product box \([-1,1]^2\times[0,s_{\max}]\) of the two remaining coordinates and \(s\). The symbols in (*) refer to the scaled chart evaluations. Each term of the determinant polynomial has degree four in each amplitude block. Consequently (*) is invariant under the positive block rescaling.

For the exact certificate, the mixed polynomial uses tensor Bernstein degrees \((2,2,12)\), and its determinant uses \((4,4,24)\). Affinely map each box to the unit cube. In one coordinate of degree \(d\), the power monomial \(x^j\) has Bernstein coefficient \(\binom{k}{j}/\binom{d}{j}\) at index \(k\ge j\), and zero for \(k<j\). The nonnegative Bernstein basis functions sum to one, so the polynomial lies between the minimum and maximum coefficients on each box. Exact midpoint de Casteljau subdivision restricts each tensor polynomial to both half-boxes. A subbox is accepted if all coefficients of \(M\) are nonpositive or all coefficients of \(4F^{(1)}F^{(2)}-M^2\) are strictly positive. Otherwise it is split. The adaptive coordinate choice determines the subdivision order. Acceptance uses rational inequalities throughout.

| Fixed coordinates | Leaves with \(M\le0\) | Leaves with determinant \(>0\) | Maximum depth |
|---|---:|---:|---:|
| \(a_1,a_2\) | 1 | 0 | 0 |
| \(a_1,w_2\) | 63 | 53 | 14 |
| \(w_1,a_2\) | 6 | 7 | 7 |
| \(w_1,w_2\) | 257 | 170 | 17 |

Every chart is exhausted by the accepted leaves. For \(0<X<\zeta/4\), both pure quartics are strictly negative at nonzero block inputs. Set \(d_1=-F^{(1)}>0\) and \(d_2=-F^{(2)}>0\). If \(M\le0\), then \(F<0\). If \(M>0\), (*) gives \(M<2\sqrt{d_1d_2}\le d_1+d_2\), so again \(F<0\). This also holds if either amplitude pair vanishes, by the pure sign certificate. At \(X=\zeta/4\), the first block remains strictly negative and the second is nonpositive. When both pairs are nonzero and the second block value vanishes, the determinant in (*) is \(-M^2\le0\). Hence \(M\le0\) and the sum is strictly negative. When the second block value is strictly negative, the same inequality as below the threshold applies. Thus the only nontrivial zero is the pure second-mode repeated projective direction. Just above \(\zeta/4\) the second pure quartic has positive directions, so the full quartic is indefinite there.

In particular the exact first loss of negative ellipticity has parameter
\[
 X_c^{(1,2)}=\frac{\zeta}{4},\qquad t_c^{(1,2)}=\frac{\sqrt{\zeta}}{2}.
\]

## A rational positive derivative certificate

At fixed oscillator quadratures the derivatives of (2) satisfy
\[
 t A_j'=-2(A_j+W_j/3),\qquad t W_j'=3 A_j+W_j .
\]
Let \({\cal L}\) denote the resulting linear differential operator on the amplitude polynomials,
\[
 {\cal L}=2X\partial_X+
       \sum_{j=1}^2\left(-2(A_j+W_j/3)\partial_{A_j}
                            +(3A_j+W_j)\partial_{W_j}\right).
\tag{6}
\]
Thus the principal discounted derivative of the conformal Hamiltonian at fixed curvature coordinates is a positive scalar multiple of \(({\cal L}-b)F_4\) for discount parameter \(b\).

Set the rational interval and discount
\[
 X_0=\frac{2745}{100000},\qquad
 X_+=\frac{2746}{100000},\qquad b=200 .
\]
We certify the strict inequalities
\[
 G_X=({\cal L}-200)F_4>0\quad
   (X_0\le X\le X_+,\ (A_1,W_1,A_2,W_2)\ne0),
 \quad F_4(X_0)<0\quad\text{on nonzero amplitudes}.
\tag{7}
\]
At \(X_+\) there is an exact positive evaluation,
\[
 F_4(0,0,1,13567/10000;X_+)
 =\frac{1133500326553166464656420343}
        {911250000000000000000000000000000}>0 .
\tag{8}
\]
Thus the quartic becomes indefinite in this interval. It retains a strictly negative direction, for example the pure momentum ray \(A_1=A_2=W_2=0\), \(W_1=1\), for the whole interval. When converted to the oscillator coordinates the signs in (7)–(8) are unchanged by the invertible map (2).

Here is the finite exact positivity certificate for (7). By homogeneity and the global simultaneous sign symmetry, every nonzero four-amplitude ray can be scaled to a point where one coordinate is \(+1\) and each other coordinate has absolute value at most one. Use the four such charts. On each chart put these three free coordinates in \([-1,1]\), and affinely transform their variables and the \(X\) interval to the unit cube. The resulting polynomial has coordinate degrees at most \((4,4,4,3)\). Convert its rational power coefficients \(a_{\bf j}\) to tensor Bernstein coefficients of those degrees by repeated one-dimensional transformations
\[
 B_k=\sum_{j=0}^k \frac{\binom{k}{j}}{\binom{n}{j}}a_j .
\]
Every tensor Bernstein basis function is nonnegative and the basis sums to one, so a strictly positive minimum coefficient certifies positivity on that entire cube. Where needed, bisect the current box at its midpoint, cycling the three amplitude axes. De Casteljau midpoint subdivision gives the new Bernstein coefficients by rational averages. The \(X\) interval is kept whole. For \(G_X\) all chart boxes are certified in 194 terminal boxes, with maximum subdivision depth 15. For \(-F_4(X_0)\) there are 254 terminal boxes with maximum depth 23. The chart counts are as follows.

| Chart with fixed coordinate | \(G_X\) boxes | \(-F_4(X_0)\) boxes |
|---|---:|---:|
| \(A_1\) | 38 | 38 |
| \(W_1\) | 10 | 10 |
| \(A_2\) | 8 | 8 |
| \(W_2\) | 138 | 198 |

All midpoint values and positivity comparisons are exact rational arithmetic. The success condition on each terminal box is that every coefficient is strictly positive. Its minimum provides a strictly positive lower bound, and the finite subdivision tree covers the whole chart. Hence (7) proves positive definiteness uniformly on the interval, quantitatively comparable to the fourth power of the Euclidean amplitude norm.

## From the principal drift to the coupled operator

In the fixed two-oscillator representation retain the free positive Hamiltonians, the pure degree-three Wick quantization of the physical cubic (4) at coupling \(\lambda\) and the pure degree-four Wick quantization of (5) at coupling \(\lambda^2\), with fixed real \(\lambda\ne0\). The cubic and quartic have the same constant positive physical factor \(M^2a_{\rm rad}^2{\cal V}\) with the canonical amplitude substitution (2). The quartic is the homogeneous principal Weyl symbol of the resulting operator \(H(t)\), since changing from normal ordering to Weyl ordering lowers total degree by two. The quadratic free term and the ordering and cubic corrections have degree at most three. The coefficients are real analytic for positive \(t\).

The principal symbol of \(tH'(t)-200H(t)\) is strictly positive definite by (6)–(7) and the fixed nonzero coupling. On the compact physical interval it is bounded below by a positive multiple of
\((q_1^2+\xi_1^2+q_2^2+\xi_2^2)^2\).
The lower-degree terms can be absorbed into that fourth-power bound up to a constant. Anti-Wick quantization proves the associated occupation form bound directly. In normalized two-mode coherent coordinates \(z_j=(q_j+i\xi_j)/\sqrt2\), the anti-Wick symbol giving this radial fourth power is \(4(|z_1|^2+|z_2|^2)^2\). Its diagonal operator is
\[
 4({\cal N}+2)({\cal N}+3),\qquad
 {\cal N}=n_1+n_2 .
\]
Indeed coherent state angular integration diagonalizes the operator, and the two independent squared radial Gaussian integrals at \(n_1,n_2\) have Gamma shapes \(n_1+1,n_2+1\). Their sum has second moment \(({\cal N}+2)({\cal N}+3)\), by expanding the square and using the elementary Gamma moments. The Weyl-to-anti-Wick conversion changes only lower-degree terms. This gives constants \(c>0,d\ge0\) such that
\[
 tH'(t)-200H(t)\ \ge\ c(1+{\cal N})^2-d\,1
\tag{9}
\]
as a form on finite occupation vectors. Every retained finite section obeys the same form inequality by compression.

Choose \(t_*>0\) in the stated interval and define the analytic increasing time coordinate \(\tau\) by \(d\tau/dt=(t/t_*)^{200}\). Writing \(f(t)=(t/t_*)^{-200}=dt/d\tau\), the time-changed generator is \(A_0(\tau)=f(t)H(t)\). Its derivative is
\(A_0'(\tau)=(f(t)^2/t)(tH'(t)-200H(t))\).
A scalar addition affine in \(\tau\) therefore gives the positive derivative
\[
 A'(\tau)\ge c_1(1+{\cal N})^2 .
\tag{10}
\]
The scalar term changes the real quantum evolution by an explicit scalar phase. The analytic time change is regular on this positive compact interval. By strict uniform positivity in (7) it can be extended with margin to a small neighborhood of both endpoint times.

## Analytic lower shifts and joint weak uniqueness

For this genuine two-mode interaction the common-shift proof can be made on the total-degree Fock projections. Let \({\cal H}=\ell^2(\mathbb N_0^2)\), \(W=1+{\cal N}\) and \({\cal V}=D(W)\). Let \(P_K\) project onto \(n_1+n_2\le K\), taking the exterior generator zero on \((1-P_K){\cal H}\). Every degree-three or degree-four monomial in a fixed finite number of creation and annihilation operators has a finite set of occupation increments, and each matrix entry grows at most as \(C(1+n_1+n_2)^2\). The conjugation \(W^{-1}A(\tau)W^{-1}\) is consequently bounded and norm analytic in a complex neighborhood. This follows term by term because there are finitely many Wick monomials, their weighted shifts are bounded, and their scalar coefficients are analytic. The form satisfies the Schwarz adjoint identity since the real generator is symmetric.

The imaginary part of its lower shift has the uniform bound
\[
 \operatorname{Im}A(r-i\delta)\le -c_2\delta W^2
       \qquad (0<\delta\text{ sufficiently small}),
\tag{11}
\]
by the norm Taylor expansion of the conjugated form, using (10). The real total-occupation projections commute with \(W\). Thus all shifted finite-section evolutions have contractive norm and their retained solutions satisfy
\[
 \|u_K(r)\|^2+2c_2\delta\int_s^r\|Wu_K(v)\|^2\,dv
       \le\|\psi\|^2 .
\tag{12}
\]
For fixed positive shift this gives bounds in \(L^\infty({\cal H})\cap L^2({\cal V})\) and a derivative bound in \(L^2({\cal V}^*)\), with initial projection \(P_K\psi\). Passing to a weak Hilbert-scale subsequence and testing finite occupations gives a variational solution of \(i u'=A(r-i\delta)u\). The finite test derivatives are uniformly square integrable in time and the solutions are uniformly bounded. Thus the weakly continuous Hilbert representative has the prescribed initial data by scalar Arzelà–Ascoli on a countable dense set of occupation tests. Finite tests are dense in \({\cal V}\), so the equation holds in its dual. For this representative the Hilbert-scale product rule gives the exact norm identity with the shifted imaginary form. It can be proved by applying the finite norm derivative to \(P_Lu\), then sending \(L\to\infty\) since \(P_Lu\to u\) and \(P_Lu'\to u'\) in the respective time-integrated scale spaces. A difference with zero initial data has a nonincreasing squared norm by (11), hence uniqueness. Weak lower semicontinuity of the positive dissipation integral in the finite identity (12), together with the exact limiting identity, gives convergence of the squared norms at every fixed target. It follows that the entire shifted finite evolution converges strongly on fixed Hilbert inputs. In particular its limiting variational maps obey the ordinary ordered composition law at each strictly lower shift.

For the real finite evolution, fixed finite occupation vectors have uniformly bounded finite-row and finite-column images under the generator, and integrating the target and source derivatives gives uniform Lipschitz bounds on its two-time matrix elements against these tests. Density and the unitary bounds yield joint weak Arzelà–Ascoli compactness, with uniform convergence of each fixed matrix element along chosen subsequences. Every limiting family has continuous scalar pairings, norm at most one and adjoint reversal symmetry.

To identify all real weak subsequential limits, fix relative times \(s<t\), vectors \(\phi,\psi\) and a small real-shift interval in the drift region. The finite common-shift propagator for generator \(A(r+z)\) is holomorphic in \(z\). Its scalar matrix elements \(F_K(z)\) have modulus at most \(\|\phi\|\|\psi\|\) for real \(z\) and small lower shifts. The Cauchy–Riemann identity, integrated against a smooth compactly supported test \(g(x)\), yields
\[
 \left|\int g(x)[F_K(x-i\delta)-F_K(x)]\,dx\right|
      \le \delta\|\phi\|\|\psi\|\|g'\|_{L^1}.
\tag{13}
\]
Indeed \(\partial_\delta F_K(x-i\delta)=-i\partial_x F_K(x-i\delta)\), and one integration by parts transfers the derivative to \(g\). The bound holds uniformly in the cutoff. At every fixed positive \(\delta\) the shifted integrals have the unique limit from the variational argument. If two real weak limiting families differed, their continuous real-shift scalar functions would have the same distributions by taking the difference of (13) along the two subsequences and sending \(\delta\downarrow0\). Thus they agree pointwise. This establishes uniqueness on the whole closed time square, with the endpoints and diagonal obtained by continuity, and hence convergence of the full real hard total-occupation sequence uniformly on fixed matrix elements. Undoing the conformal time change and scalar phase preserves this uniqueness.

This also gives ordered composition for almost every intermediate real time. For completeness, the bounded common-shift analytic family on each fixed vector has strong Hilbert boundary values for almost every real shift, by the Hilbert-space Hardy boundary argument. On a disk the square-summable vector Taylor coefficients produce an \(L^2\) boundary function whose Poisson integral gives the analytic function. Its nontangential boundary convergence at Bochner Lebesgue points follows from the scalar kernel estimate applied to the norm of the difference. On lower half-disks this applies at every interior real diameter point outside a null set. Equation (13) identifies those boundary values with the continuous scalar real weak limit. Using a countable dense set of vectors and contractivity, the strong boundary convergence holds on all vectors for a common full-measure set of shifts. The composition of three ordered pairs passes to these strong boundary limits for almost every common real shift. Fubini in the two time differences and the common shift gives the composition identity for almost every ordered triple. For each good intermediate time the scalar products are separately continuous in the source and target by joint weak continuity and the fixed middle factor. Thus the identity holds for all ordered endpoints for almost every intermediate time.

The proof uses the actual interacting cubic and quartic on the two retained standing modes and the total-degree occupation cutoffs. Its proportional quartic drift yields a unique real weak limit through the coupled principal transition. Establishing all-time composition, boundary trace equations, compactness and the amount of norm loss for this two-oscillator limit requires additional estimates beyond the present form argument.

## Replay

Run the accompanying Python script with the standard library. Its exact Fourier computation extracts (4)–(5), and its rational tensor Bernstein subdivision verifies the first-threshold disjunction and proves (7)–(8). The script also checks the pure branches and mixed coefficients by independent evaluations from the pinned exact trace-jet source, and reuses the pinned single-standing Sturm certificate. From a standalone copy, pass the paths to the earlier trace-jet and single-standing scripts as the named arguments.

    python3 -B ch39-radiation-two-standing-drift.py --jet PATH_TO_JET --single-standing PATH_TO_SINGLE_STANDING

All 95 rational coefficient fixture comparisons and the first-threshold, drift and endpoint subdivision checks pass. The operator-limit argument follows from the analytic coercivity and the Hilbert-scale estimates above.
