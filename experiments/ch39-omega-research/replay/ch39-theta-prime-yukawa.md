# A fixed prime-19 twist splits the density-compressed Yukawa spectrum

For the theta triple on the marked product torus, take the Bradlow limit from inside the condensed phase. Insert the normalized condensate density into the matched local neutral Yukawa vertex. With periodic spin, zero additional flat offsets, fixed auxiliary connection \(2\pi x\,dX\), and the positive \(y\)-cycle twist \(19^{i\gamma_{11431}}\), both ratios to the smallest singular value change in each charged channel. This holds for every one of the nine scalar eigencharacters, on both the square and the fixed-volume minimum with area ratio \(1:3\). At zero twist one of the three character classes has an exact double lowest eigenvalue. The specified twist gives three distinct eigenvalues in all classes. The largest ratio is less than \(1.004172\) on the square and \(1.002154\) on the shape minimum, even for arbitrary matched flat offsets and every twist angle. [Theta triple and metrics][triple] · [Axis and Bradlow limit][holonomy] · [Charged pairing][matched]

## Background, pairing, and the relative translation

Use unit periods \(z=(x,y,X,Y)\). The unit-charge connection has reference \(A_{B,0}=2\pi(x\,dy+3X\,dY)\). For the auxiliary line of class \(dx\wedge dX\), choose \(A_0=2\pi x\,dX\). The charged left weights are \(B A^m\), with \(m=2,-1,-3\) for up, down and charged leptons respectively. Their right partners are the connection-level duals with the same spin structure. The neutral weight has \(m=0\). The scalar has \(B^3\) with degrees \((3,9)\). Turn the \(B\) holonomy around the positive \(y\) cycle by \(\theta\) radians, with \(\delta=\theta/(2\pi)\). The scalar density translates by \(+\delta\) in \(x\) under pullback. The prescribed flat increment on \(BA^m\) is \(2\pi\delta\,dy\). [Weight and auxiliary conventions][weights] · [Oriented twist][holonomy]

At constant flux the reference probe potential is \(A_{m,0}=2\pi(x\,dy+3X\,dY+m x\,dX)\). Pullback by \(v_m=(\delta,0,0,m\delta/3)\), followed by the cover phase \(e^{-2\pi i m\delta X}\), gives the required potential \(A_{m,0}+2\pi\delta\,dy\) and preserves the original bundle deck rules. In fact \(x\mapsto x+1\) has multiplier \(e^{2\pi i(y+mX)}\) and \(X\mapsto X+1\) has multiplier \(e^{6\pi iY}\). The extra phase cancels the change in the latter rule. Translating the probe back therefore leaves the normalized density multiplier \(p_j(z-(0,0,0,m\delta/3))\), where \(j\) denotes the scalar eigencharacter. A constant offset with flat coefficient \(2\pi b\) on the left probe similarly adds its unique real-lift translation \(u\) satisfying \(u^\mathsf{T}F_m=b^\mathsf{T}\), where \(F_m\) is the skew matrix of \(dA_{m,0}/(2\pi)\). This adds \(e^{-2\pi i k\cdot u}\) to each Fourier term. Choosing other integral representatives of the flat character conjugates the matrices by the corresponding large gauge maps. For a transported auxiliary connection the increment also contains \(2\pi m\delta\,dX\), so the entire probe translates by the scalar displacement and the ratios are constant along that orbit. For \(m=0\) the specified fixed-auxiliary orbit likewise gives constant ratios.

Write \(C=e^2\tau-\Lambda F_{B^3,0}\). By the mean-zero Bradlow reduction, \(p_C=e^2\sum |s_i|^2/C=p_j+O(C)\) uniformly, where \(p_j=\sum|s_i^0|^2/3\) has mean one. The same reduction controls the coexact connection perturbation by \(O(C)\) in the uniform norm. The flat-background Dirac kernel is spectrally isolated. Its orthogonal projection converges in norm under this bounded perturbation by the resolvent identity on a fixed contour around zero, because the three exact chiral zero modes persist and the contour projection has constant rank. The dual spin pairing identifies the integrated Yukawa matrix up to transpose and a common coupling with multiplication by \(p_C\) compressed to that kernel. Consequently the limiting intrinsic ratios are the ordered eigenvalue ratios of the compressed \(p_j\), which is uniformly positive. The unnormalized density vertex has a common factor \(C/e^2\). For independently twisted left and right probes one must specify the additional flat-line pairing or a compensating vertex. The scalar density construction uses the dual pairing throughout. [Reduction and persistent chiral multiplicities][holonomy] · [Chiral gap][triple] · [Compression from the matched local vertex][matched]

## Fourier coefficients and the three-dimensional probe

For the convention \(\widehat p(k)=\int e^{-2\pi i k\cdot z}p(z)\,dV\), let
\[
g=(1,1,1,2),\qquad D=(3,3,9,9),\qquad
\mathcal L=\{k\in\mathbb Z^4:\ k\equiv t g\bmod D,\ t\in\mathbb Z/9\}.
\]
The Weyl matrices on a degree-\(d\) factor obey \(W_d(k_1,k_2)e_r=e^{-2\pi i k_1(r-k_2/2)/d}e_{r-k_2}\), with indices modulo \(d\). If \(a=(k_1-r_1)/d,\ b=(k_2-r_2)/d\) are integers, then
\[
W_d(k_1,k_2)=(-1)^{r_1b+r_2a+dab} W_d(r_1,r_2).
\tag{1}
\]
On the scalar space \(W(g)^9=-I\), since \(W(g)^9=W(9g)\) and the degree-\(3,9\) signs at \(9g\) are \((-1)^{27+18}\). Define \(j\in\mathbb Z/9\) by the eigenvalue \(e^{\pi i(2j+1)/9}\) of \(W(g)\). For \(k\in\mathcal L\), let \(s(k,t)\) be the product of the signs in (1) comparing \(k\) with \(tg\) on the two scalar factors. With \(a(k)=\exp[-\pi(3k_x^2+3k_y^2+k_X^2+k_Y^2)/18]\) one obtains
\[
\widehat p_j(k)=s(k,t)a(k)e^{\pi i(2j+1)t/9}\quad(k\in\mathcal L),\qquad
\widehat p_j(k)=0\quad(k\notin\mathcal L).
\tag{2}
\]
Indeed the trace of \(P_j W(k)\) vanishes outside \(\mathcal L\) by the character inversion for the rank-three scalar eigenspace, and \(W(k)\) acts by a scalar on it inside \(\mathcal L\). Thus (2) gives the exact spatial support, including nonvanishing on every allowed mode. [Scalar derivation][triple]

To compress a character on the probe, shear the marking to \((x,y+mX,X,Y)\). The potential splits into degree \(1,3\) and the integer covector becomes \(\ell=(k_x,k_y,k_X-m k_y,k_Y)\). The physical metric enters through the form factor
\[
b_m(k)=\exp[-\tfrac{\pi}{2} k_{\rm phys}^{\mathsf T}|F_m|^{-1} k_{\rm phys}],
\qquad |F_m|=(-F_m^2)^{1/2},
\tag{3}
\]
where \(F_m\) in (3) is expressed in a physical orthonormal frame. The operator corresponding to \(e^{-2\pi i k\cdot z}\) is \(b_m(k)W_{1,3}(\ell)\). To see this, let \(\nabla=d-iA_{m,0}\), write \(M_{-k}\) for that character, and solve \(F_m v=-k\) in the original coordinates. Since \([\nabla_w,\nabla_v]=-2\pi i F_m(w,v)\), the unitary \(M_{-k}e^{\nabla_v}\) commutes with every constant covariant derivative. In the sheared gauge its explicit action is translation by \(v\) with the Landau phases in (1). On the reference space with product metric in the sheared coordinates this follows by shifting the integration variables of the theta basis. The same representation acts on the actual Dirac kernel. In detail, the degree-one factor contributes scalars and the two degree-three generators \(W_3(1,0),W_3(0,1)\) have cube \(I\) by (1). Their commutator is a primitive cube root of unity, so their three-dimensional representation is unique up to a unitary basis change, by diagonalizing the first generator and using the second to cycle its eigenlines. The same deck rules fix the scalar values of all central modes. In each physical magnetic plane the Dirac kernel lies in the oscillator vacuum, with a fixed spin line. The two normalized annihilation operators are \((\nabla_{u_i}+i\nabla_{w_i})/\sqrt{4\pi\nu_i}\), with \(\nu_i\) the positive magnetic block coefficients. This follows from the Pauli square and the magnetic Laplace lower bound. Writing \(e^{-\nabla_v}\) in creation/annihilation order using their scalar commutator gives its vacuum compression \(e^{-\pi\sum_i \nu_i |v_i|^2/2}I\). Substituting \(F_m v=-k\) yields (3), with \(M_{-k}=(M_{-k}e^{\nabla_v})e^{-\nabla_v}\). [Physical magnetic planes and kernel dimensions][weights]

Here \(\nu_1\nu_2=3\). With \(S=\nu_1^2+\nu_2^2\), equation (3) uses
\[
|F_m|^{-1}=\frac{(S+3)I+F_m^2}{3\sqrt{S+6}} .
\tag{4}
\]
This follows on each plane from \(\nu_1+\nu_2=\sqrt{S+6}\). The frame-adapted coefficients are \(F_{12}=1,F_{34}=3\) for the square and \(F_{12}=F_{34}=\sqrt3\) at \(1:3\). In both frames \(F_{13}=m\). In the latter case the physical covector rescales its first two coordinates by \(3^{1/4}\) and its last two by \(3^{-1/4}\).

## Exact allowed harmonics and eigenvalues

Write \(V_m=W_3(1-m,2)\) on the second probe factor. Its cube is \(I\) and its three characters are distinct, by the trace of its first and second powers. From the congruences in (2), all probe matrices lie in \(\operatorname{span}\{I,V_m,V_m^2\}\). In the second probe factor the residue of \(\ell\) is \(t(1-m,2)\bmod3\). Compressing the positive character of (2) uses \(W_{1,3}(-\ell)\). Its sign \(r_m(k,t)\) is the product of \((-1)^{k_xk_y}\) from degree one and the sign in (1) comparing \((k_X-mk_y,k_Y)\) to \(((1-m)t,2t)\) in degree three. On the \(V_m\) eigenvector with eigenvalue \(e^{2\pi i b/3}\), the density eigenvalue at zero additional offsets is
\[
\lambda_{j,b}^{(m)}(\theta)=
\sum_{k\in\mathcal L} a(k)b_m(k)s(k,t)r_m(k,t)
\exp\!\left(i\pi (2j+1-6b)t/9-i m k_Y\theta/3\right).
\tag{5}
\]
The series converges absolutely. The zero mode contributes one, and each opposite pair contributes twice its real part. The trace keeps exactly the modes \(t\equiv0\bmod3\). In particular, the trace selects \(k_Y\in3\mathbb Z\). These conclusions concern eigenbranches in the common character basis. Sorting can alter Fourier support through eigenvalue crossings.

For each integer \(w=k_Y\), one has \(t\equiv5w\bmod9\). In (5), \(s(k,t)r_m(k,t)=(-1)^{t+md k_y}\) for \(d=(w-2t)/9\), by substitution in (1). The quadratic exponent factors into a form in \((k_x,w)\) and another in \((k_y,k_X)\), because the only mixed entries of \(F_m^2\) connect those pairs. The sum at fixed \(w\) is therefore a positive sum over \(k_x\), times the common phase and a sum over \(k_y\equiv t\bmod3,\ k_X\equiv t\bmod9\). When \(mw\) is even the latter has constant sign. When \(mw\) is odd it has the alternating sign \((-1)^{k_y}\), up to the constant sign \((-1)^t\). The certificate encloses this signed two-dimensional Gaussian sum away from zero for each of the nine residues for both odd \(m\) and both metrics. Thus every \(w\in\mathbb Z\) occurs in each labelled eigenbranch, and the trace contains precisely the \(w\in3\mathbb Z\) harmonics, for these fixed offsets and \(m\ne0\). Its fundamental angle frequency is \(|m|\), compared with \(|m|/3\) on each branch. A \(2\pi/|m|\) angle shift permutes the three branches, so all symmetric spectral quantities have that period. The inverse sign of the \(Y\) displacement in (5) corresponds to the specified positive \(y\) holonomy.

The spectra for \(j,j+3,j+6\) coincide by permuting \(b\). At \(\theta=0\), (5) pairs the sampled effective character \(j-3b\) with \(-1-(j-3b)\), since all its other coefficients are real. The classes \(j=0,2\bmod3\) coincide at \(\theta=0\). In the class \(j=1\bmod3\), the effective characters 1 and 7 coincide at \(\theta=0\), and the certificate places both strictly below the remaining eigenvalue. The fixed nonzero angle removes this double eigenvalue.

## Directed intervals and range

FLINT's indexed zero routine gives \(\gamma_{11431}\in(11089.736464634528,11089.736464634531)\), so \(\delta\bmod1\in(0.894682994910,0.894682994913)\). The table shows an example at \(1:3\) in class \(j=1\bmod3\). Each pair gives \((\sigma_2/\sigma_1,\sigma_3/\sigma_1)\) in increasing singular-value order. Displayed open intervals are rounded outward from the replay data.

| Channel | Zero twist | Fixed prime-19 twist |
| --- | --- | --- |
| Up | \(1,\ (1.00030878858,1.00030878860)\) | \((1.00021366984,1.00021366986),\ (1.00031501852,1.00031501854)\) |
| Down | \(1,\ (1.00160709701,1.00160709703)\) | \((1.00079263186,1.00079263188),\ (1.00185004970,1.00185004973)\) |
| Charged lepton | \(1,\ (1.00029052908,1.00029052911)\) | \((1.00023390344,1.00023390347),\ (1.00032597983,1.00032597986)\) |

The certificate gives all 18 two-ratio comparisons and shows both changes are nonzero in each row. It also uses \(\|T_{p_j}-I\|\le\sum_{k\ne0}a(k)b_m(k)\), an angle-independent bound valid for arbitrary matched flat offsets. In \(|k_i|\le18\) there are 11,728 opposite pairs. For the complement, all mode weights are bounded by \(e^{-|k|^2/6}\). The union bound across four axes, with both signs and the other three entire one-dimensional sums each bounded by \(1+2/(e^{1/6}-1)\le13\), gives
\[
\frac{8\cdot13^3 e^{-19^2/6}}{1-e^{-39/6}}<1.4\times10^{-22}.
\]
The two-dimensional signed sums admit the same bound since two coordinates are zero. The replay adds that error as a ball before sorting lower and upper eigenvalue endpoints and dividing positive intervals. Run with Python 3, python-flint 0.9.0 and FLINT 3.6.0. The fixture gives integer-endpoint intervals in units of \(10^{-12}\) and pins the direct model inputs via SHA-256. [Replay](ch39-theta-prime-yukawa.py) · [Certificate](ch39-theta-prime-yukawa.json) · [Indexed zero routine](https://github.com/flintlib/flint/blob/8d5454b96761fafe4d5a9da76a369a602f500f49/doc/source/acb_dirichlet.rst#L725-L740)

~~~sh
python3 -B ch39-theta-prime-yukawa.py
~~~

This is a written model derivation with directed numerical bounds for part of the third unification question. The uniform near-unity bound excludes a five-order hierarchy within a charged channel for this single density vertex. It retains the previously established three chiral modes and gives their relative Yukawa strengths for one specified density vertex. A derivation of the vertex, auxiliary offsets, scalar eigencharacter and prime-zero input from the microscopic action remains open, as do the physical flavor fit and weak mixing. The calculation supplies no new determination of the gravitational equation, gauge thresholds, or quantum proton stability. The source model's chiral count uses its fixed flux sector. [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

[triple]: https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-theta-triple-all-couplings.md
[weights]: https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-vortex-seven-chiral-kernels.md
[matched]: https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-matched-neutral-yukawa.md
[holonomy]: https://github.com/the-omega-institute/trureturing-experiments/blob/9edb59975631295c9f001a9a7f455b77d8dd8e75/experiments/ch39-omega-research/replay/ch39-vortex-zeta-holonomy.md
