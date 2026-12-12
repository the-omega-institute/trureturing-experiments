# Absolute out-vacuum stress and an exact-radiation obstruction

Prescribe spatially flat radiation on \(\eta>0\) and \(\mathbb R^3\), with \(a=A\eta\), \(A>0\). Put \(H=a'/a^2=A/a^2\), where the prime denotes conformal-time differentiation. For a scalar of mass \(m>0\) and any fixed curvature coupling \(\xi\), use the future positive-frequency state of the oscillator with \(\omega^2=k^2+(mA\eta)^2\) and unit Wronskian. Fix the absolute stress by on-shell fourth-order adiabatic subtraction, using the physical mass in the zeroth-order frequency. Then, as \(a\to\infty\),
\[
 \rho_{\rm out}=\frac{\hbar(211-882\xi)}{10080\pi^2m^2}H^6+O(a^{-16}),
 \qquad
 P_{\rm out}=\frac{3\hbar(211-882\xi)}{10080\pi^2m^2}H^6+O(a^{-16}).
\]
The coefficient agrees with Kaya and Tarman's sixth-order stress on radiation. The argument below bounds the remainder for the exact Whittaker out state after momentum integration. [Kaya and Tarman, Eq. (26)](https://arxiv.org/pdf/1104.5562#page=10) · [Beltrán-Palau et al., Eq. (22)](https://arxiv.org/pdf/2204.05404#page=5) · [Adiabatic and DeWitt–Schwinger subtraction](https://arxiv.org/abs/1412.7570)

## The uniform expansion

Set \(\zeta=(\eta\omega)^{-1}\), \(r=(mA\eta/\omega)^2\in[0,1]\). At fixed comoving \(k\),
\[
 \eta\,\partial_\eta\{\zeta^nQ(r)\}
  =\zeta^n\{2r(1-r)Q'(r)-n(1+r)Q(r)\},\qquad \eta\omega'/\omega=r .
\]
Choose \(W=\omega(1+\sum_{j=1}^4\zeta^{2j}Q_{2j}(r))\). The real polynomials are given recursively by canceling degrees \(2,4,6,8\) in
\[
 {\cal E}(W)=W^2-\omega^2+\frac{W''}{2W}-\frac34\left(\frac{W'}{W}\right)^2 .
\]
At a degree \(2j\), the new unknown appears only as \(2\omega^2\zeta^{2j}Q_{2j}(r)\). Indeed each prime contributes one factor \(1/\eta\) and the two derivatives in \({\cal E}(W)/\omega^2\) shift the degree by two. This gives \(Q_2=(5r^2-2r)/8\) and a unique polynomial at each next degree. The rational expressions are uniformly bounded after factoring the leading remaining power because \(r\in[0,1]\), \(\zeta\le(mA\eta^2)^{-1}\), and \(W/\omega\ge1/2\) for sufficiently large \(\eta\). In particular \({\cal E}(W)=O(\omega^2\zeta^{10})\), uniformly in \(k\).

Write \(X'=W\), \(v=W^{-1/2}u(X)\). The exact equation becomes \(u_{XX}+(1-{\cal E}(W)/W^2)u=0\). Since \(\omega\) is nondecreasing at fixed \(k\), the future integral of the perturbation is bounded by
\[
 C\int_\eta^\infty \sigma^{-10}\omega(\sigma)^{-9}\,d\sigma
    \le C\zeta(\eta,k)^9 .
\]
The sine-kernel Volterra equation with outgoing comparison \(e^{-iX}/\sqrt2\) is a contraction once this integral is less than \(1/2\). The same integral bound applies to its derivative using the cosine kernel. Thus \(u\) and \(u_X\) differ from the outgoing plane wave and its derivative by \(O(\zeta^9)\), uniformly in \(k\). At fixed \(k\), \(W-\omega=O(\omega\zeta^2)\) is future integrable, so the plane wave in \(X\) fixes the out solution up to a constant phase.

## Integrating the subtracted stress

Let \(F=|v|^2\), \(\mathcal H=1/\eta\), and let \(S_\rho,S_P\) be per-mode proper stress factors with overall multiplier \(\hbar/(2a^4)\) in \(d^3k/(2\pi)^3\). With the exact mode equation, the energy and pressure factors are
\[
\begin{split}
 S_\rho &= |v'|^2+\omega^2 F
        +(6\xi-1)(\mathcal H F'-\mathcal H^2F),\\
 S_P &= (1-4\xi)|v'|^2
      +\{4\xi\omega^2-k^2/3-(ma)^2+(1-6\xi)\mathcal H^2\}F
      +(6\xi-1)\mathcal H F'.
\end{split}
\]
For example, the pressure improvement is \(\xi a^{-4}(-F''+3\mathcal H F'-3\mathcal H^2 F)\), with \(F''=2|v'|^2-2\omega^2F\). At the \(W\) trial mode, the first-jet invariants are \(F=1/(2W)\), \(F'=-W'/(2W^2)\), \(|v'|^2=W/2+W'^2/(8W^3)\). Each exact stress factor differs from its value on these trial first jets by \(O(\omega\zeta^9)\). Eliminating \(F''\) by the exact equation changes the trial pressure through \(O(\omega\zeta^{10})\) terms, so the two forms give the same subtraction coefficients.

Expand these expressions in \(\zeta\) at fixed \(r\). Only even orders occur. The zeroth, second and fourth coefficients are the specified adiabatic subtractions. The sixth is \(\omega\zeta^6\) times a polynomial in \(r\), with remainder \(O(\omega\zeta^8)\), including the exact mode error. In the radial variable \(x=k/(ma)\), a coefficient \(\omega\zeta^{2j}r^\ell\) uses the moment
\[
 \int_0^\infty x^2(1+x^2)^{-(2j-1)/2-\ell}\,dx .
\]
For \(j=3\) the moment at \(\ell=0\) is \(1/3\) and each step in \(\ell\) multiplies it by \(2\ell/(2\ell+3)\). Including \(a^{-4}\), the remaining factor for \(j=3\) is \(H^6/m^2\), and the \(j=4\) bound integrates to \(O(H^8/m^4)\). The replay evaluates the energy polynomial and its moments with rational arithmetic. Write the resulting energy as \(c\,a^{-12}+O(a^{-16})\) and the pressure expansion as \(e\,a^{-12}+O(a^{-16})\). Integrate \(\rho'=-3\mathcal H(\rho+P)\) between \(\eta\) and \(2\eta\). The two leading coefficients satisfy \(-c=-(c+e)/4\) since \(\int_\eta^{2\eta}(A\sigma)^{-12}\,d\sigma/\sigma=(1-2^{-12})a^{-12}/12\). Thus \(e=3c\), without differentiating a remainder. This supplies the stated asymptotic without interchanging an unbounded formal series and the momentum integral.

## Consequence for the matched signed list

Use the same masses and signed weights as in the positive Mellin moment experiment, with its specified auxiliary-oscillator in state. [Mellin identity, state and relative energy](https://github.com/the-omega-institute/trureturing-experiments/blob/99e0496016f61b1530eb9f6e52732770ad37f8f3/experiments/quantum-geometry/radiation-spectral-dust/README.md) For massive entries take the absolute prescription above. If present, use the conformal vacuum for the massless conformal entries and the locally covariant conformal anomaly. On radiation the Euler density is \(-24H^4\), and the scalar conformal anomaly gives \(T^\mu{}_\mu=\hbar H^4/(240\pi^2)\) in signature \((-+++)\). The conservation law \(d(a^4\rho)/da=-a^3 T^\mu{}_\mu\) gives the curvature contribution \(\hbar H^4/(960\pi^2)\) and permits a homogeneous radiation term \(C a^{-4}\). This argument allows any finite value of \(C\). [AMM, Eqs. (2.9), (2.11b) and (3.2)–(3.3)](https://arxiv.org/pdf/0907.0823#page=16) · [Wald, conformally flat vacuum stress](https://www.sciencedirect.com/science/article/abs/pii/0003491678900404)

Include any constant proper energy in the total cosmological constant. The finite Einstein term scales as \(a^{-4}\). Four-dimensional local curvature-squared variations vanish on this geometry. The condition \(R=0\) eliminates the \(R^2\) variation, \(C_{\mu\nu\rho\sigma}=0\) eliminates the Weyl-square variation, and the Euler density has zero local variation. The Ricci and Riemann squared variations are combinations of these. For a signed list with nonnegative nonzero tensor cut and the two matched moments, the prescribed in state therefore has positive energy coefficient
\[
  D=\frac{\hbar A^{3/2}}{(2\pi)^3}\sum_i c_i m_i^{5/2}>0
\]
at order \(a^{-3}\). The signed massive out stress is \(O(a^{-12})\), the relative remainder is \(O(a^{-5})\), and the absolute massless stress is \(O(a^{-4})\). The cosmological constant must vanish for an exact radiation solution with decaying matter density. After imposing this, the proper \(00\) Einstein equation on that ansatz would equate a term of order \(a^{-4}\) to \(D a^{-3}+O(a^{-4})\) if all other sources are \(O(a^{-4})\). Multiplication by \(a^3\) rules out equality as \(a\to\infty\), for fixed positive Newton coupling. This obstruction uses a prescribed state and rules out the exact radiation history in the stated model. Determining a self-consistent alternative history requires solving the coupled equations with its own state evolution.

## The next massive order and a gapped positivity test

For the same exact out state and subtraction prescription, the order-eight coefficient is
\[
 \rho_{\rm out}=\frac{\hbar}{\pi^2}\left[
     \left(\frac{211-882\xi}{10080}\right)\frac{H^6}{m^2}
    +\left(-\frac{191}{480}+\frac{176\xi}{105}\right)\frac{H^8}{m^4}
    \right]+O(a^{-20}).
\]
The proper pressure multiplies the order-six coefficient by \(3\) and the order-eight coefficient by \(13/3\), respectively. For this estimate extend the trial frequency to degree ten. Its residual is \(O(\omega^2\zeta^{12})\), giving first-jet errors of relative order \(\zeta^{11}\) by the same future Volterra bound. The even trial terms of degree ten and higher are bounded after subtraction by \(O(\omega\zeta^{10})\) after retaining the two displayed coefficients. Their radial integral is \(O(H^{10}/m^6)\). Conservation over \([\eta,2\eta]\) now fixes the pressure at the two distinct powers \(a^{-12},a^{-16}\).

For the coefficient calculation write \(F=W/\omega\), \(B=\eta W'/W=r+\eta F'/F\). The formal series satisfy
\[
 \frac{{\cal E}(W)}{\omega^2}
    =F^2-1+\zeta^2\left(\frac{\eta B'}2-\frac B2-\frac{B^2}4\right),
 \qquad
 \frac{S_\rho}{\omega}
    =\frac{F+F^{-1}}2+\frac{\zeta^2}{F}
       \left(\frac{B^2}{8}-\frac{(6\xi-1)(B+1)}2\right).
\]
The replay takes the coefficient of \(\zeta^8\) using truncated rational series and the polynomial differentiation rule above. The radial moment at order eight is \(2/15\) for power zero of \(r\). Raising that power from \(\ell-1\) to \(\ell\) multiplies the moment by \((2\ell+2)/(2\ell+5)\). The same expansion independently reproduces the existing order-six polynomial. At the unique coupling \(211/882\) that cancels the sixth order, the eighth coefficient is \(4559/1481760>0\).

Now consider a finite signed **gapped** list \(m_i>0\), all prepared in the exact out state with one common \(\xi\). Write \(x_i=4m_i^2\) and \(w(s)=\sum_i c_i(1-x_i/s)_+^{5/2}\). Suppose \(w\) is everywhere nonnegative and is not identically zero. For every \(j>0\), substitution \(y=x_i/s\) gives the convergent identity
\[
 \int_0^\infty s^{-j-1}w(s)\,ds
   = \mathrm B(j,7/2)\sum_i c_i x_i^{-j}>0.
\]
The gap controls the low endpoint. The weight \(s^{-j-1}\) controls the high endpoint for each term. As \(w\) is continuous and positive somewhere, its weighted integral is positive. Both signed inverse mass moments \(\sum_i c_i m_i^{-2}\) and \(\sum_i c_i m_i^{-4}\) are therefore strictly positive. The proof permits either value of the two flat matching sums. A matched example is \(x_i=(1,2,3)\), \(c_i=(1,-2,1)\), with positive tensor cut by convexity of \(x\mapsto (1-x/s)_+^{5/2}\).

The signed massive out energy has a nonzero order-six term for \(\xi\ne211/882\), and a positive order-eight term at \(\xi=211/882\). The exact radiation proper \(00\) equation with only ideal classical radiation, ordinary local gravitational terms, these fields, and total cosmological constant fixed to zero cannot hold on a whole late-time interval. Both background Einstein energy and classical radiation scale as \(a^{-4}\), and curvature-squared variations vanish here. Equality would first match their \(a^{-4}\) coefficients and would require the first nonzero vacuum coefficient to vanish. This result uses a common massive curvature coupling and the out-state prescription. Independent curvature couplings, more general massive states, or additional source terms require other conditions.

## Different curvature couplings can cancel two orders with both cuts positive

The common-coupling assumption matters. Take the matched gapped triple \(x=(1,2,3)\), \(c=(1,-2,1)\), at the common coupling \(\xi_*=47/200\). Its tensor cut is nonnegative by convexity. For the scalar cut write \(u=2(1-6\xi_*)=-41/50\) and use the numerator
\[
 U_*(s)=\sum_i c_i(x_i+us)^2(1-x_i/s)_+^{1/2}.
\]
On \(1<s\le2\) only the first term contributes, so the numerator is nonnegative. On \(2\le s\le10/3\) put \(v=41s/50\). The inequality \(v-1>\tfrac32 |2-v|\) holds at both endpoints and hence through the interval, since it is equivalent to two strict affine inequalities. This and \(\sqrt{1-1/s}>\sqrt{1-2/s}\) show that the first term exceeds the magnitude of the second. The third term is nonnegative. For \(s\ge10/3\) put \(y=1-x/s\), \(d=9/50\). On \(x\in[1,3]\) the function \((x-v)^2\sqrt{1-x/s}=s^2(y-d)^2\sqrt y\) has second \(x\)-derivative
\[
 \frac{15y^2-6dy-d^2}{4y^{3/2}} .
\]
Its numerator is positive and increasing for \(y\ge1/10\). Convexity then gives a positive second difference. Thus the base scalar cut is nonnegative for every \(s>0\).

Add three same-mass pairs at thresholds \(\lambda,2\lambda,3\lambda\), each with signed weights \(+1,-1\) and \(u_+=-1-L/4,\ u_-=-1+L/4\), where the three \(L\) values are \(D(1,-2,1)\). Their combined tensor cut vanishes. Their combined scalar numerator is \(Ds^2\) times the second difference of \((1-x/s)_+^{3/2}\) over those thresholds, which is nonnegative for \(D>0\). The pair construction also preserves the four mixed local heat moments of the base triple. Its signed change in curvature coupling at one threshold is \(\Delta\xi=L/24\). [Three-threshold curvature completion and its four mixed moments](https://github.com/the-omega-institute/trureturing-experiments/blob/136b2bd79e7107179f7db0603b8790dc8450dfa2/experiments/quantum-geometry/radiation-curvature-moment-subtraction/README.md)

For \(j\ge1\) let \(C_j(\xi)=A_j+B_j\xi\) be the out energy coefficient multiplying \(\hbar H^{2j+4}/(\pi^2m^{2j})\). Affine dependence follows because the mode equation on radiation is independent of \(\xi\) and the stress is affine in \(\xi\), including its subtraction. Set \(M_j=\sum_{i=1}^3 c_i i^{-j}\). The combined coefficient after summing species is
\[
 4^j M_j\left(C_j(\xi_*)+\frac{B_jD}{24\lambda^j}\right).
\]
The two equations for cancellation at \(j=1,2\) have a positive solution. In fact, writing \(t_j=-C_j(\xi_*)/B_j\), one has \(t_1,t_2>0\), and
\[
 \lambda=\frac{t_1}{t_2}=\frac{262592}{148617},\qquad
 D=24\lambda t_1=\frac{97946816}{546167475}.
\]
Both displayed orders cancel exactly.

The same trial recurrence gives \(C_3(\xi)=56459/3696-(3585/56)\xi\). The radial moment for its zeroth power of \(r\) is \(8/105\), with multiplier \((2\ell+4)/(2\ell+7)\) at each successive power \(\ell\). Use a trial frequency through degree twelve so the exact first-jet error starts at relative degree thirteen and the integrated remainder is \(O(a^{-24})\). The resulting signed proper energy and pressure start at order \(H^{10}\), with positive energy coefficient \(3057766711105/419273293824\) in \(\hbar H^{10}/\pi^2\) units and pressure coefficient \(17/3\) times that value by conservation. This example cancels the first two orders while preserving both flat cuts and the local matching conditions. The first nonzero vacuum term still obstructs exact radiation in this example under the same source assumptions. The calculation leaves open other species lists and their full curved response.

## A moment obstruction for positive superpositions of the paired stencil

Keep the base triple and coupling \(\xi_*=47/200\) above. Allow any finite sum of the same paired stencil at scales \(\lambda_\nu>0\) and with strengths \(D_\nu>0\). Each stencil separately preserves the tensor cut and the four mixed heat moments, and contributes nonnegative scalar cut. In this class the combined out energy coefficient at order \(H^{2j+4}\), in units \(\hbar/\pi^2\), is
\[
 4^j M_j B_j\left(\sum_\nu w_\nu z_\nu^{j-1}-t_j\right),
 \qquad
 z_\nu=1/\lambda_\nu,\qquad w_\nu=D_\nu z_\nu/24>0,\qquad
 t_j=-C_j(\xi_*)/B_j .
\]
Here \(M_j>0\) by convexity of \(x\mapsto x^{-j}\). The same WKB recursion at degree twelve gives \(C_4(\xi)=-20178681/20020+(46208/11)\xi\), checked below with rational arithmetic. Using the trial through degree fourteen bounds the remainder after this coefficient by \(O(a^{-28})\). For \(j=1,2,3,4\) the target moments are
\[
 (t_1,t_2,t_3,t_4)
 =\left(\frac{373}{88200},\frac{337}{140800},
         \frac{17113}{4732200},\frac{2077597}{420492800}\right).
\]

A positive moment sequence of this form must satisfy \(t_2t_4\ge t_3^2\) by Cauchy–Schwarz applied to \((\sqrt{w_\nu z_\nu})_\nu\) and \((\sqrt{w_\nu z_\nu^3})_\nu\). The exact target instead gives
\[
 t_2t_4-t_3^2=-\frac{754370287696589}{602649388573360128000}<0.
\]
Consequently this class cannot cancel all four vacuum orders. If it cancels the first three, its predicted fourth moment is at least \(t_3^2/t_2>t_4\). Since \(B_4=46208/11>0\), the remaining \(H^{12}\) coefficient is strictly positive.

Three cancellations are achievable. Put \(z_1=1/4\), \(z_2=(t_3-z_1t_2)/(t_2-z_1t_1)\), \(w_2=(t_2-z_1t_1)/(z_2-z_1)\) and \(w_1=t_1-w_2\). These rational parameters satisfy \(0<z_1<z_2\), \(w_1,w_2>0\), and \(\sum_\nu w_\nu z_\nu^{j-1}=t_j\) for \(1\le j\le3\). At these parameters the surviving energy coefficient equals \(22421312230114227005/8453828530865718\) in units \(\hbar H^{12}/\pi^2\). Thus three is the maximum number of consecutive cancellations starting at sixth order in this positive superposition with fixed base triple and coupling. Other positive scalar cut constructions can produce signed or different curvature moment profiles, so this bound is specific to the stated stencil class.

## Four cancellations with a different base coupling

Keep the threshold triple and the class of positive scaled paired stencils. Allow its base coupling \(\xi_*\) to vary. In this class four consecutive out-vacuum orders can cancel, and five cannot. Here is a choice with nonnegative tensor and scalar cuts.

The fifth coefficient uses the same WKB recurrence and gives
\[
 C_5(\xi)=\frac{615010141}{6006}-\frac{425195549}{1001}\xi .
\]
Taking the trial frequency through degree sixteen bounds the exact integrated remainder after the \(H^{14}\) term by \(O(a^{-32})\). Write \(r_j=-A_j/B_j\) for the zero of \(C_j\), so that \(t_j=r_j-\xi_*\). If the first two orders cancel with positive stencil strengths, \(t_2>0\), because it is the integral of the positive inverse scale against positive weights. Hence \(\xi_*<r_2=1337/5632\).

For any such measure, the matrix with entries \(t_{i+j+1}\) for \(0\le i,j\le2\) must be positive semidefinite if all five orders cancel. Its determinant is affine in \(\xi_*\), since changing \(\xi_*\) adds the same constant to every entry. Exact arithmetic gives a strictly positive slope. At \(\xi_*=r_2\) the determinant is already negative, as the replay verifies using the five coefficients. Therefore it is negative for every \(\xi_*<r_2\). This excludes five cancellations for any base coupling in the specified class.

Choose \(\xi_*=11/50\) and use \(t_1,\ldots,t_4\) at this value. Let \(\Delta=t_1t_3-t_2^2>0\) and set
\[
 S=\frac{t_1t_4-t_2t_3}{\Delta},\qquad
 P=\frac{t_2t_4-t_3^2}{\Delta}.
\]
The roots \(z_1,z_2\) of \(z^2-Sz+P=0\) lie in the disjoint rational intervals \((46,47)/10^4\) and \((10711,10712)/10^4\), respectively. The replay checks the two endpoint sign changes and that \(t_2/t_1\) lies between the intervals. Take \(w_2=(t_2-z_1t_1)/(z_2-z_1)\), \(w_1=t_1-w_2\). These weights are positive and match the zeroth and first moments by construction. The quadratic identity at the nodes and the definitions of \(S,P\) give the next two moments \(t_3,t_4\). Thus the two stencils with \(\lambda_\nu=1/z_\nu,\ D_\nu=24w_\nu/z_\nu\) cancel the first four out-vacuum orders.

For this choice the first nonzero coefficient is at \(H^{14}\). The fifth predicted moment is \(St_4-Pt_3\), which exceeds \(t_5\). One way to see the sign is the Schur complement of the degree-one moment matrix, whose determinant is \(\Delta>0\). The determinant of the full target is \(\Delta(t_5-St_4+Pt_3)<0\). Since \(B_5<0\), the surviving energy coefficient is negative. More generally any positive stencils matching the first four moments have fifth moment at least \(St_4-Pt_3\), by integrating \((z^2-Sz+P)^2\ge0\). The exact radiation equation for this model still has a nonvanishing vacuum term.

### Scalar cut certificate for \(\xi_*=11/50\)

The base tensor cut is nonnegative by convexity. For the scalar cut use \(u=-16/25\) in the base numerator \(U_*\). It is nonnegative on \(0<s\le2\), where only the first species can contribute. For \(5/2\le s\le4\), put \(v=16s/25\). The inequality \(v-1\ge (3/2)|2-v|\) at both endpoints implies the same inequality across the interval. The first species then dominates the magnitude of the second, since \(9/4>2\) and \(\sqrt{1-1/s}>\sqrt{1-2/s}\). For \(s\ge4\), \(y=1-x/s\ge1/4\) on \(x\in[1,3]\), and the same second derivative test as above with \(d=9/25\) is positive. The base numerator is therefore positive on \(s\ge5/2\). It is negative at \(s=9/4\), where it equals \((121\sqrt{5}-392)/1875\).

For \(2\le s\le5/2\) the first term is at least \(0.28^2(0.7)\) and the magnitude of the negative term is at most \(2(0.72)^2(0.45)\). These bounds follow by enclosing \(v\) and the two square roots over the entire interval. Hence \(U_*(s)\ge-0.41168\). The node enclosure of the larger inverse scale gives \(0.93<\lambda_2<0.94\) and \(D_2>0.36\). On \(2\le s\le5/2\), \(2\lambda_2<s<3\lambda_2\), and its scalar numerator is \(D_2\sqrt{s}\,J(s)\), where
\[
 J(s)=(s-\lambda_2)^{3/2}-2(s-2\lambda_2)^{3/2}.
\]
The sign of \(J'(s)\) agrees with that of \(7\lambda_2-3s\), so the minimum is at an endpoint. At \(s=2\), \(J>1.06-2(0.14)(0.375)>0.9\). At \(s=5/2\), \(J>1.56(1.24)-2(0.64)(0.8)>0.9\). As \(\sqrt{s}>1.4\), this stencil contributes more than \(0.36(1.4)(0.9)=0.4536\) over the entire interval. Every other stencil adds a nonnegative numerator. This proves that the combined cuts are nonnegative on the positive spectral axis. Each stencil preserves all four mixed heat moments. The sharp bound of four consecutive cancellations here applies to the given base threshold triple and positive scaled paired stencils.

## Translated stencils cancel six orders

Fix the base thresholds \((1,2,3)\), their weights \((1,-2,1)\), and the base coupling \(\xi_*=23/100\). Use positive paired stencils with thresholds \((x-\delta,x,x+\delta)\) for any \(x>\delta>0\), allowing different widths. The sharp cancellation count in this class is six. A construction uses three stencils with a sufficiently small fixed common width. Both flat cuts stay nonnegative, and the four mixed heat moments stay intact. The surviving signed out energy after six cancellations starts at \(H^{18}\) with a negative coefficient.

Write \(v_j=24M_j(r_j-\xi_*)/[j(j+1)]\), with \(r_j=-C_j(0)/B_j\) and \(M_j\) as above. Two integrations of the second derivative give the exact finite-width identity
\[
 \frac{(x-\delta)^{-j}-2x^{-j}+(x+\delta)^{-j}}{j(j+1)}
   = \int_{-\delta}^{\delta}(\delta-|u|)(x+u)^{-j-2}\,du .
\]
Push the measure \(D(\delta-|u|)(x+u)^{-3}\,du\) forward by \(z=(x+u)^{-1}\) for each strength \(D>0\) and sum the measures. Its moments \(\mu_{j-1}=\int z^{j-1}\,d\mu\) produce the energy coefficient
\[
 \frac{4^j B_j j(j+1)}{24}(\mu_{j-1}-v_j)
\]
at order \(H^{2j+4}\), in units \(\hbar/\pi^2\). The recurrence gives
\(C_6(\xi)=-197150392627/13260+(5590902528/91)\xi\) and
\(C_7(\xi)=255162185210573/87210-(1024429144423/85)\xi\).
Use a trial through degree twenty for the exact \(O(a^{-40})\) integrated remainder following \(H^{18}\).

The replay checks the leading principal minors of the two matrices \((v_{i+j+1})_{0\le i,j\le2}\) and \((v_{i+j+2})_{0\le i,j\le2}\) as strictly positive. The four-by-four unshifted determinant is strictly negative. Let \(K\) be the three-by-three unshifted matrix, \(b=(v_4,v_5,v_6)^\top\). If the first six moments match, nonnegativity of the square of \(z^3-(1,z,z^2)K^{-1}b\) gives \(\mu_6\ge b^\top K^{-1}b>v_7\). The second inequality follows from the negative determinant. Thus no seven cancellations are possible at any positive widths, and \(B_7<0\) makes the surviving coefficient negative.

For existence at small widths, use the moment functional \(\ell(z^j)=v_{j+1}\) through degree five. On polynomials of degree at most two give it inner product \(\langle p,q\rangle=\ell(pq)\), and define \(T\) by \(\langle p,Tq\rangle=\ell(zpq)\). The two positive definite matrices make \(T\) self-adjoint and positive. It satisfies \(T1=z\) and \(T^21=z^2\), so \(1\) is cyclic. Its eigenvalues \(z_i\) are three distinct positive numbers and the projection weights \(w_i\) of \(1\) onto the corresponding unit eigenvectors are strictly positive. The spectral moments of \(1\) equal the six prescribed moments. For powers through four use inner products of \(1,T1,T^21\). For power five use \(\langle T^21,T T^21\rangle\). This gives the three-node Gaussian formula for these moments. [Gaussian quadrature via eigenvalues](https://dlmf.nist.gov/3.5.vi)

For the finite-width stencils take centers \(x_i=1/z_i\) and strengths \(D_i=w_i/(\delta^2z_i^3)\). In terms of \(z_i,w_i,\delta\), the six exact moment expressions extend analytically to \(\delta=0\) by the tent integral above. At zero width they are \(\sum_i w_i z_i^k\) for \(0\le k\le5\). A vector in the null space of the transpose of their Jacobian represents a polynomial \(P\) of degree at most five with \(P(z_i)=w_iP'(z_i)=0\) at the three distinct nodes. Only the zero polynomial has those six root multiplicities. The implicit function theorem therefore gives positive centers and strengths satisfying the exact finite-width equations near these nodes. Fix the width before taking the late-time limit.

For the base scalar cut, set \(u=-19/25\). On \(s\le2\) only the first species can contribute. For \(2\le s\le40/19\) its term exceeds \(0.52^2(0.7)\), while the magnitude of the second is below \(2(0.48)^2(0.224)\). For \(40/19\le s\le15/4\), \(v=19s/25\) satisfies \(v-1\ge(3/2)|2-v|\) by the endpoint inequalities. The first term then dominates the second. Above \(15/4\) use the convexity test with \(y\ge1/5\), \(d=6/25\). These bounds give a nonnegative base scalar cut. Each added stencil contributes a nonnegative scalar cut by the second-difference formula and preserves the tensor cut and mixed moments as before.

## Replay

Run from this directory.

    python3 ch39-radiation-out-vacuum.py

The replay checks the sixth- and eighth-order coefficients at four couplings, the inverse mass moments, and the exact fixtures canceling two and three orders. It verifies the moment obstructions, the four-order construction, and the rational bounds for its scalar cut. The translated construction is checked by exact Hankel determinants and a numerical finite-width replay.
