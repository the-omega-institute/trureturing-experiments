# Moving characteristic directions obstruct full-domain strong Schrödinger evolution

Consider the marked ADM radiation quartic restricted to one inversion-even standing scalar mode in the regular zero-circulation sector of the flat coordinate \(2\pi\)-torus. Keep the positive linear oscillator and the pure degree-four Wick term at a fixed nonzero real coupling. Use a smooth fixed identification of the oscillator Hilbert space along the expanding conformal-time background. At the first critical background \(X_1\simeq0.109821497\) a pair of real projective characteristic directions is born from one double direction of the principal quartic. On the open interval \((X_1,X_2)\), where \(X_2\simeq0.112300856\), the two real roots are simple and the complementary pair is nonreal. The symmetric minimal operator has deficiency indices \((2,2)\) there. [Quartic and open-interval classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Critical-root classification](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/README.md) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2444)

On a sufficiently short postcritical time interval both real directions move in any smooth quadrature chart extending across \(X_1\). A continuously differentiable \(L^2\) trajectory \(u(t)\) satisfying the instantaneous Schrödinger equation in maximal differential domains must have zero oscillatory boundary trace throughout such an interval. In particular it belongs to the minimal operator domain at each of its times. It follows that no unitary propagator can transport the full instantaneous self-adjoint extension domains onto one another with continuously differentiable strong Schrödinger solutions on those domains. This conclusion holds for every choice of instantaneous extension phase, including extensions coupling the two configuration ends. The obstruction concerns actual time differentiability of states in the fixed Hilbert space. Weak evolution or evolution defined on a smaller core remains open.

## Differential expression and moving roots

Write \(D=-i\partial_q\) on \(L^2(\mathbb R,dq)\). In a fixed oscillator chart the Hamiltonian \(H_t\) is the Weyl quantization of
\[
 P_{4,t}(q,\xi)+P_{2,t}(q,\xi)+g_t,
\]
where \(P_{j,t}\) are real homogeneous polynomials of degrees \(j=4,2\), and the coefficients vary smoothly in time \(t\). The positive conformal normalization and smooth linear canonical scalar quadrature transformation of the radiation Hamiltonian are included in these coefficients. Define
\[
 p_t(y)=P_{4,t}(1,y),\qquad p_{2,t}(y)=P_{2,t}(1,y).
\]
Choose the configuration axis by a constant canonical rotation if needed so that the first double direction is finite and the coefficient of \(\xi^4\) is nonzero near it. This choice is possible because the first critical symbol is strictly negative away from that double direction. The expression is regular as a fourth-order differential operator at all finite \(q\). It commutes with reflection \(q\mapsto-q\), since the Weyl polynomial is unchanged under \((q,\xi)\mapsto(-q,-\xi)\).

Let \(t_c\) be the time with \(X(t_c)=X_1\). On the expanding radiation background with scale factor \(a=a_{\rm rad}t\) in conformal time, \(h=(a_{\rm rad}t^2)^{-1}\) and \(X=(N/(ah))^2=N^2t^2\), so \(\dot X(t_c)=2N^2 t_c>0\). At \(X_1\) the discriminant zero is simple, the second transverse derivative is negative and the other two roots are distinct and nonreal. Locally one can factor \(p_X\) into the monic quadratic containing the merging pair and a complementary quadratic that stays nonvanishing there. The coefficients of these factors are smooth by root-group separation. The discriminant of the merging quadratic vanishes to first order and is positive for \(X>X_1\). Thus the real roots have the form
\[
 y_\pm(t)=r(t)\pm\sqrt{\Delta(t)},\qquad
 \Delta(t_c)=0,\qquad \dot\Delta(t_c)>0 ,
\]
with smooth \(r,\Delta\). Smooth changes of the linear canonical chart through \(t_c\) preserve a simple crossing of this local discriminant, up to a nonvanishing factor. It follows that
\[
 \dot y_\pm(t)=\pm\frac{\sqrt{\dot\Delta(t_c)}}{2\sqrt{t-t_c}}+O(1)
 \qquad(t\downarrow t_c).
\]
In particular both derivatives are nonzero throughout a short open postcritical interval. In the analysis below restrict time to any compact subinterval \(I\) of it. The two real roots, the two nonreal roots, and the coefficient of \(\xi^4\) are uniformly separated from their possible degeneracies on \(I\).

The closure of \(H_t\) on finite Hermite span agrees with its closure on \(C_c^\infty(\mathbb R)\), since both are dense in Schwartz topology and the polynomial differential expression acts continuously from Schwartz space to \(L^2\). Denote this closed symmetric operator by \(H_{t,\min}\), and its maximal adjoint by \(H_{t,\max}\). The latter consists of \(u\in L^2\) such that the distributional expression \(H_tu\) belongs to \(L^2\). Local regularity gives \(u\in H^4_{\rm loc}\) in the one-dimensional configuration variable \(q\). On each fixed bounded interval with slightly larger compact neighborhood, the interior \(H^4\) norm is bounded by \(C(\|H_tu\|+\|u\|)\), uniformly on \(I\), by regular fourth-order elliptic interior estimates with constant nonzero highest derivative coefficient.

## Uniform homogeneous tail solutions

On the positive end \(q\to+\infty\), introduce \(s=q^2/2\) and the scaled state
\[
 Y_j=q^{-j}D^j u,\quad 0\le j\le3,\qquad Z=q^{3/2}Y.
\]
For the zero-energy homogeneous equation the exact system is
\[
 \frac{dZ}{ds}=(M_t+E_t(s))Z .
\]
The constant matrix \(M_t\) is \(i\) times the companion matrix of \(p_t\). In fact \(dY_j/ds=iY_{j+1}-jY_j/(2s)\) for the first three rows. The last row follows by solving for \(q^{-4}D^4u\) after dividing the equation by \(q^4\). Each Weyl commutation in the quartic lowers the degree by two and the quadratic terms also lose two powers relative to degree four. The constant term loses four powers. The normalization \(q^{3/2}\) adds \(3/(4s)I\). Thus \(E_t\) has an expansion in powers of \(s^{-1}\), starting at order \(s^{-1}\), with uniform smooth differentiated coefficients.

The four eigenvalues of \(M_t\) are \(i y_j(t)\), with companion eigenvector \(v_j(t)=(1,y_j,y_j^2,y_j^3)^{\mathsf T}\). They are distinct throughout \(I\). There are two with zero real part and two fast ones with opposite real parts whose magnitudes are uniformly bounded below. The associated diagonalizing matrix and its inverse are uniformly bounded, and can be chosen smoothly in \(t\).

For each root the formal homogeneous solution in \(u\) begins with \(q^{\gamma_j}e^{iy_jq^2/2}\), where
\[
 \gamma_j=-\frac32-i\frac{p_{2,t}(y_j)}{p_t'(y_j)}.
\]
Indeed the first subleading coefficient, of order \(q^2\) relative to the leading scalar factor, is \(p_{2,t}(y_j)-i p_t'(y_j)(\gamma_j+3/2)\). In the monomial \(q^{4-m}\xi^m\) the differential power gives the correction \(-i y_j^{m-1}(m\gamma_j+m(m-1)/2)\), and the first Weyl ordering term adds \(-i y_j^{m-1}m(4-m)/2\). Their sum gives the stated equation after using \(p_t(y_j)=0\). In the scaled \(Z\) system the scalar factor is \(e^{i y_j s}s^{\kappa_j}\), with \(\kappa_j=(\gamma_j+3/2)/2\). For each real root \(\kappa_j\) is purely imaginary. The choice of powers of two in this scalar factor is immaterial and can be absorbed by a constant basis normalization.

For completeness one obtains an exact homogeneous fundamental matrix with uniform remainders as follows. Work in the smooth constant companion eigenbasis. For a selected column with eigenvalue \(\lambda_j=i y_j\), seek an expansion of the form
\[
 e^{\lambda_j s}s^{\kappa_j}\left(v_j+\sum_{m=1}^{n} v_{jm}s^{-m}\right).
\]
Substitution in the system determines the exponent from the first diagonal equation. At every subsequent order the off-column entries are solved using the nonzero differences \(\lambda_i-\lambda_j\). The diagonal coefficient of the preceding correction is determined by its nonzero inverse-power derivative coefficient. This gives a residual of arbitrarily high inverse-power order, uniformly on \(I\), by taking enough terms. Do this simultaneously for the four columns, and collect the resulting vector factors into an invertible matrix for large \(s\). Transforming the system by this matrix gives the exact diagonal entries \(\lambda_j+\kappa_j/s\) plus a remainder bounded by \(C_m s^{-m}\) for any prescribed finite \(m\).

For the column with target scalar factor \(e^{\lambda_j s}s^{\kappa_j}\), divide the new unknown by this factor. The difference of diagonal entries has propagator
\[
 e^{(\lambda_i-\lambda_j)(s-r)}(s/r)^{\kappa_i-\kappa_j}.
\]
If the real part of \(\lambda_i-\lambda_j\) is negative, integrate the error equation forward from a large fixed \(S\). If it is positive, integrate backward from infinity. With zero difference of real parts integrate backward from infinity as well. For the two real roots the real parts of both \(\kappa\)'s vanish, making the last kernel bounded. For the self-component the kernel is one. For the other pairs exponential decay in the selected direction absorbs the powers uniformly in \(t\). These kernels acting on \(O(s^{-m})\) give norm \(O(S^{1-m})\) in the bounded-error space for \(m>1\), with resulting errors \(O(s^{1-m})\). In the forward case split the integral at \(r=s/2\) and use exponential decay on its initial part. Uniform contraction gives exact columns, continuous in the parameter on compact \(s\) intervals, with as many inverse-power error bounds as needed by choosing \(m\) large. The matrix of exact vector factors is invertible for sufficiently large \(s\), since the leading companion eigenvectors are independent.

In particular we have a fundamental matrix for the \(Z\) system of the form
\[
 W_t(s)\operatorname{diag}\big(e^{i y_j(t)s}s^{\kappa_j(t)}\big),
 \qquad
 W_t(s)=(v_1,\ldots,v_4)+O(s^{-1}),
\]
with \(W_t,W_t^{-1}\) uniformly bounded and \(W_t(s)\) locally continuous in \(t\). Equivalently the scalar real-root solutions are normalized to
\[
 u_j(q;t)=q^{-3/2+i\mu_j(t)} e^{iy_j(t)q^2/2}(1+O(q^{-2})),
 \qquad
 \mu_j(t)=-p_{2,t}(y_j(t))/p_t'(y_j(t))\in\mathbb R.
\]
Their scaled derivative columns have corresponding uniform remainders. The normalization of the vector factors can be rescaled by the required parameter-dependent powers of two to give this exact scalar leading coefficient one. The functions \(\mu_j\) are smooth. The nonreal roots give one exponentially growing and one exponentially decaying solution in \(s\).

## Inhomogeneous tail estimate on the maximal domain

For \(u\in D(H_{t,\max})\) put \(f=H_{t,\max}u\). The previous system for \(Z\) has an added force \(F_t(s)\) in the last component, with
\[
 |F_t(s)|\le C q^{-5/2}|f(q)|,\qquad
 \int_{q^2/2}^{\infty}|F_t(s)|\,ds
 \le C\int_q^\infty r^{-3/2}|f(r)|\,dr
 \le C q^{-1}\|f\| .
\]
The power \(q^{-5/2}\) comes from the division by \(q^4\) and the \(q^{3/2}\) scaling. Here \(ds=q\,dq\). The same bound holds for \(\widetilde F=W_t^{-1}F_t\).

Write \(Z=W_t(s)z(s)\). By the exact homogeneous fundamental matrix, the coordinates solve
\[
 z_j'=(i y_j+\kappa_j/s)z_j+\widetilde F_j(s).
\]
For a real root, its scalar coefficient after removal of \(e^{iy_js}s^{\kappa_j}\) has a finite limit at infinity, with an error of order \(q^{-1}\|f\|\) by the integrable force estimate. The stable fast equation is integrated from a fixed large \(S\), with the homogeneous initial term decaying exponentially. Its forced term is bounded by \(Cq^{-1}\|f\|\) for large \(q\). Indeed the forward exponential kernel times its fixed polynomial ratio is uniformly bounded by a decaying exponential, and splitting the integral at \(s/2\) gives exponential smallness of the early part and the \(O(q^{-1})\) force-tail bound for the later part.

For the unstable fast coordinate, after removing its growing scalar factor the forcing is integrable at infinity. Its limiting homogeneous coefficient must vanish, since otherwise its exponentially growing contribution to \(u=q^{-3/2}Z_0\) cannot be canceled by any of the other modes. This uses the fact that the growing column has nonzero leading first component, while the stable and oscillatory coordinates have the bounds just obtained. Square integrability of \(u\) then excludes the growing coefficient. Integrating that coordinate backward from infinity gives the same \(Cq^{-1}\|f\|\) forced bound, using the decaying backward kernel and the force-tail estimate. The slopes and values of \(Z\) at the fixed initial point, and all limiting oscillatory coefficients, are bounded by \(C(\|u\|+\|f\|)\). The local \(H^4\) estimate controls the needed initial jets there, by the one-dimensional Sobolev trace bound. The real-root integral bounds then give the boundary-coefficient bounds.

Combining these results proves the uniform scalar expansion
\[
 u(q)=
 \sum_{j\ {\rm real}} c_j^+(u;t)\,
          q^{-3/2+i\mu_j(t)}e^{iy_j(t)q^2/2}
   + O\!\left(q^{-5/2}(\|u\|+\|H_{t,\max}u\|)\right)
 \qquad(q\to+\infty).
\]
It holds uniformly for \(t\in I\) and for maximal-domain vectors with bounded moving graph norm. The exact scaled jet expansion has the same absolute \(O(q^{-1})\) remainder in \(Z\). Reflection gives the analogous expansion with coefficients \(c_j^-(u;t)\) at \(q\to-\infty\), using the positive coordinate \(|q|\) on that end.

## Continuity and identification of the boundary trace

Cut off each exact real-root homogeneous reference on a fixed large positive tail to obtain a maximal-domain vector \(\phi_j^+(t)\), and reflect these vectors to obtain \(\phi_j^-(t)\). These references depend continuously on \(t\) in \(L^2\), by the uniform \(q^{-3/2}\) decay and local jet continuity. Their maximal images \(H_{t,\max}\phi_j^\pm(t)\) are supported on the fixed cutoff intervals and continuous in \(L^2\).

The Green pairing of real-root coefficients at the positive end is diagonal, with nonzero diagonal entries proportional to \(p_t'(y_j)\), up to the common factor \(i\) and orientation convention. Indeed the leading contribution of the monomial \(a_m q^{4-m}D^m\) to the Hermitian boundary form is \(a_m q^{4-m}\sum_{\ell=0}^{m-1}\overline{D^\ell u}D^{m-1-\ell}v\). For distinct roots the resulting coefficient is the divided difference of \(p_t\) at those roots and vanishes. On the same root it is \(p_t'(y_j)\). The scaled derivative remainders in the previous section make all error contributions tend to zero, since the leading Green form is bounded in \(Z\). The decaying and forced tails therefore contribute no further boundary coefficients. The same statement at the negative end has opposite endpoint orientation.

The four reference classes span the quotient \(D(H_{t,\max})/D(H_{t,\min})\). Their Green matrix is nondegenerate because there are two distinct simple real roots on each end, and references on opposite ends have zero mutual pairing. The quotient has dimension four by the \((2,2)\) deficiency count already established for the quartic. Consequently a vector is in the minimal domain exactly when all four coefficients \(c_j^\pm\) vanish. Every self-adjoint extension domain has a two-dimensional maximal isotropic subspace in this quotient.

The coefficients are continuous along any trajectory \(u(t)\in D(H_{t,\max})\) for which both \(u(t)\) and \(H_{t,\max}u(t)\) are continuous in \(L^2\). To see this without comparing graph domains at different times, read the coefficient \(c_j^\pm\) from its Green pairing against \(\phi_j^\pm(t)\). That pairing is the difference of the Hilbert pairings involving \(H_{t,\max}u(t),\phi_j^\pm(t)\) and \(u(t),H_{t,\max}\phi_j^\pm(t)\). The fixed normalizing factor is a nonzero continuous multiple of \(p_t'(y_j(t))\). Thus each coefficient is continuous by the reference continuity just proved.

## Annular norm obstruction

Let \(u(t)\) be a trajectory continuous in the moving graph sense just described. Fix time \(t\) in the interior of \(I\), and write \(c_j(t)=c_j^+(u(t);t)\) on the positive end. Set \(q=x/\sqrt{|\tau|}\) on the annulus \(1\le x\le2\), where \(\tau\to0\) is a time increment. The uniform maximal-domain remainder at \(t\) and \(t+\tau\) has norm \(O(|\tau|)\) on this annulus. Indeed the square integral of \(q^{-5/2}\) there has order \(|\tau|^2\), and both graph norms are uniformly bounded.

For each simple real root factor out the initial tail phase \(q^{-3/2+i\mu_j(t)}e^{iy_j(t)q^2/2}\) in the difference \(u(t+\tau)-u(t)\). Its remaining coefficient converges uniformly in \(x\in[1,2]\), along increments of fixed sign, to
\[
 c_j(t)\left(\exp\!\left(i\,\operatorname{sgn}(\tau)\dot y_j(t)x^2/2\right)-1\right).
\]
Here \(c_j\) is continuous, the first-order root phase difference tends uniformly to \(\operatorname{sgn}(\tau)\dot y_j(t)x^2/2\), and \(\mu_j(t+\tau)-\mu_j(t)=O(|\tau|)\) multiplies \(\log q\), giving a quantity tending uniformly to zero. The prefactor \(q^{-3/2}\) and the measure \(dq\) together give \(|\tau|x^{-3}dx\) in the squared norm.

The crossed terms between distinct roots tend to zero after dividing the squared norm by \(|\tau|\). Their oscillatory factor is
\[
 \exp\!\left(i\,(y_j(t)-y_k(t))x^2/(2|\tau|)\right)
\]
times \(x^{i(\mu_j(t)-\mu_k(t))}\) and a constant phase of modulus one from \(\log|\tau|\). The remaining coefficients converge uniformly to continuous functions. Substituting \(x^2\) in the integral and applying the Riemann-Lebesgue lemma to the limiting integrable coefficient proves the asserted vanishing. The uniform \(O(|\tau|)\) norm of the tail remainders also vanishes relative to the \(O(\sqrt{|\tau|})\) leading norm. We obtain the exact limit
\[
 \lim_{\tau\to0}\frac1{|\tau|}
 \int_{|\tau|^{-1/2}}^{2|\tau|^{-1/2}}
       |u(t+\tau,q)-u(t,q)|^2\,dq
 =\sum_{j\ {\rm real}}|c_j(t)|^2
       \int_1^2 x^{-3}\left|e^{i\dot y_j(t)x^2/2}-1\right|^2 dx .
\]
The integral on the right is the same for either increment sign. It is strictly positive for every nonzero \(\dot y_j(t)\). The identical result holds for the negative end.

Now suppose \(u\) is continuously differentiable in \(L^2\) and solves \(i\dot u(t)=H_{t,\max}u(t)\). It satisfies the moving graph continuity hypotheses automatically. Its norm difference is \(O(|\tau|)\) at each time. The divided squared norm on either annulus must therefore tend to zero. When a root moves, its coefficient vanishes on both ends. Near the first postcritical threshold both roots move, as proved above, so \(u(t)\in D(H_{t,\min})\) throughout such an interval. This conclusion does not require differentiating boundary asymptotic coefficients or imposing any particular self-adjoint boundary relation.

If a unitary propagator had full instantaneous self-adjoint domain preservation onto the chosen domains and produced continuously differentiable strong Schrödinger trajectories for all vectors in its initial full domain, then at any interior time the entire image domain would consist of minimal-domain vectors. This contradicts the proper maximal isotropic boundary extension of dimension two. In particular, changing the extension phase with time cannot supply such a full-domain strong propagator.

## Scope of canonical changes of chart

A time-dependent metaplectic change can align the two real characteristic directions to fixed slopes on a compact strictly postcritical interval. The physical equation in the transformed chart includes the quadratic generator of this coordinate change. For a homogeneous quadratic generator \(G(q,\xi)\), its linear Hamiltonian vector field preserves a real projective line spanned by \(v\ne0\) precisely when \(G(v)=0\). This follows because the symplectic product of \(v\) with the generated vector is a nonzero fixed multiple of \(G(v)\). Thus a generator tracking a moving characteristic direction has nonzero quadratic symbol on that direction. Acting with the quadratic Weyl expression on its oscillatory tail of size \(q^{-3/2}\) produces a leading term of size \(q^{1/2}\) with nonzero coefficient. On any separated boundary line with nonzero amplitude on that direction the result is outside \(L^2\), by the same distinct-phase cancellation estimate on large annuli. The quadratic connection hence cannot be treated as an operator perturbation defined on such full instantaneous domains. A transformed solution that yields a continuously differentiable physical \(L^2\) solution is subject to the annular obstruction in the fixed chart. Furthermore a symplectic coordinate change aligning two distinct real lines through their merger would be singular at the first threshold.

The result restricts the strong evolution on the full self-adjoint extension domains of the actual fourth-order frozen standing-mode expression. Construction of a weak or smaller-core evolution and its continuation across the volume threshold, as well as the full coupled dynamics, remain open.

## Replay

Run:

```sh
python3 ch39-radiation-postcritical-moving-domain.py
```

The script verifies the exact pinned quartic certificate and numerically samples the two real slopes (W/A) of the raw classical symbol, including their derivatives with respect to (X). The analytical theorem uses the simple-discriminant splitting and smooth canonical transformation. A representative two-branch moving-phase fixture independently verifies the weighted annulus asymptotic.
