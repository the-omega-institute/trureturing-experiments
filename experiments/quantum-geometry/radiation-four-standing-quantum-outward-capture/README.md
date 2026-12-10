# Quantum capture from the outward cubic rays in four-standing radiation

A compact quantum packet on the outward branch of a positive-cubic ray enters the two known moving-well families as its source approaches the four-standing threshold. The operator estimate holds for arbitrary transverse excitations inside the fixed compact cubic-scale phase-space window. It follows from the exact quartic and lower Weyl terms and a vanishing spectral gap reached at an intermediate radius.

Let \(c\) be the first quartic critical reading in the positive analytic drift clock, and let \(r>0\) be the distance of the source \(t_0=c-r\) to \(c\). Work in a fixed canonical ray chart of the actual Weyl generator \(A(t)\). Choose \(x>0\) to be a ray orientation with critical cubic \(Cx^3\), \(C>0\). The critical quartic in that chart is
\[
 -x^2(a\eta^2+B(U))+x C_3(\eta,U)+C_4(\eta,U),
 \qquad a>0,\quad B>0,
\]
where \(U\) contains the three transverse canonical pairs and \(C_j\) is homogeneous of degree \(j\). Its pure \(x^4\) row at \(t<c\) is \(-\kappa(c-t)+O((c-t)^2)\) with \(\kappa>0\). The previously vanishing \(x^3\)-linear normal row is \(O(c-t)\). Also \(A_t\ge d|z|^4-D\) for fixed positive \(d\) and finite \(D\). Use the exact hypotheses of the pinned cubic-scale and adapted-energy proofs. The cubic-scale exclusion, spectral capture and outer-completeness sources have SHA-256 \(\mathtt{9fa93e89570c1e217894659e5c70834c2febc60d97468981fe85aded55aedd19}\), \(\mathtt{6b32e4a5cfd65ee9426f8ff8eda83d7329b1f48f16e0edbeb7176b96cf317211}\), and \(\mathtt{e9fcaff127b7efabe41cc79badbb903437abb1f55f316843d0c1ac3030e09ecd}\). [Cubic-scale transport](https://github.com/the-omega-institute/trureturing-experiments/blob/41e763f93c6352f7625c1cd617e101f98f7790d1/experiments/quantum-geometry/radiation-four-standing-cubic-scale/README.md) · [Classical outward passage](https://github.com/the-omega-institute/trureturing-experiments/blob/a6855f545ee2a0f0e44d5903de681b5b10a78441/experiments/quantum-geometry/radiation-four-standing-classical-capture/README.md) · [Outer completeness](https://github.com/the-omega-institute/trureturing-experiments/blob/e945ca970297e2123e1bcdbe16526f50ab44fa23/experiments/quantum-geometry/radiation-four-standing-outer-completeness/README.md) · [Spectral capture](https://github.com/the-omega-institute/trureturing-experiments/blob/7fae10f69955bb3cc928149d4ae716904b5f4c9e/experiments/quantum-geometry/radiation-four-standing-spectral-capture/README.md)

Use the fixed scaling
\[
 \lambda=r^{1/3},\quad X=r^{2/3}x,\quad P=r^{1/3}\eta,\quad Q=r^{1/3}U,
 \quad t=c-r+r\tau,\quad h=c-t=r(1-\tau).
\]
The longitudinal and transverse Weyl parameters are \(r,r^{2/3}\). Write \(\mathcal D_r\) for the scaling unitary from physical to these coordinates, and \(H=r^2 A(t)\) for the symbol in \(i r\partial_\tau\). Let
\[
 H_*=CX^3-aX^2P^2-X^2 B(Q).
\]
Fix \(M>0\) and then choose \(L\) sufficiently large. Let \(\rho\) be smooth and compactly supported in a small neighborhood of the set
\[
      L\le X\le2L,\qquad -P>0,\qquad |H_*|\le M,\qquad |Q|\le M .
\]
The neighborhood must remain in the region where the fixed launch cutoffs defined below equal one. As \(L\) increases, the momentum on this set has \(P/\sqrt X\) close to \(-\sqrt{C/a}\). Write \(P_{\rm out}(t_0)\) for the outer projection at the source. Then
\[
       \big\|(1-P_{\rm out}(t_0))\mathcal D_r^{-1}\rho^w\big\|\ \longrightarrow\ 0.
 \tag{1}
\]
The range of \(P_{\rm out}(t_0)\) is the sum of the two known oscillator ranges at this reading.

## Material derivative on the outward region

Fix \(1/6<\beta<2/9\), put \(R=r^{-\beta}\), and consider \(X\) between a sufficiently large fixed positive number and \(3R\). On bounded \(Q\) and \(|P|\le C_1\sqrt X\), set
\[
 J=\frac{H(\tau,X,P,0)-H(\tau,X,P,Q)}{X^2},\qquad
 D_\tau=\partial_\tau+\{\cdot,H\}_{X,P}+r^{-1/3}\{\cdot,H\}_Q .
\]
In the ranges \(0\le\tau\le1/2\) and \(X\le 3R\) one has
\[
 \begin{split}
 H/X^3&=C-aP^2/X+O(X^{-1}+\lambda X),\\
 H_P&=-2aX^2P+O\big(X^{5/2}(X^{-1}+\lambda X)\big),\\
 H_X&=O(X^2),\qquad 0\le H_\tau\le C_2\lambda X^4,\qquad
                         |D_\tau J|\le C_2\lambda X^{3/2}.              \tag{2}
 \end{split}
\]
Here \(X^{-1}\) constants can depend on the fixed \(Q\) bounds. The sign in \(H_\tau=r^3 A_t\) holds because the physical phase radius is uniformly large.

For the last estimate the full fast bracket \(\{J,H\}_Q\) vanishes identically. On bounded \(Q\) the monomial estimates of the remaining critical \(x C_3\) and \(C_4\) terms give
\[
 J=B(Q)+O(\lambda+\lambda^2 X),\quad
 J_X=O(\lambda/X+\lambda^2),\quad J_P=O(\lambda X^{-1/2}),\quad
 J_\tau=O(\lambda^2 X+r\sqrt X+\lambda).
 \tag{3}
\]
For example the largest mixed \(x C_3\) contribution after division by \(X^2\) has the form \(\lambda X^{-1}P^2 Q\), and the largest pure normal quartic mixed term has the form \(\lambda^2 X^{-2}P^3 Q\). The changed \(x^3\)-normal row contributes \(O(\lambda^2 X)\), and it is independent of \(P\) in the transverse difference. The cubic \(x^2\)-normal row is \(O(\lambda)\) there, the changed quadratic-in-normal term is \(O(r(1+|P|))\), and remaining lower monomials obey these same bounds. The coefficients and their fixed \(\tau\) derivatives obey the same sizes, since derivative in \(\tau\) gains a factor \(r\) on smooth physical coefficients. Combining (3) with \(H_P=O(X^{5/2})\), \(H_X=O(X^2)\) and \(\lambda X=o(1)\) proves (2).

Choose a negative momentum cutoff \(S(P/\sqrt X)\) with plateau containing \(-\sqrt{C/a}\), supported in a compact negative interval separated from zero. Choose a fixed compact \(Q\) cutoff \(T(Q)\) with a broad plateau, and a cutoff in \(J\) equal to one on the launch data and supported in a fixed larger bounded interval. Choose the \(Q\)-transition where \(B(Q)\) exceeds that interval with positive margin. Equation (3) then makes its derivative inactive on the joint support, for all small \(r\). Take a small number \(u>0\), and a nondecreasing smooth cutoff \(g_-\) from zero at \(-u\) to one at \(-u/2\). Take \(g_+\) nonincreasing from one at a small positive \(v\) to zero at \(2v\). The arguments of these two cutoffs will be \(H/X^{3/2}\) and \(H/X^3\), respectively. The resulting energy bounds force \(P/\sqrt X\) near one of \(\pm\sqrt{C/a}\), from the first line of (2) and \(\lambda R\to0\). Thus the derivatives of \(S\) are inactive if \(v\) is small, \(L\) large and \(r\) small. On the retained negative branch (2) gives
\[
                    D_\tau X=H_P\ge d_1 X^{5/2}
\]
for a fixed \(d_1>0\). The two energy factors have nonnegative material derivative whenever all other factors are nonzero. On the \(g_-\) transition, \(H<0\) and
\[
 D_\tau(H/X^{3/2})=H_\tau/X^{3/2}-(3/2)(H/X^{3/2})H_P/X \ \ge0 .
\]
On the \(g_+\) transition, \(H/X^3\ge v>0\) and
\[
 D_\tau(H/X^3)=H_\tau/X^3-3(H/X^3)H_P/X\ \le C\lambda X-3v d_1 X^{3/2}\le0 .
\]

Take \(0<c_1<3d_1/2\) and a nonincreasing cutoff \(\Gamma\) equal to one up to \(2L^{-3/2}\), zero from \(3L^{-3/2}\) on. Its argument is \(X^{-3/2}+c_1\tau\). It restricts \(X\) to values at least \(3^{-2/3}L\) for \(\tau\ge0\), has nonnegative material derivative on the retained branch, and vanishes identically by \(\tau_1=3L^{-3/2}/c_1<1/2\). Let \(\Theta\) be a smooth nonincreasing cutoff equal to one up to \(1\) and zero from \(2\) on. The observable \(b\) is the product
\[
 \Gamma(X^{-3/2}+c_1\tau)\ \Theta(X/R)\ 
 S(P/\sqrt X)\ T(Q)\ \chi_J(J)\
                   g_-(H/X^{3/2})\,g_+(H/X^3).
 \tag{4}
\]
All cutoffs take values in \([0,1]\). For large \(L\) and small \(r\) it equals one on a fixed neighborhood of \(\operatorname{supp}\rho\) at \(\tau=0\). Extend by zero on \(X\le0\). The only uncontrolled-sign derivatives of (4) are the annular derivative of \(\Theta\) and the \(O(\lambda R^{3/2})\) term from \(\chi_J\). Choose a real enlarged annular symbol \(q\) equal to one near the subregion on which the annular derivative acts and the other factors have support. Choose its support with \(R/2<X<3R\), bounded \(Q\), \(P/\sqrt X\le-p_0<0\), and \(H/X^{3/2}\ge-2u\), where \(p_0\) can be fixed before reducing \(u\). The enlarged upper energy and angle bounds are fixed. On this support \(m=x\eta\) in the physical chart for small \(r\), since \(|(\eta,U)|/x\le C r^{1/3}X^{-1/2}\). One can choose \(q\) by the same types of cutoffs with larger plateaus, including a lower energy cutoff with activation window inside \((-2u,-u)\). Therefore
\[
                    D_\tau b\ \ge -C R^{3/2}q^2-C\lambda R^{3/2}.
 \tag{5}
\]

## Quantization of the moving estimate

For symbol bounds at fixed \(r\), use the auxiliary linear coordinates
\(\widetilde X=\sqrt R\,X,\ \widetilde P=R P,\ \widetilde Q=\sqrt R\,Q\). Their longitudinal and transverse Weyl parameters are \(rR^{3/2}\) and \(r^{2/3}R\). Set \(\mu=\max(rR^{3/2},r^{2/3}R)\), a positive power of \(r\). The cutoffs \(b,q\) have uniformly bounded derivatives in these auxiliary coordinates at every fixed order. For the narrowest transition \(H/X^{3/2}\), its first derivatives at fixed \(\tau\) have original-coordinate bounds \(O(\sqrt X),O(X),O(\sqrt X)\) in \(X,P,Q\). The last bound uses \(H_Q=O(X^2)\) on bounded \(Q\), including the \(O(\lambda^2 X^3)\) changed normal row since \(\lambda^2R=o(1)\). All higher derivatives in the auxiliary coordinates are bounded by the same monomial estimates and \(X\ge3^{-2/3}L\) on the support. The other cutoffs have looser transitions. In addition \(R^{-3/2}D_\tau b\) has all fixed auxiliary derivative bounds. This follows by the same bounds on \(D_\tau X,X^{-1}D_\tau X,D_\tau J\) and the energy cutoffs, and the inactive transitions. For example \(H_\tau/X^{3/2}\le C\lambda X^{5/2}\le C R^{3/2}\); differentiation on the cutoff support preserves this bound in the auxiliary variables. In \(D_\tau J\) all derivatives satisfy the estimate (2) there, by cancelling the fast bracket before differentiating the normal monomials.

Quantization of (5) gives a lower form bound with error \(O(\lambda R^{3/2}+\mu R^{3/2})\). To see this use the positive coherent-state quantization in the two auxiliary Weyl parameters and compare it to Weyl by centered Gaussian Taylor expansion. The bounded normalized derivatives just proved give the \(O(\mu R^{3/2})\) norm error. Replace \((q^2)^w\) by \((q^w)^*q^w\) with \(O(\mu)\) norm error by the Weyl product. The exact Heisenberg derivative differs from \((D_\tau b)^w\) only by the third-order Moyal terms of the degree-four polynomial. For a bound in the auxiliary variables, the largest coefficient of a three-contraction term in the original cubic variables divided by \(r\) is \(r\). All third derivatives of \(H\) are bounded crudely by \(C R^3\) where the differentiated cutoff acts. For each contraction, the derivative on \(b\) costs at most \(R\) if it is \(P\) and \(\sqrt R\) otherwise. A \(P\) derivative on \(b\) occurs only when the contraction is longitudinal and gives the smaller Weyl factor \(r\) in place of \(r^{2/3}\). Thus the largest product of the three factors together with their cutoff derivative losses is bounded by \(C r R^{3/2}\), since \(r R\le r^{2/3}\sqrt R\) for \(\beta<2/9\). Auxiliary derivatives of these bounds obey the same estimates. This gives norm error \(O(r R^{9/2})\). It and the previous two errors vanish because \(\beta<2/9\). At each fixed \(r>0\), the smooth compact phase-space observables are smoothing. The Heisenberg derivative can first be integrated on the common strict graph and then extended to all Hilbert inputs by density and the bounded derivative. Consequently every actual solution \(\psi(\tau)\) satisfies
\[
 \frac{d}{d\tau}\langle\psi(\tau),b^w\psi(\tau)\rangle
            \ \ge -C R^{3/2}\|q^w\psi(\tau)\|^2-o(1)\|\psi(0)\|^2 ,
 \tag{6}
\]
uniformly on \([0,\tau_1]\).

## Spectral localization at the intermediate radius

Write \(h=r k\), \(k=1-\tau\in[1/2,1]\). On a neighborhood of the support of \(q\), the actual adapted-energy symbol of \(B_h\) is
\[
             b_E=C_0-r k^3 H+r k^2 XP .
\]
This uses \(m=x\eta\) on the fixed physical cone. Since \(H/X^{3/2}\ge-2u\) and \(P/\sqrt X\le-p_0\), take \(2u<p_0/2\). Then throughout this neighborhood
\[
 b_E\le C_0-r k^2(p_0-2ku)X^{3/2}
      \le C_0-c_2 \Delta,\qquad \Delta=rR^{3/2}.                    \tag{7}
\]
The sign holds at every \(\tau\) in the interval. The corresponding adapted-energy scale is strictly intermediate, because \(hx= k r^{1/3}X\to0\) there. Every fixed positive-order derivative of \(b_E\) in the auxiliary coordinates is \(O(\Delta)\) on this neighborhood. For the first derivatives this follows from \(H_X,H_Q=O(R^2)\) and \(H_P=O(R^{5/2})\) with the auxiliary factors \(R^{-1/2},R^{-1/2},R^{-1}\). All higher derivatives have the same or stronger powers by the polynomial row bounds. In particular the support admits a fixed margin in those coordinates on which (7) and the derivative estimates hold, upon decreasing \(c_2\).

Let \(E={\bf1}_{[C_0-c_2\Delta/2,\infty)}(B_h)\). We claim \(\|q^w E\|\le C_N r^N\) for every fixed \(N\). To prove this, use the scalar spectral parameter \(\ell\ge C_0-c_2\Delta/2\). On the retained guard the local reciprocal satisfies
\[
 |\partial^\alpha(b_E-\ell)^{-1}|
 \le C_\alpha (\Delta+\ell-(C_0-c_2\Delta/2))^{-1}.
\]
The derivative estimate follows from (7) and the \(O(\Delta)\) derivative bounds. Divide \(q\) by \(b_E-\ell\) and recursively correct its right Weyl product with \(b_E-\ell\), multiplying each product error by the same reciprocal. Each extra product term gains at least a factor \(\mu\). The derivative of \(b_E-\ell\) in every positive order is \(O(\Delta)\), so the corrections have the same reciprocal bound and one \(\mu\) per contraction. All are supported in the fixed-margin guard. With a larger cutoff equal to one there, the compactly supported replacement symbol has amplitude \(O(1+\ell)\) and fixed derivative bounds \(O(1+\ell)\) after cutting it off. The product remainder estimate at each prescribed order therefore has at most a fixed power loss in \(r\), for \(\ell\le r^{-1}\). The expansion can be continued to arbitrary order because \(\mu\) is a positive power of \(r\).

Here the use of a compact extension in the Weyl product admits the following global control. Polynomial contributions of \(B_h\) have finite Weyl multiplication and cause no separated-support error against the compact reciprocal factors. For its \(h^2m^w\) part, split the symbol at a smooth cutoff in the original scaled \(X/R\), supported where \(X\asymp R\) and equal to one on a larger \(X\)-interval enclosing the guard. In the near part \(|z|\gtrsim r^{-2/3}R\) so every auxiliary derivative has uniformly polynomially moderate bounds with a fixed power prefactor in \(r\). Indeed the largest physical-coordinate derivative factor is \(r^{-2/3}R^{-1/2}\), and the physical derivatives of \(m\) of order \(j\) are \(O(\langle z\rangle^{2-j})\). Use the ordinary separated-support remainder for this part. In the far part the two supports are separated in \(\widetilde X\) by \(cR^{3/2}\). In the two-offset formula for the Weyl product, one of the offsets in \(\widetilde X\) must therefore have magnitude at least \(cR^{3/2}/2\). Integrate in the corresponding conjugate \(\widetilde P\) offset on the other factor. Each differentiation gives the gain \(rR^{3/2}/R^{3/2}=r\) before the derivative of that factor. On the far \(m\) symbol a \(\widetilde P\) derivative loses at most \(r^{-1/3}R^{-1}\), while on the compact factor it has a uniform differentiated reciprocal bound. Hence these integrations gain arbitrary positive powers of \(r\). A finite additional number of integrations absorbs the polynomial growth in the offsets, the product normalization and the fixed derivatives used for the operator norm. The differentiated partition according to the larger \(\widetilde X\)-offset has bounded derivatives. All remaining factors have polynomial bounds in \(r^{-1}\) for any fixed additional derivative order. This establishes the separated-support errors with arbitrary power even when the angular cutoff returns to physical radius near one.

These estimates give \(q^w=p_{\ell,h}^w(B_h-\ell)+O(r^N)\) for every prescribed \(N\), uniformly for \(\ell\le r^{-1}\) and \(\ell\ge C_0-c_2\Delta/2\). They also bound \(\|q^w B_h^m\|\) uniformly for each fixed nonnegative integer \(m\). For the latter, iteratively multiply the compact local symbol with \(b_E\); its amplitude and derivatives are bounded on the larger guard since \(r R^3=o(1)\). Every retained term is supported there, with bounded derivatives. The omitted arbitrary-order terms remain negligible after multiplication by any fixed number of polynomially bounded factors. For the far \(m\) part the same integrations give the estimate also with any fixed graph weights, by making a fixed additional number of integrations or applying the finite polynomial products before estimating. At each strict \(h\), the common domain of \(B_h\) is \(D(W^2)\), and the polynomial products and localized factorizations initially defined on Schwartz vectors extend as the asserted graph identities by ellipticity.

The form bound \(B_h\ge c h^4W^2\) gives compact resolvent and at most \(O(r^{-10})\) eigenvalues \(\ell\le r^{-1}\), counting multiplicities. This follows by counting four oscillator occupations of total size \(O(r^{-5/2})\). Apply the factorization to each normalized eigenvector in that finite window and sum squared norms. The polynomial count can be absorbed by increasing \(N\) in the factorization. Above \(r^{-1}\), the bound on \(q^w B_h^m\) gives \(\|q^w{\bf1}_{(r^{-1},\infty)}(B_h)\|=O(r^m)\). This proves the claimed high-energy leakage estimate uniformly in \(\tau\).

## Integration on the orthogonal complement of the wells

Let the initial vector belong to the orthogonal complement of the two known wells at \(t_0\). At each strict reading its evolved vector remains in the orthogonal complement of the transported \(P_{\rm out}(t)\), by the unitary conjugation of that projection. The spectral capture bound applied at \(t\) with gap \(c_2\Delta/2\) and the leakage estimate give
\[
 \|q^w\psi(\tau)\|^2
 \le C\big((r/\Delta)^2+r^{5/2}/\Delta^3+r^N\big)\|\psi(0)\|^2
\]
for any fixed \(N\). This uses the adjoint of the spectral capture bound to estimate the low-energy component of an input orthogonal to the outer space. Put \(d_*=3\beta/2\), so \(\Delta=r^{1-d_*}\). Multiplication by the prefactor \(R^{3/2}=r^{-d_*}\) of (6) produces \(O(r^{d_*}+r^{2d_*-1/2})\), which tends to zero by \(\beta>1/6\).

Since the positive observable (4) vanishes at \(\tau_1\), integration of (6) yields \(\langle\psi(0),b^w(0)\psi(0)\rangle\le o(1)\|\psi(0)\|^2\) on the orthogonal complement. At the source \(b(0)\) equals one on a neighborhood of \(\operatorname{supp}\rho\). Thus for a sufficiently small positive constant \(c_\rho\), \(b(0)-c_\rho|\rho|^2\ge0\) pointwise. Positive coherent-state comparison and bounded Weyl products give
\[
       b^w(0)\ge c_\rho(\rho^w)^*\rho^w-O(\mu)1.
\]
Apply this also with \(\bar\rho\) and take adjoints to conclude (1). For example \(\beta=1/5\) gives \(O(r^{1/30})\) for the total squared norm bound and \(O(r^{1/60})\) in (1). The slowest displayed error is \(\lambda R^{3/2}\).

This also captures compact families on the positive-cubic orientation whose leading cubic-scale rays escape strictly before \(\tau=1\). For each initial point choose a fixed strict \(\tau_*\) before its escape, with the newly scaled \(X'= (1-\tau_*)^{2/3}X\) at least \(L\) and \(P'/\sqrt{X'}<0\). Such a reading exists since \(X\to+\infty\) at the earlier escape and \(1-\tau_*\) is separated from zero. The newly scaled \(P',Q'\) carry factors \((1-\tau_*)^{1/3}\), so the bounds on the absolute leading energy and normalized transverse norm retain a fixed enlargement. A small initial neighborhood reaches the launch plateaus at this fixed reading by ordinary continuous dependence of the finite leading flow up to \(\tau_*\). The compact transport estimate of the cubic-scale proof applies on that interval, with terminal cutoff supported on the launch window and the exact transverse readout. When integrated on the outer complement, the terminal cutoff expectation tends to zero by (1), whereas its pullback equals one on the initial neighborhood up to the compact transport errors. A finite cover and smooth partition of a compact early-escape set pass the norm estimate to arbitrary smooth compact tests supported there. This extension uses only finite-time transport inside each selected compact tube.

## Replay

The standard-library companion checks the exact angular chain rule and signs, the resulting spectral gap under \(h=r(1-\tau)\), and the overlap of all the quantization and spectral-rate exponents. It checks the fixed source digests. The operator bounds for the actual Weyl evolution are established by the written calculation.

~~~sh
python ch39-radiation-four-standing-quantum-outward-capture.py \
  --cubic ../radiation-four-standing-cubic-scale/README.md \
  --spectral ../radiation-four-standing-spectral-capture/README.md \
  --completeness ../radiation-four-standing-outer-completeness/README.md
~~~
