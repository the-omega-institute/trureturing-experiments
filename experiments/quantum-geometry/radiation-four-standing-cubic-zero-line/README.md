# Uniform exclusion at the four-standing cubic zero-position line

The weak precritical endpoint has no compact mass at the zero-position line of the cubic scaling. This holds in the actual four-standing polynomial, including all its transverse couplings. The uniform projector estimate also applies to compact leading rays that remain finite through the critical reading and may start at zero position.

Use the analytic drift clock, first critical reading \(c\), and \(h=c-t_{\rm source}>0\). In each fixed critical canonical chart put
\[
 X=h^{2/3}x,\qquad P=h^{1/3}\eta,\qquad Q=h^{1/3}U,\qquad
 \tau=(t-c+h)/h .
\]
Here \(U\) consists of three transverse canonical pairs and the fixed shear has removed the critical \(x^2\eta U\) row. Write \(\mathcal D_h\) for the unitary change from physical to scaled coordinates and \(H_h=h^2 A(c-h+h\tau)\) for the actual symbol. The Weyl parameters are \(h\) in the longitudinal pair and \(h^{2/3}\) in the transverse pairs. The real strictly precritical unitary evolution from \(c-h\) has a weak endpoint \(T_h^*\) with \(T_h\) an isometry. Put \(K_h=1-T_hT_h^*\), the projection on its kernel. These objects and the compact transport away from \(X=0\) are those of the cubic-scale proof pinned by SHA-256 9fa93e89570c1e217894659e5c70834c2febc60d97468981fe85aded55aedd19. [Actual four-standing critical geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md) · [Weak incoming endpoint](https://github.com/the-omega-institute/trureturing-experiments/blob/11c0ddfffa55402204e9b38343c3971eabdf2c14/experiments/quantum-geometry/radiation-four-standing-incoming-loss/README.md)

## A transverse action regular at zero position

Put \(\lambda=h^{1/3}\). On each fixed compact \((X,P,Q)\) box, the exact leading symbol is \(C X^3-aX^2P^2-X^2 B(Q)\), where \(a>0\), \(B>0\) is quadratic, and \(C\) is the signed cubic coefficient of the ray chart. We need the more precise bound arranged by position degree:
\[
 \begin{split}
 H_{h,0}&=H_h(\tau,X,P,0)
             =C X^3-aX^2P^2+O(\lambda),\\
 H_h-H_{h,0}&=-X^2 B(Q)+E(\tau,X,P,Q),\\
 |E|&\le C_{\rm box}\bigl(\lambda |X|+\lambda X^2+\lambda^2\bigr).
 \end{split}                                                     \tag{1}
\]
Each differentiated estimate follows by differentiating the corresponding polynomial row in \(X\). Derivatives in \(P,Q,\tau\) have the same bound. In fact the critical quartic terms with a transverse letter below position degree two have factors \(\lambda X\) or \(\lambda^2\). The position-degree-two critical transverse row is exactly \(-X^2B(Q)\), since there is no longitudinal-transverse cross term there, and its \(O(h)\) variation is bounded by \(\lambda X^2\) on the box. The position-degree-three transverse quartic vanishes critically and gives \(O(\lambda^2 X^3)\) across the interval. The transverse cubic terms have \(O(\lambda X^2+\lambda^2|X|+\lambda^3)\) bounds. The quadratic and lower transverse rows have smaller coefficients at each position degree. The first explicit \(\tau\) derivative gains \(h\) on every physical coefficient, so the stated bounds also hold for this derivative. All statements refer to the full polynomial and retain the Weyl ordering terms.

Fix \(r_h=h^{1/12}\) and an even smooth cutoff \(\vartheta(X/r_h)\) that is zero for \(|X|\le r_h\) and one for \(|X|\ge2r_h\). Define
\[
    j_h=B(Q)-\vartheta(X/r_h) \frac{E}{X^2},
\]
with the correction zero in the core \(|X|\le r_h\). The correct division applies on \(|X|\ge 2r_h\), where \(H_h=H_{h,0}-X^2j_h\) and the fast transverse bracket cancels exactly. Globally its fast bracket is instead
\[
 h^{-1/3}\{j_h,H_h\}_Q
      =\lambda^{-1}(1-\vartheta(X/r_h))\{B,E\}_Q .               \tag{2}
\]
This follows because \(H_{h,0}\) is independent of \(Q\) and
\(\{E,-X^2B+E\}_Q=X^2\{B,E\}_Q\). By (1), on the support \(|X|\le2r_h\) the right-hand side is \(O(r_h+\lambda)\), with every derivative of order \(k\) bounded by \(C_k(r_h+\lambda)r_h^{-k}\).

The differences \(j_h-B\) and their \(X,P,Q,\tau\) derivatives have bounds \(C_k(\lambda/r_h)r_h^{-k}\) at order \(k\). To check this, on \(|X|\ge r_h\) use the finite decomposition in (1). The row \(\lambda X/X^2\) costs at most \(\lambda/r_h\), and the row \(\lambda^2/X^2\) at most \(\lambda^2/r_h^2\le\lambda/r_h\). Each extra differentiation loses at most a single factor \(r_h^{-1}\). The cutoff has the same bounds and is constant in the core. Let \(D_h=\partial_\tau+\{\cdot,H_h\}_{X,P}+\lambda^{-1}\{\cdot,H_h\}_Q\). We obtain
\[
 \begin{split}
 D_h X&=-2aX^2P+O(r_h),\\
 D_h P&=-3CX^2+2a XP^2+2Xj_h+O(r_h),\\
 D_h j_h&=O(r_h).
 \end{split}                                                     \tag{3}
\]
For the first two rows use the \(O(\lambda)\) polynomial error relative to \(B\) and \(j_h-B=O(\lambda/r_h)\). For the last row use (2) and the bounded longitudinal polynomial derivatives in the box, so their product with the correction derivative costs \(O(\lambda/r_h^2)\). Both \(\lambda/r_h^2=h^{1/6}\) and \(\lambda\) are bounded by \(r_h\). At any fixed differentiated order \(k\), the corresponding errors in (3) are \(O_k(r_h^{1-k})\). This follows from the same derivative estimates and Leibniz's rule.

## Compact testing through the line

The leading slow trajectories have Hamiltonian
\[
              p_j(X,P)=C X^3-aX^2P^2-jX^2,\qquad \dot j=0 .
\]
It is a polynomial on the whole \((X,P,j)\) space. The line \(X=0\) consists of stationary points. Every compact set on this line with \(P,j\) bounded has a neighborhood whose flow remains in a single compact set through \(0\le\tau\le1\), by smooth finite-time dependence on initial data. The same compact tube condition can be imposed anywhere else.

For any compact initial set \(S\) whose projection under \((X,P,Q)\mapsto(X,P,B(Q))\) has such a tube, choose a smooth \(0\le\gamma_0\le1\) equal to one on a neighborhood of the projected set and with support in an enlarged compact tube. Transport it by the leading scalar flow to obtain \(\gamma_\tau(X,P,j)\). All its fixed derivatives are uniformly bounded. Compose it with \(j_h\) and use a larger fixed compact transverse guard, so that \(\gamma_\tau(X,P,j_h)\) vanishes on its transition. This is possible because \(B\) is definite, \(j_h\to B\) uniformly at any fixed chosen guard, and the entire transported \(j\) support stays bounded. Include a larger longitudinal guard in the same manner if needed. Write \(b_h\) for the resulting symbol. It is compactly supported with \(0\le b_h\le1\), equals one on a fixed neighborhood of \(S\) at \(\tau=0\), and (3) gives
\[
                  |\partial^\alpha D_h b_h|\le C_\alpha r_h^{1-|\alpha|}.
\]
The symbol itself has derivatives bounded by \(C_\alpha r_h^{-|\alpha|}\). These bounds also hold at the added guard transitions, where the transported function and its derivatives vanish.

To see the operator estimates uniformly, dilate the canonical phase variables to the parameter-one Weyl calculus at coherent widths \(\sqrt h\) in the longitudinal pair and \(h^{1/3}\) in the transverse pairs. Every differentiated factor then brings at most \(h^{1/3}/r_h\le1\). Bounded-symbol Weyl estimates give \(\|(D_h b_h)^w\|\le C r_h\). The finite polynomial commutator with \(H_h\), after division by \(h\), has only third contractions beyond the principal bracket. Their coefficient is at most \(h\). The differentiated compact polynomial row stays bounded, while three derivatives of \(b_h\) cost at most \(r_h^{-3}\), including the bounded parameter-one seminorms. Thus the error costs \(O(h r_h^{-3})\), which is bounded by \(C r_h\). Centered Gaussian comparison with the positive quantization of \(b_h\) gives \(\|b_h^w\|\le1+C h^{2/3}r_h^{-2}\), by the second-derivative estimate and the largest coherent variance \(h^{2/3}\).

Take a fixed real smooth compact symbol \(\rho\) supported in \(S\) and initial datum \(u=\mathcal D_h^{-1}\rho^w f\). At \(\tau=0\) the norm of \((1-b_h^w)\rho^w\) is arbitrary-order small in \(h\). Indeed disjoint-support Weyl expansions vanish on the fixed plateau margin, and after dilation by \(r_h\) each parameter is at most \(h^{2/3}r_h^{-2}=h^{1/2}\). The smooth compact remainder estimates give any desired order. The Heisenberg derivative bound integrates to \(C r_h\|f\|^2\) for \(0\le\tau<1\), first on the common graph core and then by Hilbert density. For each fixed \(h\) the physical operator of \(b_h^w\) is compact, by its smooth compact symbol, and norm continuous up to \(\tau=1\). Its expectation therefore passes to the weak endpoint \(T_h^*u\). Using the upper bound on \(b_h^w\) gives
\[
   \|u\|^2\le (1+C h^{2/3}r_h^{-2})\|T_h^*u\|^2+C r_h\|f\|^2 .
\]
Because \(T_h\) is an isometry, \(\|K_hu\|^2=\|u\|^2-\|T_h^*u\|^2\). Consequently
\[
              \|K_h\mathcal D_h^{-1}\rho^w\|
                                      \le C_\rho h^{1/24}.
\]
By taking adjoints, every actual weak endpoint kernel orbit has vanishing localized norm on any such compact region. The same holds for coherent-state probabilities in the scaled representation through smooth cutoff comparison. In particular every fixed compact segment of the zero-position line with bounded \(P,Q\) has a neighborhood where the estimate applies. It leaves unbounded cubic-scale variables and positive-cubic escaping rays outside these compact tubes.

## Replay

The standard-library replay checks the pinned cubic-scale source, the transverse monomial powers, and the patched fast Poisson bracket on rational fixtures with a nonzero transverse cross contribution. It verifies all 48 bracket fixtures, 10 transverse monomial blocks, and the four transport powers. The compact endpoint estimate follows from the operator proof above.

```sh
python ch39-radiation-four-standing-cubic-zero-line.py \
  --cubic-scale ../radiation-four-standing-cubic-scale/README.md
```
