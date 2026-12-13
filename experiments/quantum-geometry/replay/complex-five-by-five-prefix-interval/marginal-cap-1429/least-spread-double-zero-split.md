# Symmetric and asymmetric double-zero exclusions

Let \(P:\mathbb C^5\to M_5(\mathbb C)\) be complex linear with \(\|P(u)\|_{\rm op}\le\|u\|_2\). Let \(\tau\) be its squared tensor Frobenius norm, \(m=\tau/5\), and \(h_s=\|H_s-mI\|_F^2\) for the actual coefficient and physical Grams \(H_C,H_L,H_R\). Assume \(\tau\ge\tau_0=1429/100\) and \(\Delta=h_L+h_R-2h_C\ge0\). A least-spread coefficient slot satisfies this ordering, including ties.

For every unit slice with ordered squared singular values \(x_1,\dots,x_5\), each of the following pairs is impossible:
\[
 1-x_2\le 1/3969,\quad x_4\le 1/3969;
 \qquad
 1-x_2\le 1/16384,\quad x_4\le 1/529.
\]
Both boxes include their closed boundaries and apply to all slice traces consistent with the hypotheses, including \(x_3=1\). The trial-mass bound over all spectra remains open.

Both boxes strictly contain the earlier symmetric box of width \(1/19600\) under the same hypotheses. Relative to that box, the symmetric width grows by \(400/81\) in each coordinate. The asymmetric head and tail widths grow by \(1225/1024\) and \(19600/529\), respectively. The spectral tuple \((1,1,1/2,1/529,0)\) lies in the asymmetric box and outside the symmetric box. The improvement uses the head-block contribution in the finite dilation (2), which yields a head-mass term in (4) for the low-interval square completion. [Earlier proof](least-spread-double-zero.md#averaging-the-exact-diagonal-interference) · [Experiment PR #3712](https://github.com/the-omega-institute/trureturing-experiments/pull/3712)

## Haar score and the actual Gram column

Set \(\eta=\delta^2\), \(\theta=\gamma^2\) for the head and tail tolerances, respectively. In singular frames at a putative unit direction \(w\), write \(D=P(w)=\operatorname{diag}(d_i)\), \(d_i=\sqrt{x_i}\), \(x=x_3\), \(g=1-x\), \(H=\{1,2\}\), \(J=\{1,2,3\}\), and \(Z=\{4,5\}\). Write
\[
 \alpha_i=1-x_i\ (i\in H),\quad \beta_i=x_i\ (i\in Z),\quad
 \alpha=\sum_{i\in H}\alpha_i,\quad \beta=\sum_{i\in Z}\beta_i,
 \quad s=\beta-\alpha,\quad T=2+x+s .
\]
Extend \(\alpha_i,\beta_i\) by zero outside their respective sets. Let \(u_{ij}=(P(v_\lambda)_{ij})_{\lambda=1}^4\) in an orthonormal basis of \(w^\perp\), \(b_{ij}=\|u_{ij}\|^2\), \(N=\tau-T\), \(U=\sum_{H\times H} b_{ij}\), and \(M=\sum_{Z\times Z}b_{ij}\). Set
\[
 G=\big\|\sum_i d_i u_{ii}\big\|,\quad
 r_H=\sum_{i\in H}d_i\sqrt{b_{ii}},\quad
 r_Z=\sum_{i\in Z}d_i\sqrt{b_{ii}},\quad r=r_H+r_Z .
\]
Scalar complex duality gives \(b_{ii}\le1-x_i\), so \(r_H\le 2\delta\), \(r_H\le\sqrt{2U}\), \(r_Z\le2\gamma\), and \(r\le R=2(\delta+\gamma)\). The actual middle diagonal mass obeys \(x b_{33}\le(G+r)^2\) by the triangle inequality.

For a unit direction \(u\), write \(F(u)=2e_2(u)-4T(u)+6\), where \(e_2\) is the second elementary symmetric function of the five squared singular values. The cap gives \(F\ge0\) by multiaffinity and the vertex values \(6,2,0,0,2,6\). The complex Haar projector moments are \(I/5\) and \((I+\mathrm{Swap})/30\). Contracting them with the tensor gives
\[
 \mathbb E T(u)=m,\quad
 \mathbb ET(u)^2=\frac{\tau^2+\operatorname{tr}H_C^2}{30},\quad
 \mathbb E\sum_j x_j(u)^2=\frac{\operatorname{tr}H_L^2+\operatorname{tr}H_R^2}{30}.
\]
Since \(\operatorname{tr}H_s^2\ge\tau^2/5\) and \(\sum_j x_j(u)^2\le T(u)\), we have \(m\le3\). With \(y^2=4h_C/5\), \(m_0=1429/500\), and \(Y=4(3-m_0)=71/125\), the Haar identity and the Gram-column bound give
\[
 15\mathbb EF=10(3-m)^2-\tfrac58 y^2-\tfrac12\Delta,\qquad
 L_C:=\tfrac58 y^2-\tfrac58(T-m)^2-G^2\ge0 .
\]
For the second relation the other four centered Gram diagonals sum to \(m-T\), and the column through \(w\) off its diagonal contributes \(2G^2\) to \(h_C\). In particular \(y\le Y\), \(|T-m|\le y\). Set \(c=m_0-2-2\theta\) and \(\ell=c-Y\). Then \(x\ge\ell\), \((T-m)^2\ge(c-x)_+^2\), and
\[
 G^2\le \tfrac58\bigl(Y^2-(c-x)_+^2\bigr)
      \le C_G(x-\ell),\qquad C_G=\tfrac54Y .
\]
The last inequality follows from \((c-x)_+=(Y-(x-\ell))_+\).

## Tail mass and finite dilation

Averaging the scalar complex cap on \(\sqrt{1-t}\,e_i+\zeta\sqrt t\,e_j\) on both spatial sides, over the four fourth roots \(\zeta\) of unity, gives
\[
 b_{ij}+b_{ji}\le
 \frac{1-x_i}{t}+\frac{1-x_j}{1-t}+(d_i-d_j)^2
 \qquad(0<t<1).
\]
For the heads at \(t=1/2\) this gives \(b_{12}+b_{21}\le 4-(d_1+d_2)^2\le4\eta\), hence \(U\le6\eta\). For head to middle, minimize the two reciprocal terms and take the endpoint limit if one deficit vanishes. The summed bound on the corresponding transverse mass is
\[
 A:=\sum_{i\in H}(b_{i3}+b_{3i})\le
 4(1-\sqrt x)+a\sqrt x+4\delta\sqrt g,\qquad a=4\eta/(2-\eta).
\]
Here \(1-d_i=\alpha_i/(1+d_i)\le\eta/(2-\eta)\).

Each cross block \(J\times Z\) or \(Z\times J\) has mass at most \(7-\sqrt5\). To see this, restrict the physical inputs and project the scalar coefficient vector to \(w^\perp\). This gives a bilinear contraction from dimensions \(2,3\) to dimension 4, with slices \(B_0,B_1:\mathbb C^3\to\mathbb C^4\). Put \(R_i=I_3-B_i^*B_i\), and let \(V\) be the mass of the block. For any unit \(p\in\mathbb C^3\), the Gram of \(B_0p,B_1p\) is bounded above by \(I_2\). Average the determinant condition for its complement using the complex second Haar moment in dimension 3. It gives
\[
 \|B_0^*B_1\|_F^2+|\operatorname{tr}(B_0^*B_1)|^2
 \le \operatorname{tr}R_0\,\operatorname{tr}R_1+\operatorname{tr}(R_0R_1)
 \le (6-V)^2/2.
\]
The trace of \((I_4-B_0B_0^*)(I_4-B_1B_1^*)\) is nonnegative, so \(V-4\le\|B_0^*B_1\|_F^2\). The quadratic inequality on \(V\le6\) gives the claimed ceiling. The head, head-to-middle, middle diagonal, and the two cross-block bounds now yield
\[
 M\ge \tau-20+2\sqrt5+4\sqrt x-x-b_{33}-s-U-a\sqrt x-4\delta\sqrt g .
 \tag{1}
\]

Let \(B=\sum_{i\in H,j\in Z}(b_{ij}+b_{ji})\). Set \(k=1+3\delta/5\), \(\rho=k^2-1>0\), \(n=k(k+1-\eta)/2\), and \(Q=(1+\eta/\rho)/n\). For a unit transverse vector \(v\), let \(V=P(v)\). The cap gives positivity of the Hermitian dilations \(L\pm\sqrt\rho\,S_\zeta\) of \(D\pm\sqrt\rho\,\zeta V\), with \(L\) having diagonal blocks \(kI\) and off-diagonal blocks \(-D\), and \(S_\zeta\) having zero diagonal blocks and off-diagonal blocks \(\zeta V\) and its adjoint. Conjugation by \(L^{-1/2}\) and squaring the resulting Hermitian contraction give \(L-\rho S_\zeta L^{-1}S_\zeta\succeq0\). Test on \((e_i,e_i)/\sqrt2\) for each head \(i\), and average over the four phases. The diagonal blocks of \(L^{-1}\) have entries \(k/(k^2-x_j)\), and terms with phase powers \(\pm2\) vanish. The resulting inequality is
\[
 \sum_j\frac{k(k+d_i)}{2(k^2-x_j)}(|V_{ij}|^2+|V_{ji}|^2)
 \le \frac{k^2-x_i}{\rho} \le 1+\eta/\rho .
\]
The numerator is at least \(n\). Use denominator bounds \(g+\rho\) for the middle index, \(1+\rho\) for the tails, and \(\rho+\eta\) for the heads. Sum over the two heads and the four transverse basis vectors. All entries of the head block are counted twice, including its diagonals. Thus
\[
 \frac{A}{g+\rho}+\frac{B}{1+\rho}+\frac{2U}{\rho+\eta}\le 8Q,
 \qquad A+gB\le8(g+\rho)Q-\frac{2(g+\rho)}{\rho+\eta}U.
 \tag{2}
\]
The second inequality uses \((g+\rho)/(1+\rho)\ge g\). This argument remains finite at \(x=1\).

## Averaged diagonal contribution and cancellation

For \(V=P(v)\) at a unit transverse direction, phase averaging \(F(\sqrt t\,w+\zeta\sqrt{1-t}\,v)\) gives \(t^2F(w)+(1-t)^2F(v)+t(1-t)K_D(V)\), with
\[
 K_D(V)=2\|[z]\Lambda^2(D+zV)\|_F^2-4(T+\|V\|_F^2)+12 .
\]
Each squared entry \(|V_{ij}|^2\) in the linear-minor norm has weight \(\sum_{l\notin\{i,j\}}x_l\). The principal minors additionally contribute \(2\operatorname{Re}\sum_{i<j}d_i d_j\overline{V_{ii}}V_{jj}\). Before bounding, combine the cross terms with the diagonal weights. The signed contribution is \(|\sum_i d_i V_{ii}|^2-\sum_i x_i|V_{ii}|^2\) inside the linear-minor norm. As \(\mathbb E_v|V_{ij}|^2=b_{ij}/4\), the signed contribution makes the weight uniform in form even when \(i=j\):
\[
 2\mathbb E_v K_D(V)=24-8T+G^2+
                       \sum_{ij}(T-2-x_i-x_j)b_{ij}.
 \tag{3}
\]
The Haar moments \( \mathbb E t^2=1/15\) and \(\mathbb E[t(1-t)]=2/15\) give \(15\mathbb EF\ge F(w)+2\mathbb E_v K_D(V)\). Here the \((1-t)^2 F(v)\) term is nonnegative.

Use the reference squares \((1,1,x,0,0)\) to write the sum in (3) exactly as
\[
 (x-2)U-A-gB-xb_{33}+xM+sN+W,\qquad
 W=\sum_{ij}(\alpha_i+\alpha_j-\beta_i-\beta_j)b_{ij}.
\]
The middle-to-tail entries have reference weight zero. Each transverse basis slice is a contraction, so the transverse row and column masses are at most four each. Thus \(-W\le8\beta\). The coefficient \(p=8+x-N=10+2x+s-\tau\) lies in \([-5,0]\) for the specified boxes. The lower endpoint follows from \(T>2\) and \(\tau\le15\), and the upper endpoint follows from \(12+2\theta<\tau_0\). Consequently
\[
 ps-W\le (-p)\alpha+(8+p)\beta\le K,\qquad
 K=16\theta+10(\eta-\theta)_+ .
\]

Put \(D_{\rm err}(x)=8((g+\rho)Q-g)\) and \(j(x)=x(a\sqrt x+4\delta\sqrt g)\). Substitute (2) and (1) into (3) and compare with the Haar identity. Using \(x b_{33}\le (G+r)^2\) gives the necessary inequality
\[
 \begin{split}
 x(\tau-20+2\sqrt5+4\sqrt{x}-x)+\tfrac58(T-m)^2
      +\tfrac12\Delta+L_C+F(w)
 \ \le\ &
 10(3-m)^2+j(x)+D_{\rm err}(x)+ps-W\\
 &+4rG+2r^2-\frac{2(g-\eta)}{\rho+\eta}U .
 \end{split}
 \tag{4}
\]
In particular the actual spread contrast and the absolute diagonal errors appear here. The coefficient of \(G^2\) cancels against the Gram-column part of \(5y^2/8\). The coefficient of \(U\) includes both its cost in (1) and its contribution to (2).

## Directed verification over the full interval

Set \(C_0=\tau_0-20+2\sqrt5\), \(u=x-\ell\), and
\[
 f(x)=x(C_0+4\sqrt x-x)+\tfrac58(c-x)_+^2 .
\]
The derivative of \(f\) is bounded below by \(C_0+6\sqrt\ell-2\ell-\tfrac54Y\), since \(6\sqrt x-2x\) increases for \(0<x\le1\) and \((c-x)_+\) decreases. The concavity of \(x\sqrt{1-x}\) gives
\[
 j'(x)\le \tfrac32a+
         4\delta\left(\sqrt{1-\ell}-\frac{\ell}{2\sqrt{1-\ell}}\right)
 \quad(\ell\le x<1).
\]
Indeed its second derivative is \((3x-4)/(4(1-x)^{3/2})\). The resulting bound extends to \(x=1\) by continuity. Also \(D_{\rm err}'(x)=8(1-Q)\). Let \(I\) be a directed lower bound on \(f(\ell)-j(\ell)-D_{\rm err}(\ell)-10(3-m_0)^2-K-2R^2\), and let \(S\) be the directed lower bound on the derivative of \(f-j-D_{\rm err}\) given by these inequalities. Dropping the nonnegative terms \(F(w),\Delta/2,L_C\) from the left of (4), increasing \(2r^2\) to \(2R^2\), and using \(ps-W\le K\) yields
\[
 I+Su\le4rG-\frac{2(g-\eta)}{\rho+\eta}U. \tag{5}
\]

For \(x\le 1/2\), use \(g\ge1/2\), \(r_H\le\sqrt{2U}\), \(r_Z\le2\gamma\), and \(G^2\le C_Gu\). Completing the square in \(\sqrt U\) bounds the right side of (5) by
\[
 8\gamma\sqrt{C_Gu}+\frac{4(\rho+\eta)}{1/2-\eta}C_Gu .
\]
Thus with \(S_- = S-4(\rho+\eta)C_G/(1/2-\eta)>0\), (5) would require \(0\ge I+S_-u-8\gamma\sqrt{C_Gu}\). Its lower bound \(I-(8\gamma)^2C_G/(4S_-)\) is positive by the replay.

For \(x\ge1/2\), the right side of (5) is at most \(4R\sqrt{C_Gu}+12\eta^2/(\rho+\eta)\) since \(g\ge0\) and \(U\le6\eta\). Put \(u_*=1/2-\ell\). The replay checks \(S>0\) and \(S^2u_*>4R^2C_G\), so \(I+Su-4R\sqrt{C_Gu}-12\eta^2/(\rho+\eta)\) increases on \([u_*,1-\ell]\). Its value at \(u_*\) is strictly positive in both boxes. The exact rational receipts bound the two residuals jointly by \(>7/10000\) in the uniform box and \(>1/100\) in the tail extension.

## Exact replay

Run from this directory with Python 3 and assertions enabled.

    python3 -IBS least-spread-double-zero-split.py

The standard-library replay checks 100 linear cofactors, ten principal cross terms, the Haar prefactors, integer radical enclosures, and the directed residual bounds on both sides of the split. Its output is recorded in the [exact receipt](least-spread-double-zero-split.json). The analytic inequalities above give the reduction to these checks.
