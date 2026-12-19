# Four double-zero exclusions with separate tail ceilings

Let \(P:\mathbb C^5\to M_5(\mathbb C)\) be complex linear with \(\|P(u)\|_{\rm op}\le\|u\|_2\). Let \(\tau\) be its squared tensor Frobenius norm, \(m=\tau/5\), and \(h_s=\|H_s-mI\|_F^2\) for the actual coefficient and physical Grams \(H_C,H_L,H_R\). Assume \(\tau\ge\tau_0=1429/100\) and \(\Delta=h_L+h_R-2h_C\ge0\). A least-spread coefficient slot satisfies this ordering, including ties.

For any unit slice write \(1\ge x_1\ge\cdots\ge x_5\ge0\) for its squared singular values. Each row excludes every spectrum satisfying all three ceilings at once, with equality allowed in each ceiling. The exclusion applies at every slice trace under the stated hypotheses. The margins in the last column are strict lower bounds on the directed residual on the \(15\mathbb EF\) scale defined below.

| Ceiling on \(1-x_2\) | Ceiling on \(x_4\) | Ceiling on \(x_5\) | \(k\) | Closed intervals | Margin |
|---:|---:|---:|---:|---:|---:|
| \(1/3364\) | \(1/22500\) | \(1/22500\) | \(2931/2900\) | 32 | \(1/1000\) |
| \(1/3844\) | \(1/3025\) | \(1/3025\) | \(313/310\) | 55 | \(1/1000\) |
| \(1/12100\) | \(1/400\) | \(1/400\) | \(201/200\) | 65 | \(1/1000\) |
| \(1/13225\) | \(1/196\) | \(1/1764\) | \(2889/2875\) | 42 | \(1/200\) |

The proof uses the Gram and Haar reduction, finite dilation, and signed cofactor sum of the two-box argument. The new estimates combine the slice score with the row error and use the head charge on both powers of the transverse diagonal error. [Two-box proof from #3716](https://github.com/the-omega-institute/trureturing-experiments/blob/155c163ed6693270b921c79019ffc9c572bfa797/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/marginal-cap-1429/least-spread-double-zero-split.md)

## Haar score and the actual Gram column

Write \((\eta,b,c)\) for the ceilings of a fixed row and set \(\delta=\sqrt\eta\). In singular frames at a putative unit direction \(w\), write \(D=P(w)=\operatorname{diag}(d_i)\), \(d_i=\sqrt{x_i}\), \(x=x_3\), \(g=1-x\), \(H=\{1,2\}\), \(J=\{1,2,3\}\), and \(Z=\{4,5\}\). Write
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
Scalar complex duality gives \(b_{ii}\le1-x_i\), so \(r_H\le 2\delta\), \(r_H\le\sqrt{2U}\), \(r_Z\le Z_*=\sqrt b+\sqrt c\), and \(r\le R=2\delta+Z_*\). The actual middle diagonal mass obeys \(x b_{33}\le(G+r)^2\) by the triangle inequality.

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
For the second relation the other four centered Gram diagonals sum to \(m-T\), and the column through \(w\) off its diagonal contributes \(2G^2\) to \(h_C\). In particular \(y\le Y\), \(|T-m|\le y\). Set \(q=m_0-2-b-c\), \(\ell=q-Y\), and \(t_x=(q-x)_+\). Since \(m-T\ge q-x\), we have \(x\ge\ell\) and \((T-m)^2\ge t_x^2\). The resulting bound is
\[
 G\le\bar G(x)=\sqrt{\tfrac58(Y^2-t_x^2)}.
\]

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

Let \(B=\sum_{i\in H,j\in Z}(b_{ij}+b_{ji})\). Choose \(k>1\) as in the table and set \(\rho=k^2-1>0\), \(n=k(k+1-\eta)/2\), and \(Q=(1+\eta/\rho)/n\). For a unit transverse vector \(v\), let \(V=P(v)\). The cap gives positivity of the Hermitian dilations \(L\pm\sqrt\rho\,S_\zeta\) of \(D\pm\sqrt\rho\,\zeta V\), with \(L\) having diagonal blocks \(kI\) and off-diagonal blocks \(-D\), and \(S_\zeta\) having zero diagonal blocks and off-diagonal blocks \(\zeta V\) and its adjoint. Conjugation by \(L^{-1/2}\) and squaring the resulting Hermitian contraction give \(L-\rho S_\zeta L^{-1}S_\zeta\succeq0\). Test on \((e_i,e_i)/\sqrt2\) for each head \(i\), and average over the four phases. The diagonal blocks of \(L^{-1}\) have entries \(k/(k^2-x_j)\), and terms with phase powers \(\pm2\) vanish. The resulting inequality is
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
Each squared entry \(|V_{ij}|^2\) in the linear-minor norm has weight \(\sum_{l\notin\{i,j\}}x_l\). The principal minors additionally contribute \(2\operatorname{Re}\sum_{i<j}d_i d_j\overline{V_{ii}}V_{jj}\). Before bounding, combine the cross terms with the diagonal weights. The signed contribution is \(|\sum_i d_i V_{ii}|^2-\sum_i x_i|V_{ii}|^2\) inside the linear-minor norm. As \(\mathbb E_v|V_{ij}|^2=b_{ij}/4\), the signed contribution makes the weight uniform in form even when \(i=j\).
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
The middle-to-tail entries have reference weight zero. Each transverse basis slice is a contraction, so the transverse row and column masses are at most four each. Thus \(-W\le8\beta\).

Set \(p=8+x-N=10+2x+s-\tau\), \(D_{\rm err}(x)=8((g+\rho)Q-g)\), and \(j(x)=x(a\sqrt x+4\delta\sqrt g)\). Substitute (2) and (1) into (3) and compare with the Haar identity. Using \(x b_{33}\le (G+r)^2\) gives the necessary inequality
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

## Coupling the row error and slice score

The slice score is
\[
 F(w)=2g\alpha+2x\beta+2(\alpha_1\alpha_2+\beta_4\beta_5-\alpha\beta).
\]
Combine it with \(ps-W\) before bounding the widths. The quadratic terms reduce to
\[
 s^2-2(\alpha_1\alpha_2+\beta_4\beta_5-\alpha\beta)
 =\alpha_1^2+\alpha_2^2+\beta_4^2+\beta_5^2.
\]
With \(-W\le8\beta\) this gives
\[
 ps-W-F(w)\le(\tau-12)\alpha+(18-\tau)\beta
                +\alpha_1^2+\alpha_2^2+\beta_4^2+\beta_5^2.
\]
Move \(x(\tau-\tau_0)\) to the right of (4). The excess-mass term on the right is then bounded by \((\tau-\tau_0)(\alpha-\beta-x)\le0\), since \(x\ge\ell>2\eta\). The two linear coefficients at \(\tau_0\) are positive, so
\[
 ps-W-F(w)-x(\tau-\tau_0)\le
 K=(\tau_0-12)2\eta+(18-\tau_0)(b+c)+2\eta^2+b^2+c^2 .
\]

## Head charge and closed interval replay

Set \(\lambda=(g-\eta)/(\rho+\eta)\). The signed error \(4rG+2r^2-2\lambda U\) in (4) has the bound
\[
 C_0(x,G)=4RG+2R^2+6\eta(-2\lambda)_+ .
\]
When \(\lambda>2\), put \(v=r_H\). Using \(r_Z\le Z_*\) and \(U\ge v^2/2\), the error is at most
\[
 4Z_*G+2Z_*^2+4(G+Z_*)v-(\lambda-2)v^2
 \ \le\ C_1(x,G)=4Z_*G+2Z_*^2+\frac{4(G+Z_*)^2}{\lambda-2}.
\]
Use the smaller available bound at \(\bar G(x)\), and denote it by \(C(x)\). The universal bound \(C_0\) is finite through \(x=1\).

With \(m_0\le m\le3\), (4) now gives
\[
 \begin{split}
 &x(\tau_0-20+2\sqrt5+4\sqrt x-x)+\tfrac58t_x^2
   -10(3-m_0)^2-j(x)-D_{\rm err}(x)-K-C(x)
   +\tfrac12\Delta+L_C \ \le\ 0 .
 \end{split}
 \tag{5}
\]
The exact replay certifies strict positivity of the residual before \(\Delta/2+L_C\). Since both terms are nonnegative, this contradicts (5).

On each closed interval \([l,h]\subseteq[\ell,1]\), use \(t_h\) for the lower trace penalty and for the upper Gram bound. The leading term is increasing because its derivative is positive at \(\ell\) by the replay and \(6\sqrt x-2x\) increases on \([\ell,1]\). Evaluate it at \(l\) with lower radical bounds. Bound \(j(x)\) by \(h(a\sqrt h+4\delta\sqrt{1-l})\) with upper radical bounds, and use the greater endpoint value of the affine \(D_{\rm err}\). For the charge, evaluate \(\lambda\) at \(h\) and use \(C_1\) when \(\lambda(h)>2\). Each available charge bound increases with \(G\) and decreases with \(\lambda\) on its domain. Each row's closed intervals cover \([\ell,1]\) with common endpoints. Gram localization excludes \(x<\ell\). This includes the faces \(x_3=1\), \(x_5=0\), and \(\Delta=0\).

## Exact comparison and scope

The two boxes of #3716 have effective triples \((1/3969,1/3969,1/3969)\) and \((1/16384,1/529,1/529)\) by \(x_5\le x_4\). The landed #3712 width gives \((1/19600,1/19600,1/19600)\) by the same order. The R453 all-trace bridge has ceilings \((1/16384,1/200,1/2000)\). Each factor below divides a new ceiling by the corresponding old ceiling. [Landed #3712 proof](least-spread-double-zero.md)

| Row | #3712 | #3716 symmetric | #3716 asymmetric | R453 all-trace bridge |
|---|---|---|---|---|
| 1 | \(4900/841,\ 196/225,\ 196/225\) | \(3969/3364,\ 441/2500,\ 441/2500\) | \(4096/841,\ 529/22500,\ 529/22500\) | \(4096/841,\ 2/225,\ 4/45\) |
| 2 | \(4900/961,\ 784/121,\ 784/121\) | \(3969/3844,\ 3969/3025,\ 3969/3025\) | \(4096/961,\ 529/3025,\ 529/3025\) | \(4096/961,\ 8/121,\ 80/121\) |
| 3 | \(196/121,\ 49,\ 49\) | \(3969/12100,\ 3969/400,\ 3969/400\) | \(4096/3025,\ 529/400,\ 529/400\) | \(4096/3025,\ 1/2,\ 5\) |
| 4 | \(784/529,\ 100,\ 100/9\) | \(3969/13225,\ 81/4,\ 9/4\) | \(16384/13225,\ 529/196,\ 529/1764\) | \(16384/13225,\ 50/49,\ 500/441\) |

Row 1 increases the head ceiling of the symmetric box on the displayed smaller tail range. Row 2 strictly contains the symmetric box, and row 3 strictly contains the asymmetric box. Row 4 strictly contains the R453 all-trace bridge. Relative to the asymmetric box, row 4 extends the head and fourth-square ceilings over a smaller fifth-square range.

Each row has an ordered spectrum \((1-\eta/2,1-\eta,1/2,b,c)\) outside all four comparison boxes, and the exact replay also records a spectrum strictly inside the new ceilings and with strict ordering. The sample traces are below \(2607/1000\), the lower trace bound for the R453 central rows. These samples establish geometric differences between the stated regions of ordered squared singular values. The exclusion itself is conditional on the full complex cap, the trial mass threshold, and the actual Gram-spread condition above. The finite ceilings are sufficient, and optimal ceilings and the global trial-mass bound remain open.

At \(x_3=3/10\), \(k=313/310\) in row 2, the same sufficient scalar residual is \(>1/1000\) with the head charge and localized Gram cap. Its upper bound is \(<-1/100\) when the head charge is omitted, and \(<-7/100\) with the uniform Gram cap \(\sqrt{5/8}\,Y\) substituted and the charge retained. The uniform enclosure also holds when the head quadratic is maximized on \(0\le v\le2\delta\). These comparisons measure the displayed sufficient residual at fixed parameters.

## Exact replay

Run from this directory with Python 3 and assertions enabled.

    python3 -IBS least-spread-double-zero-coupled.py | cmp - least-spread-double-zero-coupled.json

The standard-library replay checks 100 linear cofactors, ten principal cross terms, the Haar prefactors, and the directed inequalities on all 194 closed intervals. The exact receipt includes the least cell bounds, digests of the ordered cell records, and the rational comparison enclosures. [Exact receipt](least-spread-double-zero-coupled.json)
