# Quadratic residual positivity from complementary Haar moments

Use the least-spread rank-five complex pencil with the unit product cap, trial trace \(717/50\), and squared singular crossing \(s=69/250\). A crossing requires the R235 latitude excess
\[
 \mathcal E=\gamma y^2-B+\tfrac56\Delta+F_4+2sR+
          \rho(y)(e_4/5+J_1+5J_2)
\]
to be nonpositive. For a positive semidefinite Hermitian Gram under the unit cap on all complex product vectors, the top-five eigenvalue sum is strictly less than \(717/50=14.34\). The quadratic estimate uses the joint row and column moments for the signal and its cancellation. [Pencil, crossing and inherited budget](adjugate-cutoff.md)

## Quadratic cofactor and trace cancellation

Use \(A=33/250\), \(h=1-A-s\), \(B=50A^2/3\), \(\gamma=25/24\), \(d=1/20\), and \(\rho(y)=5/[9(3+7/40+(B-\gamma y^2)/(21/20))]\). The other squared singular values are \(r_1,r_2,r_3,f\) in decreasing order, all at most one and with \(f\) the smallest squared singular value of the pencil at the crossing. Set \(w=h-y-f\), \(z_0=R-h+y\) and \(\delta=2-r_1-r_2\), so \(r_3=w+\delta+z_0\). The inherited bounds are \(2/25\le y\le9/20\), \(z_0\ge0\), \(0\le\delta<d\), \(R<13/25\), and \(0\le\Delta<6/125\).

Write \(P(w_0)=D\oplus k\), \(D=\operatorname{diag}(\sqrt{r_1},\sqrt{r_2},\sqrt s,\sqrt{r_3})\), \(k=\sqrt f\), and \(p=(\det D)^2\). We work where \(w>0\), so \(D\) is invertible. The bound \(p\ge sw\) follows from \(r_1r_2\ge1-\delta\) and \((1-\delta)r_3=w+z_0+\delta(1-r_3)\ge w\).
Choose a complex three-plane \(K\subset w_0^\perp\) on which the last diagonal entry of \(P(v)\) vanishes. On \(K\) write \(P(v)=\left(\begin{smallmatrix}M&U\\ V&0\end{smallmatrix}\right)\) and \(t=\operatorname{tr}(D^{-1}M)\). Denote by \(H_2\) the coefficient of degree two in the adjugate of \(P(w_0)+\zeta P(v)\). Trace extraction from the adjugate gives
\[
 \|H_2\|_F\ge\sqrt p\,\big\|UV+k(MD^{-1}M-tM)\big\|_F .
\tag{1}
\]
Indeed, writing \(Y=D^{1/2}(H_2)_{1:4,1:4}D^{1/2}\) and \(e=(H_2)_{55}\), the normalized adjugate identity is
\[
 Y-(\operatorname{tr}Y+ke)I/3
   =\sqrt p\,D^{-1/2}[UV+k(MD^{-1}M-tM)]D^{-1/2}.
\]
The extraction has squared norm at most one because it fixes the traceless part and sends the trace coordinate \(b=\operatorname{tr}Y/2\) to \(-(b+2ke)/3\) with squared functional norm \((1+4f)/9\le1\). Both multiplications on each side by \(D^{1/2}\) contract the Frobenius norm. The identity at \(k=0\) follows by continuity of both expressions in \(k\) with \(D\) and \(P(v)\) fixed.

For unit \(v\in K\), set \(a_U=\|U\|^2,\ a_V=\|V\|^2,\ g=\sqrt{a_Ua_V}\) and \(c=\sqrt{(1-a_U)(1-a_V)}\). If \(g>0\), write \(U=\sqrt{a_U}u,\ V=\sqrt{a_V}\ell^*\) with both \(u,\ell\) unit. The full cap \(\|P(v)\|_{\rm op}\le1\) gives \(\|M^*u\|\le\sqrt{1-a_U}\) and \(\|M\ell\|\le\sqrt{1-a_V}\) by compressing its output and input defects. The compression of \(P(v)\) to the two input and output planes with bases \((\ell,e_5)\) and \((u,e_5)\) has input defect determinant \(c^2-|u^*M\ell|^2\ge0\). Pairing (1) against \(u,\ell\) and using the three bounds gives
\[
 g\le\|H_2\|_F/\sqrt p+k\,\|D^{-1}\|_{\rm op}\, c+k|t|c .
\tag{2}
\]
This inequality also holds for \(g=0\).

Let \(G_U,G_V\) be the Grams of the maps \(U,V\) on \(K\), representing squared norms as Hermitian forms on the coefficient space. These are positive contractions. The function \(c\) on the unit sphere equals the norm of the holomorphic quadratic map
\[
 v\longmapsto (I-G_U)^{1/2}v\otimes(I-G_V)^{1/2}v.
\]
For a scalar linear functional \(t\) and a vector-valued holomorphic quadratic \(Q\) on \(\mathbb C^3\), the Haar norms satisfy
\[
 \|tQ\|_{L^2}^2\le \frac35\,\|t\|_{\rm coeff}^2\|Q\|_{L^2}^2 .
\tag{3}
\]
Represent \(Q\) by its symmetric coefficient tensor and \(tQ\) by the orthogonal symmetrization of its tensor product with the coefficient vector of \(t\). Orthogonal symmetrization contracts the tensor norm. The squared Haar norms in degrees two and three are \(2!/(3\cdot4)\) and \(3!/(3\cdot4\cdot5)\) times the squared tensor norms, from the complex sphere moment formula. Their ratio is \(3/5\).

Writing \(\sigma=\sqrt{3/5}\), take \(L^2\) norms in (2) on the unit Haar sphere of \(K\) and use (3). Restricting the coefficient tensor of \(H_2\) from \(w_0^\perp\) to \(K\) contracts its squared norm, with squared Haar normalization ratio \((2!/(4\cdot5))/(2!/(3\cdot4))=3/5\). The result is
\[
 J_2\ge \frac{3p}{5}
  \big(\|g\|_2-k(\|D^{-1}\|_{\rm op}+\sigma\|t\|_{\rm coeff})\|c\|_2\big)_+^2 .
\tag{4}
\]
Here the coefficient norm of a linear functional is its supremum on the unit sphere.

The coefficient Gram bound \((3-a-y)I\preceq G\preceq(3-a+y)I\) implies
\(\|\langle P(w_0),P(\cdot)\rangle_F\|_{\rm coeff}\le\sqrt{2yz_0}\) on \(K\). The slack of \(G-(3-a-y)I\) at \(w_0\) is \(z_0-(A-a)\le z_0\), and its quadratic forms on unit vectors are bounded by \(2y\). Subtract this Frobenius pairing divided by \(s\) from \(t\), using an inner product linear in its second entry. The third diagonal coefficient cancels. For a diagonal entry \(i\), the full product cap gives \(\|M_{ii}\|_{\rm coeff}\le\sqrt{1-D_{ii}^2}\) by subtracting the squared contribution on \(w_0\) from the squared coefficient norm of the product test, which is at most one. The two top trace weights have absolute values at most \(1/s-1\) by monotonicity of \((r/s-1)/\sqrt r\) for \(r\ge s\). The last has absolute value \(|s-r_3|/(s\sqrt{r_3})\). Consequently
\[
 \|t\|_{\rm coeff}\le
  (1/s-1)\sqrt{2\delta}+\frac{\sqrt{2y z_0}}s+
  \frac{\sqrt{1-w}}{s\sqrt w}\big(|s-w|+\delta+z_0\big).
\tag{5}
\]

## Joint Haar moments

Both Grams on \(K\) have trace at least \(x=(2-a-\sqrt{y^2+4\Delta/5}-f)_+\) by the side-marginal bound and the cost of removing at most one unit from each Gram on \(w_0^\perp\). For any common lower trace \(\xi\in[1,2]\), let
\[
 H_0(\xi)=\frac{\xi^2+(\xi-1)^2}{12},\qquad
 C_0(\xi)=H_0(3-\xi),\qquad
 D_0(\xi)=\frac{(3-\xi)^2+1+(2-\xi)^2}{12}.
\]
Writing \(H=\|g\|_2^2\) and \(C=\|c\|_2^2\), the Haar moments imply
\[
 H\ge H_0(\xi),\qquad C\le 1-2\xi/3+H,\qquad C\le D_0(\xi).
\tag{6}
\]
The first bound controls the overlap of two positive contraction Grams. The squared-product moment is \((\operatorname{tr}G_U\operatorname{tr}G_V+\operatorname{tr}G_UG_V)/12\). Scaling both traces down to \(\xi\) decreases this moment. Minimize the overlap after scaling at an extreme point of the trace-\(\xi\) positive contractions with spectrum \(1,\xi-1,0\). In this eigenbasis the other Gram's diagonal can put one unit on the zero slot and \(\xi-1\) on the middle slot, giving the minimum \((\xi-1)^2\). The second inequality follows by expanding \(c^2=1-a_U-a_V+g^2\) and using the first moments. For the third, the complementary Grams have traces at most \(3-\xi\in[1,2]\) and squared Frobenius norms at most \(1+(2-\xi)^2\) by concentrating the eigenvalue mass up to one per coordinate. Cauchy–Schwarz bounds their overlap by the same value. Apply the squared-product moment formula to these complementary Grams.

On a tile \([y_l,y_u]\times[f_l,f_u]\), let \(w_l=h-y_u-f_u\), \(w_u=h-y_l-f_l\), \(x_0=2-A-y_u-f_u\), and \(b=2/(5y_l)\). Concavity of the square root gives a common trace lower bound \(\xi=x_0-b\Delta\). Take a directed upper bound \(\Theta\) for the part of the cancellation coefficient in (4) independent of \(\delta,z_0\),
\[
 \Theta\ge\sqrt{f_u}\left(\frac{1}{\sqrt{\min(s,w_l)}}+
 \frac{\sigma\sqrt{1-w_l}}{s\sqrt{w_l}}\max(|s-w_l|,|s-w_u|)\right).
\]
When \(\Theta\le1\) and \(C_0(x_0)\ge\Theta^2 H_0(x_0)\), the map \(H\mapsto\sqrt H-\Theta\sqrt{1-2\xi/3+H}\) is nondecreasing for \(H\ge H_0(\xi)\). The second radicand is positive there, and its difference from \(\Theta^2 H\) is at least \(C_0(\xi)-\Theta^2 H_0(\xi)\ge C_0(x_0)-\Theta^2 H_0(x_0)\). Thus (6) gives
\[
 \|g\|_2-\Theta\|c\|_2\ge
 \sqrt{H_0(\xi)}-\Theta\sqrt{C_0(\xi)}
 \ge q-\tfrac5{12}(1+\Theta)b\,\Delta ,
\]
where \(q\) is a directed lower bound on \(\sqrt{H_0(x_0)}-\Theta\sqrt{C_0(x_0)}\). The function \(x\mapsto\sqrt{H_0(x)}\) is \(1/\sqrt6<5/12\)-Lipschitz by the norm inequality for \((x,x-1)/\sqrt{12}\). The same constant applies to \(\sqrt{C_0}\).

Let \(n\ge\sqrt{D_0(x_0-b(6/125))}\), an upper bound on \(\|c\|_2\) by monotonicity of \(D_0\). Take \(k_u\ge\sqrt{f_u}\), \(\sigma_u\ge\sigma\), and \(m_u,a_u,b_u\) as directed upper bounds for \(\sqrt{1-w_l}/(s\sqrt{w_l}), (1/s-1)\sqrt2,\sqrt{2y_u}/s\), respectively. Define the nonnegative loss
\[
 e_{\rm loss}=\tfrac5{12}(1+\Theta)b\Delta+
   n k_u\sigma_u\big[m_u(\delta+z_0)+a_u\sqrt\delta+b_u\sqrt{z_0}\big].
\]
Equations (4)–(6) imply \(J_2\ge(3sw_l/5)(q-e_{\rm loss})_+^2\).

## Latitude excess

The spectral and first-order terms in the [inherited latitude budget](adjugate-cutoff.md) give
\[
 \mathcal E\ge E_0(y,f)+2s z_0+
       \frac{1198041567}{1540496575}\delta+
       \frac{390695}{546114}\Delta+5\rho(y)J_2.
\]
For \(9f/4\le1139/8000\) the first-order penalty vanishes and
\[
 E_0=\gamma y^2+2s(h-y)-B+2fw+
   \rho(y)\left[s(h-y)/5+(1+(2-d)s)fw/5+sw+
                 \min(s,w)(w+s)/2\right].
\]
Minimize the quadratic in \(y\) at its vertex clamped to the tile. The other terms have nonnegative factors. Use lower endpoints for \(\rho(y),f,w,h-y\) and the increasing function of \(w\) in the last term. If \(q>0\), take \(W=3\rho(y_l)sw_l\) and bound \(5\rho(y)J_2\) by \(W(q^2-2q e_{\rm loss})\) using the tangent to the squared positive part. This leaves linear credits on the three auxiliaries and two square-root losses. When the new credits are positive, each \(b_0 t-c_0\sqrt t\) is bounded below by \(-c_0^2/(4b_0)\) for \(t\ge0\) by completing the square.

## Verified intervals

The verifier uses rational endpoints, exact fraction arithmetic, and integer square roots rounded outwards on the \(10^{-10}\) grid. Every \(f\) band has 370 equal \(y\) subdivisions covering \([2/25,9/20]\). The excess is uniform over all admissible auxiliary parameters. The last column is the residual contribution after absorbing the cancellation losses, so it bounds \(\mathcal E-E_0(y,f)\) from below.

| Closed \(f\) band | \(f\) subdivisions | Excess strictly above | Increment over \(E_0\) strictly above |
| --- | ---: | ---: | ---: |
| \([0,3/100000]\) | 1 | \(13/10000\) | \(3/1000\) |
| \([3/100000,2/125]\) | 64 | \(77/100000\) | \(11/20000\) |
| \([2/125,1/40]\) | 36 | \(13/4000\) | \(7/50000\) |

The fixed grid has 37,370 closed cells. At the previous gap \((y,f)=(8/25,1/200)\), the full auxiliary excess is \(>1/500\). At its zero-auxiliary tuple the quadratic lower bound is \(J_2>37/5000\), above the required \(521537041/105000000000\).

The inherited proof excludes all \(f\ge 2/125\) at the same trial trace and crossing level. Its low endpoint is the upper endpoint of the second band above. The ranges together exclude every crossing on the least-spread pencil. By the rank-five truncation, any admissible top-five eigenvalue sum at least \(717/50\) would supply such a crossing. The attained maximum is therefore strictly below \(717/50\). [Higher-\(f\) exclusions and compactness](adjugate-cutoff.md#exact-interval-results)

## Exact replay

Run from this directory with Python 3.10 or later.

    python3 -IBS verify_complementary_haar.py
    python3 -IBS verify_adjugate_cutoff.py

The first command verifies the rational low- and mid-range excess. The second command provides the inherited high-range exclusion at \(717/50\). [Complementary Haar results](complementary-haar-output.json) · [High-range results](adjugate-cutoff-output.json)
