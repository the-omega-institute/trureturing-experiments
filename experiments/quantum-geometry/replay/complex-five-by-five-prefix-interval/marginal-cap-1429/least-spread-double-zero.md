# Double-zero exclusion in a least-spread coefficient slot

Let \(P:\mathbb C^5\to M_5(\mathbb C)\) be complex linear and satisfy \(\|P(u)\|_{\mathrm{op}}\le\|u\|_2\) for every complex \(u\). Let \(\tau\) be the squared tensor Frobenius norm, \(m=\tau/5\), and \(H_C,H_L,H_R\) the actual coefficient and physical Grams of this tensor. Write \(h_s=\|H_s-mI\|_F^2\). Assume
\[
 \tau\ge\tau_0=\frac{1429}{100},\qquad
 \Delta=h_L+h_R-2h_C\ge0.
\]
This spread ordering includes any least-spread coefficient slot and allows ties. Then for every unit \(w\) in the selected slot, the decreasing squared singular values of \(P(w)\) satisfy
\[
 \max\{1-x_2(w),x_4(w)\}>\varepsilon,\qquad
 \varepsilon=\frac{1}{40000}.
\]
The estimate below first excludes width \(1/40000\). Retaining the exact diagonal interference under Haar averaging widens this to \(1/19600\). Both widths apply to every slice trace and also allow \(x_3=1\).

## Haar score and actual Gram column

Set \(\delta=1/200\), so that \(\varepsilon=\delta^2\). Suppose \(x_2\ge1-\varepsilon\) and \(x_4\le\varepsilon\) at a unit \(w\). In matching singular frames let \(D=P(w)=\operatorname{diag}(d_i)\), \(d_i=\sqrt{x_i}\), \(x=x_3\) and \(T=\|D\|_F^2\). Put \(H=\{1,2\}\), \(J=\{1,2,3\}\), \(Z=\{4,5\}\). In an orthonormal basis \((v_\alpha)_{\alpha=1}^4\) of \(w^\perp\), let \(u_{ij}=(P(v_\alpha)_{ij})_\alpha\), \(b_{ij}=\|u_{ij}\|^2\) and \(M=\sum_{i,j\in Z}b_{ij}\).

For a Haar unit coefficient direction, let \(T(u)=\sum_j x_j(u)\), \(e_2(u)=\sum_{i<j}x_i(u)x_j(u)\), and \(F(u)=2e_2(u)-4T(u)+6\). On the singular-square cube the polynomial is multiaffine. Its vertex values by the number of ones are \(6,2,0,0,2,6\), so \(F\ge0\). The Haar moments of the rank-one projector are \(I/5\) and \((I+\mathrm{Swap})/30\). The second follows from unitary invariance on the symmetric square and trace normalization. In particular,
\[
 \mathbb E T(u)=m,\qquad
 \mathbb E T(u)^2=\frac{\tau^2+\operatorname{tr}H_C^2}{30},\qquad
 \mathbb E\sum_j x_j(u)^2
   =\frac{\operatorname{tr}H_L^2+\operatorname{tr}H_R^2}{30}.
\]
For the last identity, the two pairings in the fourth moment of the coefficient components contract \(\operatorname{tr}[(P(u)^*P(u))^2]\) into the two physical Gram squares. Each physical Gram has trace \(\tau\) and satisfies \(\operatorname{tr}H_s^2\ge\tau^2/5\). The cap gives \(\sum_j x_j(u)^2\le T(u)\), hence \(m^2/3\le m\) and \(m\le3\).

Put \(y^2=4h_C/5\), \(y\ge0\), and \(m_0=\tau_0/5\). Using \(2e_2(u)=T(u)^2-\sum_j x_j(u)^2\) and \(\operatorname{tr}H_s^2=5m^2+h_s\) gives
\[
 \mathbb E F=\frac23(3-m)^2-\frac{y^2}{24}-\frac{\Delta}{30}.
 \tag{1}
\]
Since \(F\ge0\) and \(\Delta\ge0\), this identity implies \(y\le4(3-m)\le71/125\).

Write \(G=\sum_i d_i u_{ii}\). Up to conjugation this is the off-diagonal part of the Gram column through \(w\). The first centered diagonal is \(T-m\), and the remaining four centered diagonals sum to \(m-T\). Counting the two off-diagonal orientations of the first column gives
\[
 h_C\ge\frac54(T-m)^2+2\|G\|^2,\qquad
 |T-m|\le y,\qquad
 \|G\|^2\le\frac58\bigl(y^2-(T-m)^2\bigr).                 \tag{2}
\]
Thus \(\|G\|<9/20\). Also \(T\le2+x+2\varepsilon\), so
\[
 x\ge m_0-\frac{71}{125}-2-2\varepsilon
   =\frac{5799}{20000}>\frac{2899}{10000}=:x_0.
 \tag{3}
\]
These bounds follow from the hypotheses for each putative slice.

## Transverse tail mass

For any physical vectors \(l,r\), the full coefficient vector of \(l^*P(\cdot)r\) has norm at most \(\|l\|\|r\|\) by complex duality. In particular \(b_{ii}\le1-x_i\). Thus \(d_i\sqrt{b_{ii}}\le\delta\) at each \(i\ne3\), using \(1-x_i\le\varepsilon\) in the head and \(x_i\le\varepsilon\) in the tail. By (2),
\[
 x b_{33}\le(\|G\|+4\delta)^2
 <\frac58\bigl(y^2-(T-m)^2\bigr)+\frac{18}{5}\delta+16\varepsilon .
 \tag{4}
\]

Use the same physical unit vector \(\sqrt{1-t}\,e_i+\zeta\sqrt t\,e_j\) on both sides of the scalar cap, with \(0<t<1\) and \(\zeta\in\{1,\mathrm i,-1,-\mathrm i\}\). The average of the squared coefficient norms is at most 1. The diagonal part includes \(((1-t)d_i+td_j)^2\) from the \(w\) coefficient, and the off-diagonal part contributes \(t(1-t)(b_{ij}+b_{ji})\). Consequently
\[
 b_{ij}+b_{ji}\le \frac{1-x_i}{t}+\frac{1-x_j}{1-t}+(d_i-d_j)^2.
\]
For the two heads, \(t=1/2\) bounds the off-diagonal mass by \(4-(d_1+d_2)^2\le4\varepsilon\), so the full head block has mass at most \(6\varepsilon\). For \(i\in H,\ j=3\), minimizing the reciprocal terms, with limiting \(t\) when a deficit vanishes, gives
\[
 b_{i3}+b_{3i}
 \le 2\bigl(1-d_i\sqrt{x}+\sqrt{(1-x_i)(1-x)}\bigr)
 \le 2(1-\sqrt{x}+\varepsilon+\delta).
\]

Each of \(J\times Z\) and \(Z\times J\) is a complex bilinear contraction from input dimensions \(2,3\) into the four transverse coefficients. This follows by restricting the physical vectors and projecting the scalar coefficient vector to \(w^\perp\). Conjugating the left physical input reparametrizes its whole unit sphere. To bound the mass \(N\) of either rectangle, write its two slices as \(B_0,B_1:\mathbb C^3\to\mathbb C^4\), and \(R_i=I_3-B_i^*B_i\succeq0\). For unit \(p\), the Gram of \(B_0p,B_1p\) is bounded above by \(I_2\). The expectation over \(p\) of the determinant inequality for its complement, multiplied by \(3\cdot4\), gives
\[
 \|B_0^*B_1\|_F^2+|\operatorname{tr}B_0^*B_1|^2
 \le \operatorname{tr}R_0\,\operatorname{tr}R_1+\operatorname{tr}(R_0R_1)
 \le 2\operatorname{tr}R_0\,\operatorname{tr}R_1
 \le (6-N)^2/2 .
\]
Here \(N=\|B_0\|_F^2+\|B_1\|_F^2\le6\). The nonnegative trace of \((I_4-B_0B_0^*)(I_4-B_1B_1^*)\) also gives \(N-4\le\|B_0^*B_1\|_F^2\), so \(N\le7-\sqrt5\) by solving the quadratic on \(N\le6\).

Now partition \(\tau-T\) into \(J\times J\), the two rectangles, and \(Z\times Z\). Subtract the bounds on the head block, the entries joining the head to 3, and the rectangles. Together with \(T\le2+x+2\varepsilon\) this gives
\[
 M\ge \tau-20+2\sqrt5+4\sqrt{x}-x-b_{33}-4\delta-12\varepsilon . \tag{5}
\]
Set \(A_0=\tau_0-20+2(559/250)\), \(c=m_0-2-2\varepsilon\), and let \(r_+=\max(r,0)\). From \(m-T\ge c-x\) we get \((T-m)^2\ge(c-x)_+^2\). Multiply (5) by \(x\), apply (4), and bound \(\sqrt5>559/250\). This yields
\[
 xM+\frac58 y^2>S(x)-\frac{18}{5}\delta-16\varepsilon,\qquad
 S(x)=x\bigl(A_0+4\sqrt{x}-x-4\delta-12\varepsilon\bigr)
        +\frac58(c-x)_+^2.                                \tag{6}
\]

## Direct mixed coefficient

For unit \(v\in w^\perp\), put \(A=P(v)\). Let \(a\) be the mass in entries joining \(H\) to index 3 in either direction, \(b\) the mass joining \(H\) and \(Z\) in either direction, and \(e=\|A_{ZZ}\|_F^2\). Define
\[
 g=1-x,\quad k=1+\frac38\delta,\quad
 \rho=k^2-1,\quad Q=\frac{1+\varepsilon/\rho}{1-\varepsilon/2},\quad
 g_0=1-x_0.
\]
For each of the four phases, the cap gives \(\|D\pm\sqrt\rho\,\zeta A\|_{\mathrm{op}}\le k\). Set
\[
 L=\begin{pmatrix}kI&-D\\-D&kI\end{pmatrix},\qquad
 S_\zeta=\begin{pmatrix}0&\zeta A\\\bar\zeta A^*&0\end{pmatrix}.
\]
Then \(L\succ0\) and \(L\pm\sqrt\rho\,S_\zeta\succeq0\). Squaring the Hermitian contraction \(\sqrt\rho\,L^{-1/2}S_\zeta L^{-1/2}\) gives \(L-\rho S_\zeta L^{-1}S_\zeta\succeq0\). Use \((e_i,e_i)/\sqrt2\) for \(i\in H\) and average the four phases. The off-diagonal-block terms have phase powers \(\zeta^{\pm2}\) and vanish. The diagonal blocks of \(L^{-1}\) have entries \(k/(k^2-x_j)\). Multiplying by \((k+d_i)/\rho\) and dropping terms indexed by the head gives
\[
 \sum_{j\notin H}\frac{k(k+d_i)}{2(k^2-x_j)}
                  (|A_{ij}|^2+|A_{ji}|^2)
 \le \frac{k^2-x_i}{\rho}\le1+\frac{\varepsilon}{\rho}.
\]
The numerator satisfies \(k(k+d_i)/2\ge1-\varepsilon/2\). The middle denominator is \(g+\rho\), and each tail denominator is at most \(1+\rho\). Sum the two head inequalities to obtain
\[
 \frac{a}{g+\rho}+\frac{b}{1+\rho}\le2Q,\qquad
 a+gb\le 2(g+\rho)Q .
\]
The second uses \((g+\rho)/(1+\rho)\ge g\). Every resolvent denominator is positive, including at \(x=1\), where the bound gives \(a\le2\rho Q\). In particular,
\[
 4g-2a-2gb\ge-4\bigl(\rho+(g_0+\rho)(Q-1)\bigr).        \tag{7}
\]

For \(\sqrt t\,w+\zeta\sqrt{1-t}\,v\), the phase average of \(F\) is \(t^2 F(w)+(1-t)^2F(v)+t(1-t)K_D(A)\), where
\[
 K_D(A)=2\|[s]\Lambda^2(D+sA)\|_F^2-4(T+\|A\|_F^2)+12.
\]
The average removes all phase frequencies \(\pm1,\pm2\). In the squared norm here the entry \(A_{ij}\) has weight \(\sum_{l\notin\{i,j\}}x_l\), with the same formula for \(i=j\). The only cross terms are \(2\operatorname{Re}\sum_{i<j}d_i d_j\overline{A_{ii}}A_{jj}\), from the principal minors. This follows by extracting one diagonal factor from each linear cofactor term. The reference squares \((1,1,x,0,0)\) have weights \(1,1+x,2,2+x\) on the groups \(a,b,\{33,3Z,Z3\},e\), respectively. The parts of \(K_D(A)\) from the reference weights outside the head therefore sum to \(-2a-2gb+2xe\).

The actual weights are at most \(2\varepsilon\) below their reference values, costing at most \(4\varepsilon\|A\|_F^2\le20\varepsilon\). The reference head block costs at most \(4\cdot6\varepsilon\) since its mass in \(A\) is bounded by the transverse head mass. The term \(12-4T\) is at least \(4g-8\varepsilon\). For the cross terms set \(p_i=d_i|A_{ii}|\). The diagonal cap gives \(\sum_{i\ne3}p_i\le4\delta\) and \(p_3\le\sqrt{x(1-x)}\le1/2\). Thus their contribution to \(K_D(A)\) is at least \(-4\sum_{i<j}p_i p_j\ge-8\delta-32\varepsilon\). Combining these estimates with (7) gives
\[
 K_D(A)\ge 2xe-E,\qquad
 E=4\bigl(\rho+(g_0+\rho)(Q-1)\bigr)+8\delta+84\varepsilon . \tag{8}
\]

## Cancellation and exact comparisons

A Haar unit coefficient direction can be averaged by a Haar transverse \(v\), an independent uniform relative phase, and \(t=|\langle w,u\rangle|^2\). The first two moments of \(t\) are \(1/5,1/15\), so \(\mathbb E[t(1-t)]=2/15\). The transverse average of \(e\) is \(M/4\). The nonnegative endpoint terms and (8) give \(\mathbb EF\ge(xM-2E)/15\). By (1),
\[
 xM+\frac58 y^2\le10(3-m)^2-\frac{\Delta}{2}+2E
               \le10(3-m_0)^2+2E.
\]
Combining with (6) cancels the common spread term and forces \(S(x)<U\), where
\[
 U=10(3-m_0)^2+2E+\frac{18}{5}\delta+16\varepsilon.
\]

On \([x_0,1]\), the function \(6\sqrt{x}-2x\) is increasing and \((c-x)_+\) is decreasing. Differentiating \(S\) thus gives
\[
 S'(x)\ \ge\
 A_0+6(673/1250)-2x_0-4\delta-12\varepsilon-\frac54(c-x_0)
 =\frac{54579}{80000}>0.
\]
This uses \(0<673/1250<\sqrt{x_0}\) and \(c>x_0\). At \(x_0\), replacing \(\sqrt{x_0}\) by the same strict lower bound and evaluating the upper side yields the directed comparison
\[
 S(x)\ \ge\ S(x_0)\
 >\ \frac{1206979077}{3200000000}\
 >\ \frac{377}{1000}\
 >\ \frac{373}{1000}\
 >\ U=\frac{298176767099}{800739990625}.
\]
The positive rational gap between the two rounded bounds is \(1/250\). This contradicts \(S(x)<U\) for the closed spectral box, including its boundary.

## Averaging the exact diagonal interference

Use the full complex cap, trial mass at least \(14.29\), and \(\Delta=h_L+h_R-2h_C\ge0\) as above. Suppose \(x_2\ge1-\varepsilon\) and \(x_4\le\varepsilon\) with \(\delta=1/140\) and \(\varepsilon=\delta^2=1/19600\). For \(x=x_3\) one has \(x>x_*=289/1000\), since \(y\le71/125\) and \(T\le2+x+2\varepsilon\). Keep the same \(b_{ij}\), \(M\), diagonals \(d_i\), and transverse vectors \(u_{ii}\). Set \(g_i=d_i u_{ii}\), \(G=\sum_i g_i\), and \(S_2=\sum_i\|g_i\|^2\). Then \(S_2\le xb_{33}+4\varepsilon\), \(\|G\|<9/20\), and
\[
 \|G\|^2\le\tfrac58(y^2-(T-m)^2),\qquad
 xb_{33}\le(\|G\|+4\delta)^2 .
\]

The pointwise even dilation argument continues to give \(4(1-x)-2a-2(1-x)b\ge-E_{\rm even}\) with \(E_{\rm even}=4[\rho+(1-x_*+\rho)(Q-1)]\), \(\rho=(1+3\delta/8)^2-1\), \(Q=(1+\varepsilon/\rho)/(1-\varepsilon/2)\). Use the same mixed linear cofactor weights from the pointwise calculation. In the average over \(v\in w^\perp\), the squared matrix norm is \((\tau-T)/4\), so the weight perturbation costs at most \(15\varepsilon\). The head mass averages at most \(6\varepsilon/4\) so its reference weights cost at most \(6\varepsilon\), and the constant changes by at most \(8\varepsilon\). The diagonal cross term in \(K_D(A)\) has exact average
\[
 4\operatorname{Re}\sum_{i<j}d_i d_j\mathbb E_v(\overline{A_{ii}}A_{jj})
 =\operatorname{Re}\sum_{i<j}\langle g_i,g_j\rangle
 =\tfrac12(\|G\|^2-S_2).
\]
The mean mixed coefficient is therefore at least \(xM/2-E+\tfrac12(\|G\|^2-S_2)\), with \(E=E_{\rm even}+29\varepsilon\). After the second Haar average and nonnegative endpoint scores,
\[
 xM\le15\mathbb EF +2E+S_2-\|G\|^2 .
\]

The transverse mass comparison gives \(xM\ge x(\tau-20+2\sqrt5+4\sqrt x-x-4\delta-12\varepsilon)-xb_{33}\). On combination one needs an upper bound for \(S_2-\|G\|^2+xb_{33}\). It is at most
\[
 2(\|G\|+4\delta)^2+4\varepsilon-\|G\|^2
 \le\|G\|^2+(36/5)\delta+36\varepsilon .
\]
Keeping the remaining \(\|G\|^2\) via the actual Gram contrast cancels the \((5/8)y^2\) term in \(15\mathbb EF\). Let \(c=1429/500-2-2\varepsilon\). Since \(T\le2+x+2\varepsilon\), \((T-m)^2\ge(c-x)_+^2\). Thus the hypothesis forces
\[
 x(1429/100-20+2\sqrt5+4\sqrt x-x-4\delta-12\varepsilon)
   +\tfrac58(c-x)_+^2
 \le 10(3-1429/500)^2+2E+(36/5)\delta+36\varepsilon.
\]
On \([x_*,1]\) the derivative of the left side exceeds \(33/50\), using the monotonicity of \(6\sqrt x-2x\) and the decreasing positive part. At \(x_*\) the left side exceeds \(373/1000\), while the right is below \(356/1000\). The constants replay supplies each directed rational comparison. Hence \(\max(1-x_2,x_4)>1/19600\) for every unit slice in the selected least-spread class.

## Reproduce

Run from this directory with Python 3 and assertions enabled.

    python3 -IBS least-spread-double-zero.py
    python3 -IBS least-spread-double-zero-averaging.py

The first replay enumerates linear cofactors, checks the Haar factors and verifies the rational margins for the pointwise estimate. The second checks the directed comparisons for the stronger averaged estimate. The complex cap, Gram and Haar reductions are proved above. [Earlier double-zero bound](saturated-double-zero.md)

The same hypotheses give wider symmetric and asymmetric boxes when the finite dilation retains the head-block contribution. [Wider double-zero exclusions](least-spread-double-zero-split.md)
