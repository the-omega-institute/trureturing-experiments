# Closed low-spread extension at trial 1431/100

Let \(G\) be Hermitian PSD on \(\mathbb C^5\otimes\mathbb C^5\) with unit complex product cap. Assume its top-five eigenvalue sum \(\tau\) is at least \(1431/100\). Truncate in PSD order to those five modes and fix the least-spread contraction pencil as in R355. Write \(a=3-\tau/5\), \(A=69/500\), and \(y=\sqrt{4h_i/5}\). The physical range is \(0\le y\le4a\le69/125\). The inherited R355 low interval joins the new closed interval \([6183/25000,13/50]\) at its left endpoint, giving \([0,13/50]\). The inherited high interval is \([462057/1000000,69/125]\).

## Product cap on the marked top two directions

At the R355 crossing use \(P(w_0)=\operatorname{diag}(\sqrt{r_1},\sqrt{r_2},\sqrt u,\sqrt{r_3},\sqrt f)\). Write \(s=1-A-y\), \(R=s-u+z\), \(W=R-f\), \(\delta=2-r_1-r_2\), and \(r_3=W+\delta\). Let \(g_{lm}\) be the vector of the four perpendicular coefficient entries at matrix position \((l,m)\). The two top directions contribute \(S_{\rm top}=\frac14\sum_{j=1}^2(\|g_{5j}\|^2+\|g_{j5}\|^2)\) to the perpendicular mean bottom row-plus-column mass \(H\). The factor \(1/4\) is the perpendicular first moment.

For each \(j=1,2\) use left and right test vectors supported in \(\{j,5\}\). Their evaluation factors at coordinate 5 can be chosen to be \(b e^{-i\theta}\) and \(c e^{i\theta}\) with \(b,c\ge0\). The cap gives the squared norm inequality for the coefficient vector of this bilinear evaluation, with right side \((1+b^2)(1+c^2)\). Averaging \(\theta\) leaves the mark's term \((\sqrt{r_j}+\sqrt f\,bc)^2\), the two off-diagonal terms \(b^2\|g_{5j}\|^2+c^2\|g_{j5}\|^2\), and the nonnegative square \(\|g_{jj}+bc\,g_{55}\|^2\). Dropping the last square proves
\[
b^2\|g_{5j}\|^2+c^2\|g_{j5}\|^2
 \le 1-r_j+b^2+c^2+(1-f)b^2c^2-2\sqrt{r_jf}\,bc .
\]
For either entry, set its prefactor to \(1/2\), drop the other entry, and minimize the right side over the other amplitude. Each squared norm is at most \(1-r_jf/(1+(1-f)/2)+2(1-r_j)\). Summing gives
\[
S_{\rm top}\le1-\tfrac23 f+(1+F_c/3)\delta
\]
on the inherited coarse range \(f\le F_c\). Alternatively take \(b=c=\sqrt t\) and use \(\sqrt{r_j}\ge r_j\). This gives
\[
S_{\rm top}\le1-m_t(f)+\gamma_t(f)\delta,\qquad
m_t(f)=\sqrt f-(1-f)t/2,\quad \gamma_t(f)=\sqrt f/2+1/(4t).
\]
Both derivations apply at vanishing entries and repeated squares.

## Use in the first-order estimate

Use \(q=\max(u,R)\), \(p=u r_1r_2r_3\ge uW\), and the R354 lower ratio \(\beta\) on the other bottom entries. The proof there bounds the degree-one charge below by
\[
J_1\ge p\{H+(\beta-1)[H-S_{\rm top}]_+\}-2u\chi\sqrt{f\delta}.
\]
This follows by weighting each of the four top-row or top-column entries by at least \(p\), and the other bottom entries, including the doubled diagonal in the principal-minor comparison, by at least \(p\beta\). The term involving \(\chi\) is the inherited principal-minor cross term. The guards give \(1\le\beta\le1/q\) and \(\beta\ge1/q-\delta/q^2\). The bracket is nonnegative and is at most \(1/q\)-Lipschitz in \(H\), so replace \(p\) by \(uW\) and use \(H\ge H_0-\Delta/(5y)\) with \(H_0=1+(s-f)/2\). For either estimate \(S_{\rm top}\le1-m(f)+\gamma(f)\delta\), the term after the positive part is bounded at \(H_0\) by its affine argument. With \(G_1=5ku\), the resulting charge uses \(G_1W[H_0+(1/q-1)((s-f)/2+m(f))]\). In this substitution the coefficient of \(\delta\) loses at most
\[
G_1\left[\frac{(s-f)/2+m(f)}{r}+(1-r)\gamma(f)\right],
\qquad r=R_0(y_{\rm hi}),
\]
because \(W/q^2\le1/r\) and \(W(\beta-1)\le1-r\). The term \((s-f)/2+m(f)\) is positive for the baseline and for each alternate comparison used. The side-spread loss remains at most \(G_1\Delta/(5y_{\rm lo})\).

With \(m(f)=2f/3\), \(\gamma(f)\le1+F_c/3\), the increase in budget charge before the debit is \(G_1W(1/q-1)2f/3\). Keep its uniform part as an additional packing term \(f(R-f)(2G_1/3)(1/\max(u,R_{\max})-1)\). Within each cell, also keep the residual nonnegative part by replacing \(W,f\) by their lower bounds and \(q\) by its upper bound. The exact comparison uses Young parameter \(13/20\) for the original cross term. For each rational \(t\) in the replay, the alternate increase relative to this baseline has a directed lower bound from the two endpoints of \(m_t(f)-2f/3\), which is concave. Only positive increases with the additional \(\delta\)-debit at most the remaining \(\delta\)-credit are retained. The residual credit is evaluated at the inherited nonnegative lower bound on \(\delta\). These corrections are constant lower bounds on a closed cell. The clipping of \(z\) continues to use the nonnegative packing and the corresponding affine comparison.

## Latitude, cofactor, and phase

The checker keeps R355's two positive rules at squared latitude \(1/6\), the four-coordinate rule with coefficient \((2125/64)k\), and the pair rule with coefficient \((555/16)k\). The two rules preserve the balanced first and second moments of the squared perpendicular coordinates. Fifth-root coordinate phases separate monomials within the degree-four minors, so each comparison retains independent degree-zero, degree-one and degree-two coefficients from its own rule. In particular the degree-two charge is \(25kJ_2\) when its combined side-spread debit fits the budget. The R354 cofactor residual trace bound uses \(\mu\le3+3y/4\) and \(L\le5+3y+2f+4\Delta/(5y_{\rm lo})\). These follow from \(a\ge y/4\) in \(\mu=3-a+y\) and \(L\le5-a+(2+\sqrt{3/2})y+2f+4\Delta/(5y_{\rm lo})\). The phase comparison directs the erased norm downward on the original \(1/10000\) grid and uses the slightly stronger floor \(D=\lfloor10^5(0.501+0.117\rho)\rho\rfloor/10^5-1/10000\). The pinned guarded two-harmonic checker verifies every floor used by a terminal witness comparison.

The symmetric pure pair coefficient in this latitude construction is already optimal under positivity and the required square moments. For squared perpendicular coordinates \(b_i\), write \(m=b_1+b_2\), \(d=b_1-b_2\), and
\[
Q(m,d)=0.018-0.098m+0.1425m^2+0.4375d^2 .
\]
The average \((b_1^4+b_2^4)/2=(m^4+6m^2d^2+d^4)/16\) is convex in \(d^2\), so its upper bound by \(Q\) follows at \(d^2=0,m^2\). At \(0\), the gap is \((1-m)(m-0.4)^2(m+1.8)/16\). At \(m^2\), the gap is \((1-m)(0.5m^3+0.5m^2-0.08m+0.018)\), which is nonnegative by the negative discriminant of the quadratic part. The required moments give \(\mathbb E m=1/2\), \(\mathbb E m^2=3/10\), and \(\mathbb E d^2=1/10\), so \(\mathbb E Q=111/2000\). R355's positive six-point rule attains equality. This bounds the best common pure pair coefficient by \((555/16)k\) for these balanced side rules at the fixed mixed latitude. The result explains why the extension uses the new marked cap charge.

The replay verifies both closed branches and all cell subdivisions, and excludes the seven new panels with strict budget excess \(1/100000\). Omitting an interior panel fails the partition guard. Dropping the marked cap refinements while retaining the stronger phase and cofactor floors leaves an unresolved cell of the final panel.
