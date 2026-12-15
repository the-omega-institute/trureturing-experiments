# Chapter 39 degree-56 all-word lower bound

Fix the finite Pell model at revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\). Start from the definite-sheet payload \(ww^{\mathsf T}/10\), with \(w=(2,1,1,-2)^{\mathsf T}\). Each chronological address in \(\{0,\ldots,63\}\) applies the native gate, pinches with common retention \(1-\eta\), and squares and normalizes the payload. Let \(S=\operatorname{tr}(B\rho)\) be the terminal score for the sheet-blind reader \(B=ZZ+ZX+XZ-XX\).

For every finite addressed word of any length, including the empty word, and for either \(D_+=1-S/(2\sqrt2)\) or \(D_{\mathrm{abs}}=1-|S|/(2\sqrt2)\),
\[
 D\ \ge\ P_{56}(\eta)-(9\cdot3^{55}+6\cdot2^{912})\eta^{57},
 \qquad 0\le\eta\le \eta_*=\frac{1}{2^{30}54^2\,124^{54}} .
\]
Here \(P_{56}\) is the Taylor polynomial of the matched pure critical value on \(0(10)^{26}21\), with
\[
 [\eta^{56}]P_{56}=
 \frac{1009562959110155735772433223231972141748200098035491811826114410835}{2^{164}} .
\]
The bound establishes the lower-bound direction on the displayed closed interval. Sharpness for physical words and the largest interval of validity remain open here. [Exact coefficients and certificate](certificate.json)

## Native reduction and stationary series

Write \(H\) for the orthogonal basis with columns \((1,0,0,-1),(0,1,1,0),(1,0,0,1),(0,1,-1,0)\), divided by \(\sqrt2\). In the frame following the chronological product, the payload in this basis is
\[
 \frac12\begin{pmatrix}
 p+V/\sqrt2&U/\sqrt2&0&0\\ U/\sqrt2&p-V/\sqrt2&0&0\\0&0&q+T/\sqrt2&0\\0&0&0&q-T/\sqrt2
 \end{pmatrix},\qquad p+q=1 .
\]
For chronological gates \(G_i\), the product is \(C_i=G_i\cdots G_1\). The exact enumeration starts from \(2C_0=2I\) and builds \(2C_i\) by left multiplication with the next address. For each product it identifies the unique row \(r\) such that \(C_i\) times the frame matrix of row \(r\) is a signed permutation. Diagonal projection commutes with a signed permutation, so the projection pulled back by \(C_i\) is the projection in this row frame. Orthogonal conjugation also commutes with squaring and preserves the normalizing trace. The projector on each of the five chart directions is computed directly from the pinned frame matrices. The initial chart is \((p,q,U,V,T)=(1,0,4\sqrt2/5,3\sqrt2/5,0)\).

The pre-square pinch is the identity plus \(\eta\) times an increment \((dp,-dp,dU,dV,dT)\). On a side of sign \(e=(-1)^r\) the four distinct increments are \(((q-p)/2,-U,(eT-V)/2,(eV-T)/2)\), and at the center they are \((0,0,-V,-T)\). For pinched coordinates marked with tildes, the unnormalized square has block traces \((\tilde p^2+(\tilde U^2+\tilde V^2)/2)/2\) and \((\tilde q^2+\tilde T^2/2)/2\) and axes \(\tilde p\tilde U,\tilde p\tilde V,\tilde q\tilde T\). All five then divide by the sum of the block traces.

Let \(b\) be the smaller plus eigenvalue and \(z=(V-U)/(V+U)\). Then \(r_0=1-2b-q\) is the plus eigenvalue gap and \((U,V)=r_0(1-z,1+z)/\sqrt{1+z^2}\) on the positive chart. At a compatible terminal the effective signed pullback equals \(B\). It gives the loss \(1-(U+V)/2=1-r_0/\sqrt{1+z^2}\). For a row word \(a\), use \(F_a(\eta,z)\) for this loss on a pure inlet matched to terminal \(z\), and \(G_a(\eta)\) for its critical value near \(z=0\). Reflection swaps sides \(0,1\) and negates \(T\). The row and loss formulas therefore give identical critical values and phases for reflected words.

The projective engine divides the five coordinates by \(U\) after each row and starts from \(U=1,V=v,p=\sqrt{(1+v^2)/2},q=T=0\). This implements the preceding homogeneous pinch and square formulas followed by projective rescaling. Its readout is \(1-(1+V)/(2(p+q))\). The real critical match corresponds to inlet stationarity because the map from inlet \(v\) to terminal \(V/U\) has slope 1 at \(\eta=0\). The loss at \(\eta=0\) is \(1-(1+v)/\sqrt{2(1+v^2)}\), with inlet Hessian \(1/4\) at \(v=1\). At truncation degree \(d\) the engine checks stationarity modulo \(\eta^k\), with \(k=\lfloor d/2\rfloor+1\). The nonzero Hessian makes the inlet error \(O(\eta^k)\), and evaluation at a stationary point makes the loss error \(O(\eta^{2k})\), above the requested degree. All series operations are exact. [Projective engine](inputs/exact_c46.py) [Native enumeration](native_gates.py)

## Separating losses

The computation starts with ending \(1\). At depth \(r\) it prepends each of \(0,1,2\) to every preceding survivor, calculates all candidate jets through degree \(r+2\), and retains all ties through degree \(r+1\). All children agree through degree \(r\). The strict reference, chosen by the jets through \(r+2\), extends the preceding strict reference. Every first loser shares at least \(r-2\) trailing rows with that reference. The finite algorithm verifies both properties at every depth. Exhaustive checks at depths \(2,3,4\) give survivors \(21\), then \(021,121\), then \(0021,1021\), with smallest positive gaps \(1/128,3/256,3/1024\), respectively. The prepend estimate below justifies the induction beyond these short words. [Ranking program](ranking.py) [Full branch and gap table](certificate.json)

At depth 54, \(s=(10)^{26}21\) and \(t=00(10)^{25}21\) have common jet through degree 55. Their first gap is \([\eta^{56}](G_t-G_s)=a=134217725/2^{108}\). Put \(v_0=2^{-112}\). The length-55 side prepend adds \(v_0\) to its parent's degree-56 coefficient, and the center adds \(4v_0\).

| Depth-55 suffixes ending in \(1\) | Degree-56 gap from \(0s\) | Count with reflection |
| --- | ---: | ---: |
| \(0s,1s\) | \(0\) | 4 |
| \(2s\) | \(3v_0\) | 2 |
| \(1t,0t\) | \(a\) | 4 |
| \(2t\) | \(a+3v_0\) | 2 |

The positive degree-57 gaps are \(G_{1s}-G_{0s}\) with coefficient \(167772157/2^{110}\), and \(G_{0t}-G_{1t}\) with coefficient \(704643057/2^{110}\). The certificate checks every pair of final branches and verifies the projective jets and phases of their reflections. It then compares the separately generated results against the candidate record.

## Analytic matching, ordering and tail

Set \(x=(b,q,T)/\eta^2\), \(J=\eta x\), and \(h=|\eta|\). The analytic row map is \(x'=\Phi(\eta,J,z)\), \(z'=z+\eta\Psi(\eta,J,z)\). In terms of the pinch increments, it is
\[
\begin{aligned}
 \Delta &= U\,dU+V\,dV+\eta((dU)^2+(dV)^2)/2, \qquad
 \tilde r_0=\sqrt{r_0^2+\eta\Delta},\\
 B_p &= J_b+(dp-\Delta/(\tilde r_0+r_0))/2,\qquad
 Q_p=J_q-dp,\qquad L_p=J_T+dT,\\
 \Phi &= (B_p^2,\ Q_p^2/2+L_p^2/4,\ Q_p L_p)/N,\qquad
 \Psi = \frac{(1-z)dV-(1+z)dU}{U+V+\eta(dU+dV)} ,
\end{aligned}
\]
where \(r_0=1-\eta(2J_b+J_q)\) and \(N=(\tilde p^2+\tilde r_0^2+\eta^2Q_p^2+\eta^2L_p^2/2)/2\) is the trace of the pinched square. All roots use the analytic branch positive at the origin.

On \(h\le 10^{-4},\|J\|_\infty\le1,|z|\le1/4\), the rational majorants give
\[
 |U|,|V|,|dU|,|dV|<13/10,\quad
 |dp|<51/100,\quad |dT|<7/10,\quad |\Delta|<34/10 .
\]
Indeed, \(|r_0-1|\le3h\), \(|T|\le h\), and \(|\sqrt{1+z^2}|\ge\sqrt{1-|z|^2}\). With \(E=6h+9h^2+h(34/10)<1/1000\), the pinched radius square is within \(E\) of 1, and \(|\tilde r_0-1|\le E\). Thus \(|\tilde r_0+r_0|>199/100\). The trace error bound uses \(|\tilde p-1|,|\tilde q|\le h(1+51/100)\), \(|L_p|\le1+7/10\), and the radius square error \(E\). It gives \(|N-1|<1/1000\). The phase denominator is bounded below by \(2(1-3h)/\sqrt{1+|z|^2}-2h(13/10)>19/10\). Substitution gives \(\|\Phi\|_\infty<5\), \(|\Psi|<2\). The certificate checks these rational inequalities. One-variable Cauchy estimates in any unit \(\ell^\infty\) direction on the smaller box \(\|J\|_\infty\le1/2,\ |z|\le1/8\) give derivative caps \((30,40,12,16)\) for \((D_J\Phi,D_z\Phi,D_J\Psi,D_z\Psi)\). These caps allow slack in the \(J\) bounds.

Take \(R=2^{-16}\). For \(|z|\le1/16\) put the pure inlet variable on the circle of radius \(1/32\) centered at the target \(z\). Through 55 rows the smaller box is invariant on this circle and its interior because \(5R<1/2\) and \(3/32+110R<1/8\). The terminal phase drift is at most \(110R<1/32\), so Rouché's theorem gives a single simple matched inlet. Its dependence on the phase and on \(\eta\) is holomorphic. Thus
\[
 |F_a(\eta,z)-F_0(z)|\le16h^2,\qquad F_0(z)=1-(1+z^2)^{-1/2},
\]
using \(\|x\|_\infty\le5\) and \(|\sqrt{1+z^2}|>15/16\). The same bound holds for real convex interpolations of two matched losses on the complex disk. Cauchy on \(|z|\le1/32\) bounds the first and second derivative perturbations by \(512h^2\) and \(32768h^2\). On the boundary \(|F_0'|>1/64>512R^2\), so another Rouché application gives one simple critical point. On the real interval \(F_0''>3/4\), hence this critical point minimizes the matched loss there. The critical point is holomorphic in \(\eta\) and every critical value satisfies \(|G_a|<3\) on \(|\eta|\le R\). All box and radius margins are strict.

Match the pure paths for \(da\) and \(a\) at the same terminal phase, with suffix length \(j=|a|\). Along \(a\) put \(m_i=\|\delta x_i\|_\infty\), \(v_i=|\delta z_i|\). The derivative caps yield
\[
 m_{i+1}\le30h m_i+40v_i,\qquad
 (1-16h)v_i\le v_{i+1}+12h^2m_i,\qquad v_j=0 .
\]
For \(h>0\), take the maxima \(M,W\) of the respective sequences after dividing by \((31h)^i\). The phase inequality implies \(W\le12h^2M/(1-47h)\). Since \(30+480R/(1-47R)<31\), every noninitial normalized mass difference is strictly smaller than \(M\) when \(M>0\). Hence \(M=m_0\le5\). Applying the matched loss formula at cut \(j\) gives \(|F_{da}-F_a|\le16h^2(31h)^j\). Along the critical point of \(F_a+\theta(F_{da}-F_a)\), the \(\theta\) derivative of the critical value is \(F_{da}-F_a\) at that point. Integrating over \(\theta\in[0,1]\) yields
\[
 |G_{da}-G_a|\le16\cdot31^j h^{j+2}.
\]
It also proves agreement through degree \(j+1\).

At a first loss at depth \(r\), compare the child with the depth-\(r\) reference. Telescoping from their common tail of length at least \(r-2\), using \(31R<1/2\), bounds the difference by \(64\cdot31^{r-2}h^r\). It vanishes through degree \(r\), and division by \(\eta^{r+1}\) makes its value at zero the exact gap \(g\). Cauchy at radius \(R\) and the geometric sum for \(\eta\le R/2\) bound the quotient's deviation by \(128\cdot31^{r-2}R^{-2}\eta\). Arbitrary extensions of the loser and the reference to length 55 add at most \(64\cdot31^r\eta\) to this quotient for \(r<55\). The reference chain is nested. The largest combined error divided by \(g\) at \(\eta_*\) is \(2048/67797<1/2\), at depth 55. For a final degree-57 tie the two paths share at least 54 rows, so the corresponding deviation is at most \(64\cdot31^{54}R^{-2}\eta\). Its ratio to the gap is at most \(256/122305902453<1/2\). This covers every first loss and the final ties uniformly. Reflection covers words ending in \(0\). Therefore the minimum over length-55 side-ending row words is \(G_{0s}\) on \(0<\eta\le\eta_*\).

Finally, the coefficients of \(G_{0s}\) satisfy the Cauchy bounds \(3R^{-k}\). Summing from degree 57 proves \(|G_{0s}-P_{56}|\le6R^{-57}\eta^{57}=6\cdot2^{912}\eta^{57}\). [Exact radius and pruning checks](certificate.json)

## Physical gates and transfer

The exact graph has 576 states and 36,864 transitions. Each address has a destination from every state. For either sign, the eight compatible states split equally between ending rows \(0\) and \(1\). At the other 1,136 signed states, write \(M=2H^{\mathsf T}B_{\rm pull}H\) for the effective signed reader. Its plus contribution is
\[
 cp + dV/\sqrt2 + eU/\sqrt2,\qquad
 (c,d,e)=((M_{11}+M_{22})/4,(M_{11}-M_{22})/4,M_{12}/2).
\]
The exact check gives \(c\le2\) and \((2-c)^2\ge\max(d,0)^2+\max(e,0)^2\). With \(U,V>0\) and \(\sqrt{(U^2+V^2)/2}\le p\), Cauchy–Schwarz bounds the plus score by \(2p\). The minus block contributes at most \(2\sqrt2 q\), since \(B\) is symmetric and \(B^3=8B\). Take sign \(+1\) for \(D_+\), and the sign of the score for \(D_{\rm abs}\), with loss one at zero score. [Signed checks](native_gates.py)

Put \(\eta_{\rm box}=2^{-19}\). All real physical trajectories from the seed or a positive pure chart inlet satisfy \(b+q\le2\eta^2,\ |T|\le3\eta^2,\ U>0,\ V>|T|\) for \(0<\eta\le\eta_{\rm box}\). The initial state satisfies these inequalities. Pinching is a positive mixture with diagonal projection. The largest plus eigenvalue after a pinch is at least \((1-\eta)(1-b-q)\ge(1-\eta)(1-2\eta^2)>189/200\), leaving at most \(\eta+2\eta^2\) as the sum of the other eigenvalues. Squaring and normalizing brings their sum to at most \(2\eta^2\), as verified by the rational inequality with denominator \(189/200\). The chart square and positive eigenvalues identify their sum as \(b'+q'\). Positivity gives \(|T|\le\sqrt2 q\). The pinch scales \(V\pm T\) by \(1,1-\eta\) on a side, and scales both by \(1-\eta\) at the center. It preserves \(U>0\). The subsequent square scales \(V,T\) by factors proportional to the pinched plus and minus traces. The larger plus trace preserves \(V>|T|\). The same computations show that \(V/U\) changes by a factor in \([1-\eta,(1-\eta)^{-1}]\) per row, so the phase \(y=\log(V/U)\) changes by at most \(2\eta\).

These inequalities give the following physical floors.

- An incompatible signed pullback has normalized score at most \(1/\sqrt2+2\eta_{\rm box}^2<4/5\). Thus its loss exceeds \(1/5\).
- A compatible word shorter than 55 rows has \(V/U\le(3/4)/(1-54\eta_{\rm box})<6/7\), using the exact seed and Bernoulli's inequality. Thus \(z<-1/13\) and the loss exceeds \(1/1000\). This case includes the empty word whenever its effective sign is compatible.
- For a compatible terminal with \(|y|\ge\epsilon=2^{-12}\), the relation \(z=\tanh(y/2)\) gives \(|z|\ge\epsilon/4\). Since \(1-(1+z^2)^{-1/2}\ge z^2/4\) for real \(|z|\le1\), its loss is at least \(\epsilon^2/64=2^{-30}\).

The exact sum \(\sum_{k=0}^{56}|[\eta^k]P_{56}|(2^{-29})^k\) lies below every floor, and \(\eta_*<2^{-29}\).

For a remaining word, match a pure inlet on its last 55 rows to the actual terminal \(z\). The analytic inlet is real by uniqueness and conjugation. It has positive \(U,V\) by the inlet circle bound and gives a physical pure path. The same phase drift applies to both paths. Working backwards from \(|y|<\epsilon\) gives \(|z|\le\epsilon/2+55\eta<\epsilon\) at every cut, since \(|dz/dy|\le1/2\). Along both paths \(\|J\|_\infty\le3\eta<\epsilon\). Exact interval differentiation on the real box \([0,\eta_{\rm box}]\times[-\epsilon,\epsilon]^4\) gives derivative caps \((2,1,1,2)\) for \((D_J\Phi,D_z\Phi,D_J\Psi,D_z\Psi)\). The rounded upper bounds for each side are \((1.001,0.251,0.001,0.001)\) and for the center \((0.501,0.251,0.001,0.001)\).

With \(M_i,Z_i\) the maxima of the mass and phase differences over cuts \(i,\ldots,55\), summing the phase difference equation backwards gives \(Z_i\le55\eta^2M_i+110\eta Z_i\), hence \(Z_i\le110\eta^2M_i\). Each mass difference strictly after cut \(i\) is at most \((2\eta+110\eta^2)M_i\le3\eta M_i\). Since \(3\eta<1\), this implies \(M_i\) is the mass difference at cut \(i\) and \(M_{i+1}\le3\eta M_i\). Initially \(M_0\le3\) by the real mass bounds and pure inlet. The compatible readout at equal terminal \(z\) has difference bounded by \(3\eta^2 M_{55}\). Thus
\[
 |D-F_a(\eta,z)|\le9\cdot3^{55}\eta^{57}.
\]
The real phase lies within the convexity interval, giving \(F_a\ge G_a\ge G_{0s}\). Adding the two error terms proves the displayed lower bound for positive \(\eta\). For \(\eta=0\), the reader identity gives \(|S|\le2\sqrt2\) on every normalized positive payload, and \(P_{56}(0)=0\). [Exact interval, floor and transfer checks](certificate.json)

## Attachment and phase

The original 57-address lift ends with \(0t\). The modified 59-address lift \((0,10)[0]^3[8]^{52}[1,37]\) ends with \(0s\). The enumerated terminal frame is identical and has \(+B\) pullback for both lifts.

At a common terminal \(z=O(\eta^2)\), a matched incoming scaled mass perturbation is \(O(\eta^i)\) at cut \(i\) by the matching estimate. Backward substitution in the phase equation gives \(\delta z_i=O(\eta^{i+2})\). Thus its leading mass coefficient propagates by \(D_J\Phi(0,0,0)\). For the side row \(e=\pm1\) this matrix sends \((b,q,T)\) to \((b/4,q/2+eT/4,eq/2+T/2)\), and the center sends it to \((b/2,0,0)\). These follow by differentiating the displayed row map at the origin. On length \(L\) side runs ending in \(21\), the leading matched loss correction is \(4^{-(L-1)}x_{b,\rm in}\eta^{L+2}\), since the center removes the leading \(q,T\) contrast. In particular, the matched physical correction starts in degree 57 at depth 55. The common critical \(y\) polynomial through degree 28 has top coefficient \(164976090449987497312577313701/(7\cdot2^{77})\). With phase curvature \(1/4\) at the origin in the \(y\) coordinate, an order-\(\eta^{28}\) displacement from this phase changes the degree-56 loss by one eighth of the squared displacement coefficient. Attainment of the degree-56 lower-bound jet on a winning lift requires a separate physical phase selection argument. [Attachments and exact phase](certificate.json)

## Reproduction

Run from this directory with Python 3.11. The verifier uses Python's standard library, the copied exact arithmetic and interval routines, and the pinned native source. It generates the full ranking independently before reading the candidate's numerical record. The evidence snapshots in [inputs](inputs) preserve the candidate files and the dependencies used by the independent computation.

~~~sh
/usr/bin/python3 -B verify.py | cmp - certificate.json
sha256sum -c evidence.sha256
~~~
