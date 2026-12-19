# Eighth-order minimum in the fixed Pell laboratory

For either signed or absolute loss, the infimum over all finite native words satisfies
\[
\inf_w D(w,\eta)=P_7(\eta)+\frac{1436639}{4194304}\eta^8+O(\eta^9)
\qquad(\eta\downarrow0).
\]
The lower bound is uniform over all depths and the upper bound uses a positive-reader word of length \(O(1/\eta)\) for every sufficiently small real \(\eta>0\). The constants are uniform across fractional phases. In particular every finite word exceeds the exact budget \(P_7\) for sufficiently small positive \(\eta\). Here
\[
P_7=\frac7{32}\eta^2+\frac{19}{64}\eta^3+\frac{621}{2048}\eta^4+
\frac{2269}{8192}\eta^5+\frac{15985}{65536}\eta^6+\frac{8147}{32768}\eta^7 .
\]
Write \(P_j\) for its degree-\(j\) truncation. The proof uses the previously reviewed pullback, mass invariant, near-optimum localization and degree-four phase equation. The seventh-order derivation supplies the pullback, localization and lower-order context. The R588 lower and upper audits independently checked the two bounds developed here. [Seventh-order derivation](../seventh-order/PROOF.md) · [Eighth-order replay](README.md)

## Model and seven-row comparison

Use the real seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), and the 64 orthogonal addresses at commit `33b070763fe518b562f133e8d4abe9b2ea54f734`, tree `73d769caf4c5e6f478f8b8202b703f81be32292d`. In application order the new gate multiplies the prefix product on the left. Each step conjugates, applies the laboratory-coordinate pinch \(c\rho+(1-c)\operatorname{diag}\rho\) at shared \(c=1-\eta\), squares, and divides by the trace of the square. The fixed reader is \(B=E_{02}+E_{21}+E_{20}-E_{12}\), with \(E_{ij}\) the pinned square axes. For \(S=\operatorname{tr}(B\rho)\), the losses are \(1-S/(2\sqrt2)\) and \(1-|S|/(2\sqrt2)\). Include the empty word.

The pullback variables are \((pI+uX+vZ)/2\oplus(qI+tZ)/2\), \(p+q=1\), \(r=\sqrt{u^2+v^2}=1-q-2b\), and \(y=\log(v/u)\). The seed has \((u,v)=(4/5,3/5)\). Put \(a=1-\eta/2\). A side sign \(s=1,-1\) for row \(0,1\) respectively maps the inlet to
\[
(\tilde p,\tilde q,\tilde u,\tilde v,\tilde t)=(cp+\eta/2,cq+\eta/2,cu,av+s\eta t/2,at+s\eta v/2).
\]
A center row \(2\) multiplies \(v,t\) by \(c\). The squaring normalizer is \(Z_M=(\tilde p^2+\tilde q^2+\tilde u^2+\tilde v^2+\tilde t^2)/2\). On a winning reader the loss is \(1-rF(y)\), with \(F(y)=\cosh(y/2)/\sqrt{\cosh y}\). The invariant gives \(b+q\le2\eta^2\), \(|t|\le q\) and \(|\Delta y|\le-\log c\). [Seventh-order derivation](../seventh-order/PROOF.md) · [Model table](../phase-envelope/model.json)

In the window \(D\le P_7+\eta^8\), R586 gives \(z=y/\eta^3=O(1)\) and forces a winning reader and a sextic-minimizing five-row suffix. For each extension of a sextic-minimizing five-row suffix, the loss through degree seven is \(P_7+\eta^6(z-3/16)^2/8-15\eta^7(z-3/16)/256+g_\sigma\eta^7\), where \(32768g_\sigma\) is one of \(0,6,64,70\). Completing this square and applying the window forces the final six rows to be one of
\[
001021,\quad 101021,\quad 010120,\quad 110120,
\]
with \(z=3/16+O(\eta)\). In fact the least positive seventh-order gap is \(6/32768\), whereas both the window and the comparison remainder are of order eight. The seed angle is \(\log(3/4)\), so the increment bound forces \(n\ge \log(4/3)/(2[-\log(1-\eta)])\) for sufficiently small \(\eta\). The window has at least eight rows, and backtracking puts all eight recent inlet angles within \(O(\eta)\) of zero.

Use the pure inlet reference for the last seven rows with exactly matched terminal \(y\). The analytic inverse exists near the pure Bell inlet because at \(\eta=0\) the inlet-to-outlet map of the pure angle is the identity. With \(m=(b,q,t)\), the derivatives of the mass map in \((m,y)\) are \(O(\eta),O(\eta^2)\), and the derivatives of the angle increment are \(O(\eta),O(\eta^3)\). These R586 bounds follow by differentiating the minor quadratic outputs and the side log increment. They hold on a common box for the actual and pure trajectories. Indeed the pinched minor inputs are \(O(\eta)\) with mass derivatives \(O(1)\) and angle derivatives \(O(\eta)\). The side extra angle increment is \(\log(1+s\eta t/(2av))\) with \(v\) bounded below. These arguments also give the same derivative orders on compact angle intervals.

For differences at state \(i\), bound the largest later differences \(M_i,Y_i\) of mass and angle. Summing backward from the common terminal angle gives \(Y_i\le C\eta M_i+C\eta^3Y_i\). The forward mass estimate gives \(M_i\le\|\delta m_i\|+C\eta M_i+C\eta^2Y_i\). Absorption gives \(Y_i=O(\eta\|\delta m_i\|)\). Thus each mass step contracts the difference by \(O(\eta)\), and seven steps take the initial \(O(\eta^2)\) discrepancy to \(O(\eta^9)\). The identical terminal angle transfers this error directly to the loss. This comparison holds at arbitrary depth and also applies to a positive-reader witness ending in one of the seven-row patterns with bounded \(z\).

## Exact coefficients and the moving phase

Set \((P,Q,T)=(p,q,t)/(\sqrt2\,u)\) and \(H=v/u\). A pure inlet has \(P=\sqrt{(1+H^2)/2}\) and \(Q=T=0\). For a side row write \(s=1-2\,\mathrm{row}\) and use
\[
(\widehat P,\widehat Q,\widehat U,\widehat H,\widehat T)
=\big(cP+\eta(P+Q)/2,\ cQ+\eta(P+Q)/2,\ c,\ aH+s\eta T/2,\ aT+s\eta H/2\big).
\]
For a center use \((P,Q,1,cH,cT)\). Divide the squared blocks by the new major coordinate to get
\[
(P',Q',H',T')
=\left(\frac{\widehat P^2/2+(\widehat U^2+\widehat H^2)/4}{\widehat P\widehat U},
\frac{\widehat Q^2/2+\widehat T^2/4}{\widehat P\widehat U},
\frac{\widehat H}{\widehat U},
\frac{\widehat Q\widehat T}{\widehat P\widehat U}\right).
\]
The common trace normalizer cancels. The winning loss and radial loss are \(1-(1+H)/(2(P+Q))\) and \(1-\sqrt{(1+H^2)/2}/(P+Q)\).

Match the terminal \(H\) to \(\exp(z\eta^3)\) by solving one inlet coefficient at a time. The pure angle map at \(\eta=0\) is the identity, so each new inlet coefficient is the current one plus the corresponding terminal residual coefficient. Exact rational polynomial arithmetic gives the symbolic coefficients below. For an independent radial comparison, the maintained seventh-order homogeneous square evaluates \(z=-1,0,1\) exactly. These evaluations determine the radial coefficient polynomials through degree eight since each power of \(z\) in the analytic expansion costs three powers of \(\eta\). At degree nine the projective replay checks that an eight-row extension or a mixed inlet can change the leading discarded coefficient. It tests all 36 eight-row extensions and a mixed inlet for each seven-row pattern. [Exact checker](check_exact.py)

For each of the twelve seven-row patterns \(\sigma\) above the resulting expansion is
\[
 D=P_7+\frac{\eta^6}{8}(z-z_0)^2
       -\frac{15\eta^7}{256}(z-z_0)
       +\eta^8\left(\frac{A_\sigma}{4194304}-\frac{313}{8192}z+\frac{z^2}{256}\right)
       +O(\eta^9),\qquad z_0=\frac3{16}.
\]
The radial quadratic at degree eight is \(z^2/32\) and \(r(1-F(y))\) contributes \(-7z^2/256\) at that degree. The constant \(A_\sigma/4194304\) is the aligned radial coefficient. Completing the square moves the center to \(z_0+15\eta/64\) and subtracts \(225\eta^8/32768\). In the window \(z=z_0+O(\eta)\), evaluate the eighth-order polynomial at \(z_0\) with error \(O(\eta^9)\). The pure reference is analytic in \((\eta,y)\) near zero by the implicit function theorem. After \(y=z\eta^3\), Taylor's theorem gives a uniform ninth-order error for the bounded \(z\) from localization and the finite set of suffixes. Together with the seven-row comparison this gives
\[
D=P_7+\frac{A_\sigma-58272}{4194304}\eta^8
  +\frac{\eta^6}{8}\left(z-z_0-\frac{15}{64}\eta\right)^2+O(\eta^9).
\]

| Final six rows | Seventh-last row | Aligned radial numerator \(A_\sigma\) | Minimized eighth numerator |
| --- | --- | ---: | ---: |
| \(101021\) or \(010120\) | Side | 1494911 | 1436639 |
| \(101021\) or \(010120\) | Center | 1495103 | 1436831 |
| \(001021\) or \(110120\) | Side | 1500031 | 1441759 |
| \(001021\) or \(110120\) | Center | 1500223 | 1441951 |

A pure reference only six rows back loses \(64/4194304\) from the eighth coefficient after a side and \(256/4194304\) after a center. The R586 odd witness ends in \(0001021\) and its eighth-order radial intercept is in the third row of the table. The smallest entry and nonnegative square give the uniform lower bound. Outside the window \(D>P_7+\eta^8\), which already exceeds this lower bound. [Exact checker](check_exact.py)

## Effect of varying a native block

Let \(x=t/v\), \(W(y)=e^{2y}/(1+e^{2y})\) and \(C_2(w)=(1+w)/8\). At a side the exact updates include
\[
 q'=\frac{(cq+\eta/2)^2+v^2(ax+s\eta/2)^2}{2Z_M},\qquad
 Z_M=1+(-3/2+w/2)\eta+O(\eta^2)
\]
where the leading angle weight \(w\) is fixed at the block inlet. The side also updates
\[
 x'=\frac{cq+\eta/2}{a-cq}\frac{ax+s\eta/2}{a+s\eta x/2},
 \qquad e_i=\log(1+s_i\eta x_{i-1}/(2a)).
\]
Its increment in \(y\) is \(\ell+e_i\), where \(\ell=\log(a/c)\). Each fixed side-only block starts at an actual angle \(y_{\mathrm{in}}\) in a compact interval and at masses \(O(\eta^2)\). Its nominal angles are \(y_i^0=y_{\mathrm{in}}+i\ell\), commencing at index zero. Actual angles differ along the block by \(O(\eta^3)\), so \(v_i^2=W(y_i^0)+O(\eta^2)\).

For use at internal rows put \(w=W(y_{\mathrm{in}})\). At side \(i\), \(q_i=\eta^2 C_2(W(y_{i-1}^0))+\eta^3[g(w)+w s_i s_{i-1}/8]+O(\eta^4)\) for \(i\ge2\), and \(x_i=s_i\eta^2/4+O(\eta^3)\) for \(i\ge1\). For the first formula the numerator \((\tilde q^2+\tilde t^2)/2\) has cubic terms \(q_{i-1}\eta/2+v_{i-1}^2 s_i x_{i-1}\eta/2\), and the normalizer is \(1+(-3/2+w/2)\eta+O(\eta^2)\). This gives the stated sign term and a function \(g\) of \(w\). Expanding the two factors in \(x'\) gives, through degree four, their product
\[
\left[\frac{\eta}{2}+\frac{\eta^2}{4}+q+\frac{\eta^3}{8}+O(\eta^4)\right]
\left[x+\frac{s\eta}{2a}+O(\eta^4)\right].
\]
Consequently, for \(i\ge5\), the sign dependence of the side log is
\[
\begin{aligned}
e_i={}&\frac{\eta^3}{8}s_i s_{i-1}
 +\eta^4\left[\left(\frac3{16}+\frac{C_2(W(y_{i-3}^0))}{4}\right)s_i s_{i-1}
                          +\frac{s_i s_{i-2}}{16}\right]\\
 &+\eta^5\left[g_1(w)s_i s_{i-1}+g_2(w)s_i s_{i-2}
        +\frac{s_i s_{i-3}}{32}+\frac{w}{32}s_i s_{i-1}s_{i-2}s_{i-3}\right]
   +O(\eta^6).
\end{aligned}
\]
Here \(g_1,g_2\) depend only on \(w\). The lag-three term comes from twice propagating the preceding \(x\) under the leading multiplier \(\eta/2\) and applying the angle increment. The four-sign product comes from the cubic \(q_{i-2}\) term. The logarithm's square is \(O(\eta^6)\). The expansion through degree four already applies for \(i\ge3\). All errors are uniform on the common compact interval. The exact replay also derives the substitution differences directly from \(q'\), \(x'\), and \(v_i^2=w+iw(1-w)\eta+O(\eta^2)\). It allows arbitrary bounded coefficients at degrees two and three of \(q\) and degrees two through four of \(x\). Every actual inlet with \(q,x=O(\eta^2)\) is included by choosing the degree-two coefficients \(q/\eta^2,x/\eta^2\) and all higher coefficients zero. The finite recurrence has uniform Taylor errors since the denominators stay bounded away from zero on the compact inlet interval. [Exact checker](check_exact.py)

The native identity-product pairs \(A=(0,10)\) and \(F=(1,26)\) have rows \(00,10\). Use these pairs to form two types of substitution.

- Replace \(V=AFAF\) by \(U=AAFF\). The first and last two rows agree. The lag-one correlation agrees and the lag-two difference is \(4\). The degree-four adjacent weights vary by \(O(\eta)\) inside the block. The exit angle increases by \(\eta^4/4+O(\eta^5)\).
- Replace \(V'=A^{34}F^{32}A^2\) by \(U'=A^2F^{32}A^{34}\). These 136-row blocks share four initial and four terminal rows. The lag-one, lag-two, lag-three and four-consecutive-sign sums agree, since the negative signs and all affected summands translate within a constant-positive background. The time-weighted adjacent sum increases by \(8192\). Each of the 32 negative signs changes two adjacent products by \(-2\), and translating each sign 64 rows earlier raises the weighted sum by \(2\cdot2\cdot32\cdot64\). In the degree-four term, \(W(y_{i-3}^0)=w+(i-3)w(1-w)\eta+O(\eta^2)\). Thus the exit angle increases by \(256w(1-w)\eta^5+O(\eta^6)\). The first four steps agree at their actual input, so no assumption of a pure block inlet is needed.

These exit-angle increments transfer to the terminal angle with one more power of \(\eta\) in the error. At the start of the common terminal rows of a block the mass difference is \(O(\eta^2)\) and the angle difference is \(O(\eta^3)\), using the identical nominal angles. After two common rows the mass difference is \(O(\eta^4)\) and after four it is \(O(\eta^5)\) by the derivative bounds. For a common following suffix of length \(L=O(1/\eta)\) on a compact angle interval, the derivative bounds give
\[
\sum_{i<L}\|\delta m_i\|\le C\|\delta m_0\|+CL\eta^2\sup_{i\le L}|\delta y_i|,
\quad
\sup_{i\le L}|\delta y_i-\delta y_0|
 \le C\eta\sum_{i<L}\|\delta m_i\|+CL\eta^3\sup_{i\le L}|\delta y_i|.
\]
Absorbing \(O(L\eta^3)=O(\eta^2)\) gives the correction \(O(\eta\|\delta m_0\|+\eta^2|\delta y_0|)\). Apply this with differences taken at the block exit. Both word trajectories stay in the common compact interval by the increment bound over a bounded scaled horizon.

## Uniform native witness

Use the exact nine-address tail
\[
(60,12,10,8,11,19,16,55,19).
\]
It preserves \(B\) from the identity prefix, contributes one center and gives rows \(000101021\). Its last seven rows are \(0101021\). All blocks before it have identity product. The exact check also closes the prefix-product graph up to overall sign. It finds 288 products and realizes both pulled-back reader signs for all twelve seven-row and all 36 eight-row patterns as suffixes. At exact depth seven only two patterns occur per sign, and at exact depth eight only nine occur per sign. [Exact checker](check_exact.py)

Write \(d=\log(a^2/c)\), \(H=\log(4/3)/\ell=Q+\theta\) with \(Q=\lfloor H\rfloor\), and \(T=2\log(4/3)\). Choose \(k=Q-4\) and one of the consecutive integers bracketing \(X=(4+\theta)\ell/d\) so that \(n=k+3m\) is odd, where \(m\) is the chosen center count. Use \(\lfloor X\rfloor\) and \(\lfloor X\rfloor+1\) also at integer \(X\). Then \(|m-X|\le1\),
\[
B_{n,m}=d(m-X),\qquad
8|B_{n,m}|/\eta^2\le2+O(\eta),\qquad
\eta(n-m)=T+4(4+\theta)+O(\eta).
\]

An odd cluster of size \(j\) is \((11)A^{(j-1)/2}(16)\), with rows \(2^j0\). Each inserted \(A\) starts and ends at \(G_{11}\) and \(G_0\) permutes the laboratory lines inside the pair. If \(m-7\) is odd use that single cluster. Otherwise use clusters of sizes \(1,m-8\). Let \(p_{\mathrm{cl}}\) be their count. Use three gadgets between four copies of \(A\), with joined gadget \((8,0,1,58)\) producing \(2200\) and split gadget \((11,16,11,16)\) producing \(2020\). The strip supplies six centers and fourteen sides. Append \(A^{h-j}F^j\), then \(N=\lfloor5/(8\eta)\rfloor\) middle blocks initially \(V\), then \(K=\lfloor2/(136\eta)\rfloor\) fine blocks initially \(V'\), then the nine-address tail. The remaining side count for pairs is even because the preceding blocks have even length and \(n\) and the tail have odd length. With \(s=n-m\), the exact allocation is \(2h=s-22-p_{\mathrm{cl}}-8N-136K\), so \(2h\eta=T+9+4\theta+O(\eta)\). This is positive for sufficiently small \(\eta\), uniformly in \(\theta\).

Let \(g\) count joined gadgets. With both reserves in their initial states the adjacent correlation is \(J=2h-4j+g+7+8K\). The clusters contribute zero. Counting incoming edges, the strip contributes \(8+g\), the tail contributes \(-1\), and each medium and fine block contributes zero and eight respectively. The \(h\) free pairs contribute \(2h-4j\). Each gadget joining increases the correlation by one, and each pair switch decreases it by four. Thus in increasing order of \(4j+3-g\), \(y\) decreases by \(\eta^3/8+O(\eta^4)\). Indeed the R581 formula \(y=B_{n,m}+\eta^3J/8+\eta^4 C+O(\eta^4)\) holds uniformly on the bounded horizon and each adjacent coarse choice changes \(C\) by \(O(1)\). The weighted sum \(C\) is the bounded-horizon phase sum in the seventh-order derivation. Each term depends on recent row signs and on the nominal angle, which adds \(\ell\) for a side and \(\log c\) for a center. A changed gadget affects the nominal angles only inside itself because both forms have the same counts. A changed side pair has the same nominal angle at every position. A rollover changes at most three gadgets and one pair, so only a bounded number of terms change. The endpoints bracket \(y_*=(3/16+15\eta/64)\eta^3\), since \(2h\eta\ge 9+T+O(\eta)\), \(8K\eta\le2/17\) and \(8|B_{n,m}|/\eta^2\le2+O(\eta)\). Choose the first coarse angle at or below \(y_*\).

Now switch medium blocks successively. Their actual terminal steps are \(\eta^4/4+O(\eta^5)\), with total span \((5/32)\eta^3+O(\eta^4)\), which exceeds the coarse mesh. Choose the last medium angle at or below \(y_*\) before crossing. Exact equality at any tuning stage gives the target phase directly. The remaining shortfall is at most \(\eta^4/4+O(\eta^5)\).

At the fine block inlets the nominal angle lies between \(-1+O(\eta)\) and \(O(\eta)\), since the fine reserve is all sides, its scaled length is at most two, and only the fixed tail follows it before the nominal terminal angle \(B_{n,m}=O(\eta^2)\). The R581 uniform angle correction along prefixes is \(O(\eta^2)\). It follows that \(w(1-w)>1/12\) at all these inlets for small \(\eta\), since on \([-1,0]\) the minimum is greater than \(9/100\) by \(e<3\). Successive fine steps are positive of order \(\eta^5\) with limiting span in units of \(\eta^4\) at least \(2\cdot256/(136\cdot12)=16/51>1/4\). Switching them to the first crossing gives \(y=y_*+O(\eta^5)\). The construction chooses the brackets using actual phases. The twelve finite samples check the brackets at their recorded inputs. [Sample replay](replay_samples.py)

The finished word has positive reader and suffix \(0101021\). The pulled-back reader is \(+B\), and its score is \(2(u+v)>0\) by the invariant. The shifted phase square is \(O(\eta^{10})\), so the local expansion with the seven-row comparison gives the asserted upper bound with error \(O(\eta^9)\). It serves both loss conventions.

For a budget \(P_7+\beta\eta^8\), every finite word fails for sufficiently small \(\eta>0\) when \(\beta<1436639/4194304\). The constructed word passes for sufficiently small \(\eta>0\) when \(\beta>1436639/4194304\). The exact budget with that eighth-order coefficient, shortest passing lengths, fixed-retention attainment and the global crossing remain open here.
