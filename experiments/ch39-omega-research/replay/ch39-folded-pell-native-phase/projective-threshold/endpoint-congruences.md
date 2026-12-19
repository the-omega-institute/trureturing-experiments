# Endpoint congruences for exact finite Pell Bell hits

Use the fixed Pell seed, the 64 addressed laboratory gates, the laboratory pinch, one retention \(c\) for the whole chronological word, and the fixed reader \(B\) from [the projective recurrence](README.md). Let \(g\) be a nonempty word of \(n\) gates. Write \(G_{\sigma,g}=5N_g-14\sigma T_g\) for \(\sigma=\pm1\), where \(N_g(c)=\operatorname{tr}(X_n B)\) and \(T_g(c)=\operatorname{tr}X_n\) are integer polynomials. At full retention put \(v_n=U_n(2,1,1,-2)^\mathsf T\), where \(U_j=G_{g_j}\cdots G_{g_1}\) is the product of the actual beat matrices through beat \(j\). The score is \(S(c)=N_g(c)/T_g(c)\).

If a retention \(c\in[0,1)\) attains \(\sigma S(c)=14/5\), the projective polynomial gives algebraicity and the primitive integer minimal polynomial \(M\) divides \(G_{\sigma,g}\) over the integers by Gauss's lemma. Put \(L_g=v_n^\mathsf TBv_n\). The 144 integer vectors in the full-retention orbit have squared norm ten, and
\[
L_g\in\{-28,-18,-16,-14,-4,-2,0,2,4,14,16,18,28\}.
\]
At full retention the doubled-gate recurrence gives \(X_n(1)=K_n v_nv_n^\mathsf T\), where \(K_n=160^{2^n-1}\). This follows from \(K_0=1\), \(K_j=160K_{j-1}^2\) since conjugation multiplies the rank-one numerator by \(4\) and squaring \(v_jv_j^\mathsf T\) gives \(10v_jv_j^\mathsf T\). Consequently
\[
G_{\sigma,g}(1)=5K_n(L_g-28\sigma).
\]
If \(L_g\ne28\sigma\), the part of \(|M(1)|\) coprime to 10 divides an element of
\[
\{56,46,44,42,32,30,28,26,24,14,12,10\}.
\]
This follows by evaluating the integer divisibility at 1 and removing the factors supported at 2 and 5. It forces \(L_g=28\sigma\) whenever \(M(1)\) has a prime factor outside \(\{2,3,5,7,11,13,23\}\). For rational \(c=a/b\) in lowest terms with \(b>0\), use \(M(1)=b-a\).

## Multiplicity at the matching endpoint

Assume now \(L_g=28\sigma\), and let \(m\) count row 2 in the chronological pullback frame itinerary. At beat \(j\), the signed row pattern of \(U_j\) gives the pullback diagonal in the comoving frame. The exact replay closes the group of 576 products and finds 16 matching terminal products, four for each combination of sign and side row. It verifies \(U_n^\mathsf T B U_n=\sigma B\) for each match. A matching endpoint therefore ends in row 0 or 1. The signed score contact at \(c=1\) has multiplicity exactly one if \(n\ne3m\) and exactly two if \(n=3m\). Its first coefficients are
\[
\sigma S(1-\eta)-14/5=
\begin{cases}
\displaystyle\frac{12}{125}(n-3m)\eta+O_g(\eta^2),&n\ne3m,\\
\displaystyle\frac{300m-3871}{6250}\eta^2+O_g(\eta^3),
 &n=3m.
\end{cases}
\]
The second-order numerator is nonzero for integer \(m\). Constants in the remainder may depend on the fixed word.

At \(c=1\) the comoving state is always the pure seed with \(p=1,q=0,u=4/5,v=3/5,t=0\). Write \(R=v/u\), \(r=\sqrt{u^2+v^2}\). Then \(\sigma S=r f(R)\) with \(f(R)=2(1+R)/\sqrt{1+R^2}\). The minor-mass induction gives \(t=O(\eta^2)\), \(r=1+O(\eta^2)\). Since every prefix has \(v=3/5\) at \(\eta=0\), the denominators in the side-row ratio corrections stay bounded away from zero. The exact side gains are \(\frac{2-\eta}{2(1-\eta)}(1\pm \frac{\eta t}{(2-\eta)v})\) and the central gain is \(1-\eta\). [Block maps and minor-mass induction](../phase-envelope/phase-proof.md)

Each side-row log correction is \(O_g(\eta^3)\), so
\[
\log(R/(3/4))=(n-m)\log\frac{2-\eta}{2(1-\eta)}+m\log(1-\eta)+O_g(\eta^3).
\]
The linear term is \((n-3m)\eta/2\). When it vanishes the quadratic term is \(m\eta^2/4\), since \(2\log((2-\eta)/(2(1-\eta)))+\log(1-\eta)=\eta^2/4+O(\eta^3)\). At \(R=3/4\), \(f=14/5\) and \(R f'=24/125\).

To compute the radial term, let \(\tilde b\) denote the smaller plus-block eigenvalue of the last mixed matrix, and \(\tilde h_\pm\) its two minus-block eigenvalues. The input has all minor eigenvalues \(O(\eta^2)\) and a plus dominant projector \(O_g(\eta)\) from the pure seed. Compressing the mixed matrix to the opposite plus ray to first order gives \(\tilde b=\eta b_0+O_g(\eta^2)\). In the instantaneous input eigenbasis the off-diagonal in the mixed plus block is \(O(\eta)\) and the diagonal gap is bounded away from zero, so the smaller eigenvalue differs from its smaller diagonal entry by \(O(\eta^2)\). Likewise the minus block has \(\tilde h_\pm=\eta h_\pm+O_g(\eta^2)\).

For a side row the diagonal image of the seed has \(p=q=1/2,u=0,v=3/10,t=\pm3/10\). The opposite plus ray has \(Z\)-expectation \(-3/5\), so \(b_0=1/4-(3/20)(3/5)=4/25\). The two minus eigenvalues are \(h_\pm=2/5,1/10\) in either order. Squaring and normalizing multiplies the squared eigenvalues by \(1+O_g(\eta)\). Since \(r=1-q-2b\) with \(b\) the smaller plus eigenvalue of the output, the radial deficit has coefficient \(h_+^2+h_-^2+2b_0^2=553/2500\). In the balanced case the full quadratic coefficient is \((24/125)(m/4)-(14/5)(553/2500)=(300m-3871)/6250\).

As \(G_{\sigma,g}=5\sigma T_g(\sigma S-14/5)\) and \(T_g(1)=10K_n>0\), the leading score coefficients give the order of vanishing of \(G_{\sigma,g}\) at 1. The primitive polynomial \(M\) is coprime to \(1-c\), so it divides the quotient over \(\mathbb Z[c]\) after removing the matching endpoint factors. Evaluating the quotient at 1 gives the following restrictions.

- If \(n\ne3m\), the quotient value is \(\sigma(24K_n/5)(n-3m)\). The integer prefactor has prime factors only at 2, 3 and 5. The part of \(|M(1)|\) coprime to 30 therefore divides \(|n-3m|\).
- If \(n=3m\), then \(n\ge3\) and the quotient value is \(\sigma(K_n/125)(300m-3871)\). The integer prefactor has prime factors only at 2 and 5. The part of \(|M(1)|\) coprime to 10 therefore divides \(|300m-3871|\).

The congruences apply to any nonempty finite equality witness at the full accepted fixed-retention depth-tail crossing under its own hypotheses. The crossing retention's arithmetic and finite attainment remain open.

## Exact replay

Run `python3 -IBS replay.py` from this directory. It reconstructs all addressed gates, checks their order against the [phase model](../phase-envelope/model.json), and classifies every full-retention product. Through depth six the replay visits 5,567 distinct contexts, including the empty context. Of the matching nonempty contexts, 140 have \(n\ne3m\) and 16 have \(n=3m\). It replays all 40 original representative words by keeping the integer projective matrix through degree two in \(\eta\) and dividing its signed reader trace by its state trace as a series. These checks recover the original Taylor receipt byte for byte. The argument above proves the coefficient formula for all nonempty finite words with a matching endpoint. [Replay](replay.py) · [Original receipt and digest](evidence.json)
