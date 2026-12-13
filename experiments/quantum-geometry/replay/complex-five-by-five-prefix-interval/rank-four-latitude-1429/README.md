# A rank-four ceiling across the central latitude band

For the full norm-capped trial pencil of mass at least \(1429/100\), the fixed-coefficient rank-four ceiling at \(y=3/10\) is \(39386151/359663950\). The optimized scalar comparison gives, uniformly on the closed latitude band \([147/500,153/500]\),
\[
 e_4\le \frac{214078027991+14584609\sqrt{59047}}{1982957760000}
 < \frac{109746174301}{10^{12}} < \frac{11}{100}.
\]
The exact constant is attained in the scalar comparison at the lower endpoint. Its sharpness concerns the displayed scalar relaxation of the full-pencil equations.

## Full-pencil identities

Work with one complex-linear norm-capped \(P:\mathbb C^5\to M_5(\mathbb C)\) from the top-five truncation. Let \(\tau\) be its squared Frobenius mass, \(m=\tau/5\), \(m_0=1429/500\), and \(H_i,H_j,H_k\) be its three marginals. Put \(h_s=\|H_s-mI\|_F^2\), choose the coefficient slot \(i\) to minimize \(h_s\), and take \(y^2=4h_i/5\), \(\Delta=h_j+h_k-2h_i\ge0\). At a unit direction write \(x=(x_1,\ldots,x_5)\) for the ordered singular squares, \(T=\sum x_r\), \(F=2e_2-4T+6\), \(E=e_4\), and \(f=x_5\). Each \(x_r\) lies in \([0,1]\).

The complex sphere fourth moment gives
\[
 \mathbb E T^2=(\tau^2+\operatorname{tr}H_i^2)/30,\qquad
 \mathbb E \textstyle\sum_r x_r^2=(\operatorname{tr}H_j^2+\operatorname{tr}H_k^2)/30 .
\]
The first contraction pairs the coefficient marginal with itself. In the second, the two index pairings yield the traces of the squares of the two physical marginals. With \(a=3-m\), these identities give
\(\mathbb E\sum_r x_r(1-x_r)=a-a^2/3-y^2/12-\Delta/30\ge0\), hence \(0\le a\le71/500\). They also give
\[
25\mathbb E F = (50/3)a^2-(25/24)y^2-(5/6)\Delta
       \le B(y)-(5/6)\Delta,\qquad B(y)=\tfrac{25}{24}((71/125)^2-y^2).
\]
On the latitude about \(w\), average at \(\sqrt t\,w+e^{i\theta}\sqrt{1-t}\,v\) with \(v\) Haar in \(w^\perp\). The conditional \(F\)-average \(q_F(t)\) is quadratic because \(F\) homogenizes to bidegree \((2,2)\) and the phase pairing eliminates unbalanced terms. The moments \(1,1/5,1/15\) give \(25\mathbb EF=F(w)+24q_F(1/6)\). At the six cube vertices by weight, \(F\) takes \(6,2,0,0,2,6\) and \(F\ge 2E-4e_5\). Multiaffinity gives both \(F\ge0\) and this last inequality throughout the cube. In particular \(F(w)\le B(y)\).

For any \(\gamma\) for which \(F\ge\gamma E\) holds at every direction, expand the fourth minors at this latitude in a fixed orthonormal basis \((v_\alpha)\) of \(w^\perp\). Independent coordinate phases yield orthogonal monomials. At \(t=1/6\) the coefficient weights before multiplying by \(\gamma\) for degree zero, a single degree-one coordinate, and a single pure degree-four coordinate are \(1/54,5/216,125/378\). In dimension four the respective sphere moments are \(1,1/4,3!4!/7!\). Write \(k=\gamma/54,\ \beta=5\gamma/216,\ \eta=125\gamma/378\), and let \(\mathcal D\) be the summed squared Frobenius norm of the transverse derivative of \(\Lambda^4 P\). Keeping these terms gives
\[
 F(w)+kE(w)+\beta\mathcal D+\eta E(v)\le B(y)-(5/6)\Delta
\]
for any unit \(v\perp w\), by including \(v\) in the basis.

At rank four use matching singular frames with \(P(w)=\mathrm{diag}(\sqrt{x_1},\ldots,\sqrt{x_4},0)\) and set \(A_\alpha=P(v_\alpha)\), \(b_{rs}=\sum_\alpha|(A_\alpha)_{rs}|^2\), \(n_{r5}=b_{r5}+b_{5r}\), and \(G=\sum_\alpha|d(\det P)_w[v_\alpha]|^2\). Column multilinearity gives
\[
G=E b_{55},\qquad
\mathcal D=E\sum_\alpha\Big|\sum_{r\le4}(A_\alpha)_{rr}/\sqrt{x_r}\Big|^2
  +E\sum_{r\le4}n_{r5}/x_r+G\sum_{r\le4}1/x_r .
\]
The last two terms come from unequal omissions involving index 5 and matching omissions with index at most 4, respectively. The omitted pair \((5,5)\) gives the first term. The replay checks all 25 derivatives and the determinant derivative.

The two physical marginal diagonals in the fifth singular directions sum to \(\sum_{r\le4} n_{r5}+2b_{55}\). Each diagonal differs from \(m\) by at most \(\sqrt{4h_s/5}\), using the centered rank-one projector as a Frobenius test. Concavity of the square root then gives the lower bound \(2(m-y)-2\Delta/(5y)\) on the sum. Using \(n_{r5}\) with the common weight \(E/x_1\) leaves the determinant coefficient \(\sum_{r\le4}1/x_r-2/x_1\ge2/x_1\). Since \(E/x_1\le1\), \(0<\gamma\le2\) and \(y\ge147/500\) give \(2\beta(E/x_1)/(5y)<5/6\), so the marginal budget absorbs the loss. It follows that
\[
 F+kE+2\beta(m_0-y)E/x_1
       +\beta(\textstyle\sum_{r\le4}1/x_r-2/x_1)G+\eta E(v)\le B(y).
\]
At rank four \(F\ge2E\) and \(E/x_1\ge E\). Set \(h(y)=1/54+(5/108)(m_0-y)\). Thus \(E\le B(y)/(2+\gamma h(y))\). At \(y=3/10\), the minimum of \(F\) on the cube \([403/2000,1]^5\) exceeds \(B(y)\). This gives \(f<403/2000\), hence \(e_5/E\le f/(1+4f)\) when \(E>0\) and \(\gamma=1403/903\). These constants give the stated central fraction exactly.

## Optimizing the latitude bound

Put \(b=\sqrt{B(y)/6}\). The six values of \(F\) on \([b,1]^5\) by number of ones are \(20b^2-20b+6,\ 12b^2-8b+2,\ 6b^2,\ 2b^2+4b,\ 4b+2,\ 6\). Here \(19/100<b<21/100\). The minimum is the two-one packet, so \(f\le b\), with equality in the scalar packet \((1,1,b,b,b)\). The original \(403/2000\) cube cutoff fails at \(y=147/500\), where its minimum is below \(B(y)\). Using just \(f\le b\) and \(x_r\le1\) in the reciprocal estimate gives \(2-4b/(1+4b)\) and a ceiling using the individual square cap. The exact receipts include it. The sharp coefficient below also validates the original fixed \(1403/903\) throughout the band. With that coefficient held fixed, the rank-four ceiling is largest at \(y=147/500\) and equals \(159958323/1438936400\).

A sharp coefficient on the whole scalar sublevel set \(F\le B(y)\) follows by keeping the coupling among the five squares. For positive squares hold \(R=\sum_r1/x_r\) fixed and minimize \(F\) on the simplex of \(r_j=1/x_j\ge1\) of sum \(R\). Choose a minimizer with as few interior coordinates \(r_j>1\) as possible. If two interior coordinates are unequal, vary them with their sum fixed. The objective has the form
\[
 \text{constant}+
 \frac{2+(2\sum_{\text{other }j}x_j-4)(r_i+r_j)}{r_i r_j}.
\]
A positive numerator strictly favors equality of the two reciprocals. A negative numerator favors an endpoint, and a zero numerator permits an endpoint with fewer interior coordinates. Consequently the minimizer consists of \(j\) ones and \(5-j\) equal squares \((5-j)/(R-j)\). If \(5\le R<2+3/b\), the two-one packet has common square \(>b\) and \(F>B(y)\). The zero-one and one-one cases have \(F\ge1,2/3\), respectively. The three-one case has common square \(>2b/(3-b)\) and \(F\ge8b/(3-b)>B(y)\). Four and five ones give \(F\ge2\). Thus \(R\ge2+3/b\). From \(E=e_5 R\) and \(F\ge2E-4e_5\) we obtain
\[
 \gamma(y)=2-\frac{4b}{2b+3}.
\]
If any square vanishes, \(F\ge2E\) suffices. The two-one packet \((1,1,b,b,b)\) attains the positive-square coefficient and also obeys the coefficient trace window \(m_0-y\le T\le m_0+y\) at \(m=m_0\).

The resulting optimal rank-four scalar ceiling is \(C(y)=B(y)/(2+\gamma(y)h(y))\). The rank-four packet \((1,1,\sqrt{C(y)},\sqrt{C(y)},0)\) lies in the same trace window and attains the spectral comparison \(F+kE+2\beta(m_0-y)E/x_1\le B(y)\). This identifies the precise scalar inequalities where sharpness is attained. The slope and perpendicular charges are retained in the full identity above when they are available.

Since \(\gamma\) is increasing and \(0<\gamma<2\), the denominator \(D=2+\gamma h\) obeys \(D'\ge-5/54\). Then \(B'D-BD'\le2B'+(5/54)B<0\) throughout the closed band. The supremum is therefore \(C(147/500)\), with \(B=59047/240000\) and \(b=\sqrt{59047}/1200\) there. Squaring positive rational comparisons gives \(109746174300/10^{12}<C(147/500)<109746174301/10^{12}\).

## Determinant slope

At a rank-four direction \(w\), put \(E=e_4(P(w)^*P(w))>0\) and \(G=\|d(\det P)_w|_{w^\perp}\|_2^2\). The scalar coefficient \(v\mapsto P(v)_{55}\) has norm at most one by the original cap. Its squared transverse norm is \(G/E\), so \(G\le E\).

Write \(B=B(y)\), \(\gamma=\gamma(y)\), \(\beta=5\gamma/216\) and \(D=2+\gamma(1/54+(5/108)(1429/500-y))\). The rank-four inequality implies
\[
D E+2\beta G E^{-1/4}+\eta e_4(P(v)^*P(v))\le B
\]
for every unit \(v\perp w\), since \(\sum_{j=1}^4 1/x_j\ge4E^{-1/4}\) and \(1/x_1\le E^{-1/4}\). This sharpens the arithmetic lower charge on \(G\) without choosing a new base or changing its singular frames.

In the central band \(y\in[147/500,153/500]\), the fifth-square scalar parameter satisfies \(b(y)<21/100\). Thus \(\gamma(y)> 2-4(21/100)/(2(21/100)+3)=100/57\). These endpoints yield \(D>383/171\), \(2\beta>250/3078\) and \(B\le59047/240000\). If \(G\ge517/5000\), minimize the lower envelope
\[
\frac{383}{171}E+\frac{250}{3078}G E^{-1/4}\qquad (E\ge G).
\]
It increases in \(E\) on that range because its derivative is at least \(383/171-125/3078>0\). At \(E=G\) its value is at least \((383/171)(517/5000)+(250/3078)(517/5000)^{3/4}\), which is strictly greater than \(59047/240000\). The inequality gives \(G<517/5000\), including when only the derivative and scalar terms are retained. The perpendicular charge gives a separate improvement when a nonzero lower bound on the perpendicular fourth exterior power is available.

## Exact replay

Run with Python and SymPy 1.14.0 from this directory.

    python3 -IB replay.py

The script checks the 25 fourth-minor derivatives and the determinant derivative by column multilinearity. It also recomputes the Haar weights, cube comparisons, latitude maximum, directed rational enclosure and uniform determinant slope bound. [Central marginal exclusion](../marginal-cap-1429/wide-tail.md)

The replay checks the recomputed receipt against the digest of the independently verified values before printing its confirmation.
