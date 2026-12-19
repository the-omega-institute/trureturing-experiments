# Exact rational labels on the open planar Choi edge

One qubit travels through two stages. The stages retain the same label, sampled with fixed, strictly positive, input-independent probabilities \(p_j\) that sum to one. Both standalone averages equal the completely depolarizing channel \(\mathcal D\). Each branch \(A_j,B_j\) is an arbitrary qubit CPTP map. The matched average \(\sum_j p_j B_j\circ A_j\) is the full unital channel with Bloch block \(\operatorname{diag}(x,1-x,0)\), in fixed Pauli coordinates, with \(x=r/q\in\mathbb Q\), \(0<r<q\), \(\gcd(r,q)=1\), and \(s=q-r\). Rational data mean rational probabilities and entrywise rational full Pauli-transfer matrices. The Choi field in fixed computational bases is \(\mathbb Q(i)\), by the Pauli expansion of the Choi matrix and trace extraction of its coefficients. Independent input and output Bloch rotations with rational entries preserve the criterion by undoing the rotations at the outer stages.

The minimum is three exactly when a primitive integral pair \((U,V)\) and an integer \(K\) satisfy
\[
K^2=(U^2+V^2)(A U^2+B V^2),\qquad
A=s^2(q^2-r^2),\quad B=r^2(q^2-s^2).
\]
Otherwise the minimum is four. The criterion includes \(V=0\) and \(U=0\), respectively equivalent to \(1-x^2\) and \(1-(1-x)^2\) being rational squares.

## Canonical trine reduction and exact reconstruction

The isotropic edge proof gives the common unit midpoint \(b\) and branch blocks \(b a_j^{\mathsf T}\), \(a_j b^{\mathsf T}\) at the isotropic edge, after undoing the output rotation. The same argument applies to the open edge. [Isotropic edge and common-axis proof](ch39-rational-planar-labels.md) The normalized target Choi spectrum is \((1/2,x/2,(1-x)/2,0)\) in \(I,X,Y,Z\) Bell order. The reduction uses rank three, largest eigenvalue \(1/2\), and saturated planar trace one. It yields planar unit \(a_j\), \(\sum p_j a_j=0\), and \(\sum p_j a_j a_j^{\mathsf T}=D=\operatorname{diag}(x,1-x)\) on the plane. Positive weights and rank two force three distinct axes. Duplicating a label in a putative smaller realization would contradict distinctness. The four-label upper bound uses the same measure-and-prepare recipe with midpoint \(e_z\), the signed \(X,Y\) axes, and weights \(x/2,x/2,(1-x)/2,(1-x)/2\).

If either stage has rational transfers, a nonzero coordinate \(b_k\) supplies rational planar rows or columns \(v_j=b_k a_j\) with a common squared length \(d>0\), zero mean, and covariance \(dD\). The transpose relation gives rationality of the other stage. The weights are the unique barycentric coordinates of zero in the rational triangle and hence rational even when initially allowed to be real. Distinguished vertex \(w=v_0\) has opposite line \(n^{\mathsf T}v=-d\), with \(n=D^{-1}w\). Indeed, if the line is \(h^{\mathsf T}v=c\), averaging its defining affine functional and the product of that functional with \(v\) gives \(p_0(h^{\mathsf T}w-c)=-c\) and \(dDh=-cw\). For \(J(n_1,n_2)=(-n_2,n_1)\) the other vertices are
\[
v_\pm=\frac{-dn\pm L Jn}{n^{\mathsf T}n},\qquad
L^2=d(n^{\mathsf T}n-d)>0.
\]
Rational vertices give rational \(L>0\). After scaling the rational triple so that \(w=(U,V)\) is primitive integral, \(L\) scales by the square of the scaling factor, and \(K=rsL\) has square equal to the integer quartic. A rational number with integral square is integral.

Conversely, use \(w=(U,V)\), \(d=w^{\mathsf T}w\), \(n=D^{-1}w\) and \(L=|K|/(rs)\) in the chord formula. The point \(-dw/(n^{\mathsf T}w)\) lies strictly inside the chord since \(n^{\mathsf T}w>d\). This places zero in the triangle's interior. In the order \(v_0=w,v_-,v_+\), take \(p_j=m_j/\sum m_i\) with \(m_j=\det(v_{j+1},v_{j+2})\) and cyclic indices. The covariance \(C=\sum p_jv_jv_j^{\mathsf T}\) has trace \(d\) and \(Cn=p_0w(n^{\mathsf T}w+d)=dw=dDn\). A symmetric traceless planar matrix with a nonzero null vector is zero, so \(C=dD\).

Append a zero third coordinate to every \(v_j\) and choose a rational scaled midpoint \(m\) of squared length \(d\), for instance \(m=(U,V,0)\). Divide the scaled axes and midpoint by \(\sqrt d\) to obtain unit Bloch vectors. Measurement along the input unit axis followed by preparation of the matching-sign state along the output unit axis gives a CPTP unital channel. Its Bloch block is \(m v_j^{\mathsf T}/d\) at stage one and its transpose at stage two, with a \(1\) in the identity slot and zero translations in both full transfer matrices. The irrational scale cancels even for \(d=1105\) at \(x=24/65\). The weighted first and second moments give the two resets and the matched transfer.

## Infinite family excluding both coordinate axes

On \(E:Y^2=X^3+14400\), take \(P=(-24,-24)\), \(Q=3P\), and iterate \(P+kQ\) for \(k\ge0\). At each point use
\[
x=\frac{6(Y-3X+150)}{X^2+900},\qquad z=3-3x-\frac{X}{6}x^2 .
\]
Keep distinct \(x\in(1/2,1)\). With \(w=(3,4)\), the chord identity reduces to \(z^2=9-18x+50x^3-25x^4\), and \(K=5q^2|z|\). To verify the map, write \(T=-X/6\). Substitution of \(z=3-3x+Tx^2\) into the quartic gives \(x^2[(T^2+25)x^2-(6T+50)x+9+6T]=0\). The bracket vanishes because
\[
((T^2+25)x-3T-25)^2=400-6T^3
\]
is precisely the curve equation after multiplying by \(36\). At \(P\), \(x=33/41\), \(z=5340/1681\), and \((U,V,K)=(3,4,26700)\). The replay uses scaled midpoint \((0,0,5)\) for this family.

Write \(Q=(A_0,B_0)=(-69764/3249,-12422816/185193)\). Its \(19\)-adic coordinate valuations are \((-2,-3)\). For \(t=-A_0/B_0\), use \(O(t^j)\) for a rational divisible by \(t^j\) over the localization \(\mathbb Z_{(19)}\). The curve equation gives \(A_0=t^{-2}+O(t^4)\). The chord slope from a point \((u,v)\) integral at \(19\) to \(Q\) is \((-t^{-1}-v/A_0)/(1-u/A_0)=-t^{-1}-ut-vt^2+O(t^3)\). Thus the new coordinates are \(u'=u+2vt+O(t^2)\) and \(v'=\lambda(u-u')-v=v+O(t)\). The progression stays finite and reduces to \((14,14)\) modulo \(19\). The denominator of the map is a unit there, so \(x\equiv11\), and \((1-x^2,1-(1-x)^2)\equiv(13,15)\), both nonsquares. This excludes any coordinate-axis vertex by applying the chord criterion with that vertex distinguished. Two equal weights would make the midpoint of their chord parallel to the remaining vertex. The chord normal would then be parallel to both \(w\) and \(D^{-1}w\) for that vertex, forcing a coordinate axis since \(D\) is anisotropic. The three weights are therefore distinct. Either individual coordinate sign flip preserves the moments and gives a distinct realization up to relabeling, with the midpoint still fixed.

For infinitude, the \(2\)-adic valuations of \(Q\) are \((2,5)\), so doubling has slope of valuation \(-2\) and \(X(2Q)\) has valuation \(-4\). For a point with \(v_2(X)<0\), the curve equation forces \((v_2(X),v_2(Y))=(-2h,-3h)\) with \(h>0\). The doubling slope has valuation \(-h-1\). Its square dominates \(2X\), giving new first-coordinate valuation \(-2(h+1)\). Iterated doubles are distinct, so \(Q\) has infinite order. The nonsingular projective real curve is a compact topological group. Differences of pairs from a convergent subsequence of \(kQ\), with positive index differences tending to infinity, converge to the identity. Infinitely many distinct \(P+kQ\) therefore approach \(P\), where \(x=33/41\) is strictly in the acceptance interval. For any \(x\ne0\) there are at most two preimages, since \(z\) has at most two values and \(T=(z-3+3x)/x^2\) then determines \(X,Y\). Hence the enumeration yields arbitrarily many distinct accepted targets.

## Denominator-13 controls

For a primitive \((U,V)\) put \(T_0=U^2+V^2\) and \(C_0=AU^2+BV^2\). Since \(\gcd(T_0,V)=1\), \(\gcd(T_0,C_0)=\gcd(T_0,A-B)\). A rational solution can be scaled to a primitive integral pair, so the two positive factors must share squarefree part \(d\mid A-B\). The replay exhausts primitive residues for \(T_0=d L_0^2\) and \(C_0=d M_0^2\) simultaneously.

| \(x\) | \(A-B\) | \(d\) and the excluding modulus |
|---|---|---|
| \(4/13\) | \(5\cdot13^3\) | \(1,13\) modulo \(25\). \(5,65\) modulo \(3\). |
| \(6/13\) | \(13^3\) | \(1\) modulo \(25\). \(13\) modulo \(7\). |

Each quartic has a real point on \(V=0\). At \(2\), the pairs \((1,0)\) and \((1,2)\), respectively, give odd values \(T_0C_0\equiv1\bmod8\), hence square in \(\mathbb Q_2\). For \(p\equiv1\bmod4\), take \(T_0=0\) using a \(p\)-adic square root of \(-1\). For \(p\equiv3\bmod4\), \(p\nmid A-B\). On primitive pairs modulo \(p\), \(U^2/T_0\) assumes \((p+3)/2\) distinct values, namely \(1/(1+t^2)\) and zero. Thus \(C_0/T_0=B+(A-B)U^2/T_0\) assumes \((p+3)/2\) values and meets the \((p-1)/2\) nonzero squares. The square root lifts by its unit derivative, giving \(K\). The two rational minima are four, as are the coordinate swaps \(9/13,7/13\).

## Exact replay

Run from the repository root.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-rational-planar-edge.py
    python3 -IBS experiments/ch39-omega-research/replay/ch39-rational-planar-edge.py --witness 24/65 33 4 2721615

The script reconstructs the full Pauli-transfer matrices, checks each branch pair and the two resets, and verifies the matched moments with exact fractions. The default replay includes the rational family witnesses, both axis directions, the nonsquare scale \(1105\), and the two denominator-13 obstructions.
