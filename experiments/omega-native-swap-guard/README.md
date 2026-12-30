# Integer guards for the double exchange

Exchanging both endpoint labels and both midpoint labels on the fixed Hurwitz edge preserves pair deficits and signed four-point volumes. Its rational rotation has an integer guard of index thirteen. The original half-unit alphabet can match this rotation only on 45 rational planes, even when the word can be chosen separately for each input. On the four edge states themselves, a scalar-tag FRACTRAN program can execute the exchange in two ticks with three distinct input tags. It can execute it in one tick with four tags. Both bounds are sharp.

## The rotation and its integer domain

Use quaternion coordinates \((s,v)\), with scalar part \(s\) and \(v\in\mathbb R^3\). The [calibrated edge](https://github.com/the-omega-institute/trureturing-experiments/blob/556845a0639c7ad179c898df121a22841649d15e/experiments/omega-waist-triple-period/phase-blind-clock.md#fixed-edge-and-clock-model) has states

\[
E_0=(0,1,2,-3),\quad E_1=(0,-2,3,1),\quad
M_0=(2,1,3,0),\quad M_1=(-2,1,3,0).
\]

The two same-type deficits are \(13/14\) and \(4/7\); all four mixed deficits are \(1/2\). Consequently the Gram symmetries permute the endpoints and midpoints separately. Their differences are \((0,d)\) with \(d=(3,-1,-4)\), and \(4(1,0,0,0)\). Each difference is orthogonal to the other pair. The determinant of the four state rows in the displayed order is \(104\). The simultaneous exchange \(S\) is therefore the unique orthogonal map that swaps each pair. It reflects both orthogonal difference lines, so it preserves orientation. Writing \(u=3i-j-4k\), we obtain

\[
S(s,v)=(-s,v-d(d\cdot v)/13),\qquad S(x)=uxu/26.
\]

The \(j\)-coordinate of \(d\) is \(-1\), so an integer input has integral output exactly when \(d\cdot v\equiv0\pmod {13}\). The guard lattice has index thirteen, since this linear form is surjective modulo thirteen. Its domain is invariant since \(d\cdot v\) changes sign. Also \(S^2=I\). The matrix coefficient \(3/13\) from \(j\) to \(i\) excludes every common word of the half-unit alphabet, whose matrix entries are dyadic. The frozen RH input in the calibrated edge supplies its designated spectral comparison. The statements below use its four integer directions and the pinned native group.

## Exact native execution on the guard lattice

Write \(T\) for the 24 Hurwitz units and \(G\) for the 288 actions \(x\mapsto ax\bar b\), \(a,b\in T\), identified under the common sign change. Use the [pinned group and integer-guard criteria](https://github.com/the-omega-institute/trureturing-books/blob/1eaec702bd93f5fcbe0537356d9a1f7e1358a89a/books/omega-unification/en/appendix-a-native-integer-guard-orbits.md#g611-the-fixed-alphabet-and-the-exact-result-ou-integer-guard-main). At even norm every element of \(G\) has a legal native word. At odd norm the allowed subgroup consists of the equal-grade pairs, for which \(a,b\) lie in the same coset of \(Q_8\) in \(T\). The equal-grade matrices are proper signed permutations. All others have entries \(\pm1/2\).

For a nonzero input, \(ax\bar b=Sx\) is equivalent to \((-ua)x=x(ub)\). Hence the two factors \(-ua,ub\) must have the same real part. Conversely, for equal real parts their imaginary vectors \(\alpha,\beta\) have the same length and are nonzero, since a Hurwitz unit cannot be parallel to \(u\). Then \(\alpha x=x\beta\) has a nonzero rational solution \(x_0\) given by \(\alpha+\beta\) if that sum is nonzero. When \(\alpha=-\beta\), a nonzero rational imaginary vector perpendicular to \(\alpha\) works. The whole solution space is \(x_0\operatorname{span}_{\mathbb R}\{1,\beta\}\), because \(x_0^{-1}x\) must commute with \(\beta\). This gives a rational plane.

For doubled unit coordinates \(A=2a, B=2b\), real parts agree exactly when \(d\cdot\operatorname{Im}(A+B)=0\). In each of the three \(Q_8\) cosets the values of \(d\cdot\operatorname{Im}(A)\) are \(\{-8,-6,-2,0,0,2,6,8\}\) as a multiset. This follows by multiplying doubled \(Q_8\) by the doubled representatives \(1,(1+i+j+k)/2,((1+i+j+k)/2)^2\), dividing the product by two. Thus each ordered pair of cosets contributes \(6+2^2=10\) factor pairs before identifying the common sign. There are \(9\cdot10/2=45\) actions in total and \(3\cdot10/2=15\) equal-grade actions.

These planes are distinct. A common solution plane \(P\), using any nonzero \(x_0\in P\), determines \(\operatorname{span}(\beta)\) as the imaginary line of \(x_0^{-1}P\). The following primitive representatives, obtained from \(\operatorname{Im}(uB)\) up to scaling and sign, distinguish the twelve possible \(B\)'s up to sign.

| \(B\) | Line representative | \(B\) | Line representative |
|---|---|---|---|
| \((2,0,0,0)\) | \((-3,1,4)\) | \((1,-1,1,-1)\) | \((-4,-3,1)\) |
| \((0,2,0,0)\) | \((0,-4,1)\) | \((1,-1,1,1)\) | \((-3,0,1)\) |
| \((0,0,2,0)\) | \((-4,0,-3)\) | \((1,1,-1,-1)\) | \((0,-1,-3)\) |
| \((0,0,0,2)\) | \((-1,-3,0)\) | \((1,1,-1,1)\) | \((-1,-4,-3)\) |
| \((1,-1,-1,-1)\) | \((0,-3,4)\) | \((1,1,1,-1)\) | \((-4,1,0)\) |
| \((1,-1,-1,1)\) | \((-1,0,-4)\) | \((1,1,1,1)\) | \((-3,4,0)\) |

Choose the sign so that the two right factors on a putatively common plane coincide. At any nonzero \(x\in P\), the equation \((-ua)x=x(ub)\) then determines the left factor too. So on even-norm inputs the native-realizable set is exactly the integer points on this union of 45 planes, restricted to even norm. On odd-norm inputs it is the analogous union of the 15 equal-grade planes. The zero input is fixed by all actions. In either case equality with any positively rescaled output forces the same unit payload action, since \(S\) and the native actions preserve norm. The exact locus has \(O(R^2)\) integer points in a box of radius \(R\), since two free integer coordinates determine each plane point. The guard lattice has \(\Theta(R^4)\) points there, including after restriction to even norm. One concrete even-norm input in the guard lattice is \(x=(0,-5,3,2)\), with \(Sx=(0,1,1,-6)\). No signed coordinate permutation has these two absolute-coordinate multisets, and a half-entry matrix can only produce coordinates of magnitude at most \((5+3+2)/2=5\). This obstruction applies independently of how a path is selected for this input.

## The exact tag and time bounds on the edge

Consider a fixed ordered program with rules \(X\mapsto r\,gX\), \(r>0\) rational, where \(g\) is one of the 64 original bilateral letters or the identity. Fire the first rule with integer output. At the start, supply one positive integer tag \(m\) by setting the state to \(m x\) with \(x\) one of the four specified payloads. Count each rule application as one tick. Read the signed direction at a common tick number. The payload stays integral with squared norm fourteen between rescalings.

The reduced denominator of \(r\) must divide \(m\) for the guard to pass. Indeed each \(gx\) is integral by even norm and primitive by the squarefree norm \(14\), so a common denominator can only divide the scalar. Thus all inputs supplied the same initial tag have identical enabled rules and tag updates by induction. They undergo the same native word. Untagged integrality alone gives a single common word even if the input is allowed to continue for arbitrarily many ticks.

Every exact common action on a pair of the edge states must use the two midpoints. To verify this, consider an action that hits one endpoint target. For a half-entry matrix, vanishing of the scalar output forces its imaginary row signs to be \(\pm(1,1,1)\) on \(E_0\) and \(\pm(1,1,-1)\) on \(E_1\). In both cases the first two signs agree. The scalar output at either midpoint is then in \(\{\pm1,\pm3\}\), while a midpoint target has scalar \(\pm2\). If the matrix is a signed permutation, the integer endpoint match moves the third imaginary coordinate to a different slot, as seen from the rearrangement of absolute values \(1,2,3\). It moves the midpoint's only zero coordinate. Finally, an action taking \(E_0\) to \(E_1\) cannot also take \(E_1\) to \(E_0\). Its first imaginary output is either the negative of input coordinate \(j\), in the signed permutation case, or half the signed imaginary sum with signs \((+1,-1,+1)\), in the half-entry case. These alternatives give \(-3\) and \(-2\) at \(E_1\), while \(E_0\) has \(i\)-coordinate \(1\). So the two endpoints need distinct tags of their own. For the midpoint pair the common action is uniquely \(K=\operatorname{diag}(-1,1,1,-1)\). The difference \(M_0-M_1\) forces scalar coefficient \(-1\), which requires a signed permutation. The two distinct remaining nonzero magnitudes fix \(i,j\), and determinant one fixes the sign on \(k\). The two lifts of \(K(x)=kxk\) use pure axial factors. The half-unit alphabet uses factors with scalar part \(1/2\), so a single letter cannot perform \(K\). Consequently at least three input tags are necessary, and at one tick all four tags must be distinct.

For attainment write \([A;B]\) for \(x\mapsto A x\bar B/4\) with doubled unit factors. Let \(F=[a;a]\) with \(a=(1,1,-1,1)\). Its inverse is \([\bar a;\bar a]\). Let \(P=[(1,-1,-1,-1);(1,-1,-1,1)]\) and \(Q=[(1,1,-1,-1);(1,-1,1,1)]\). Composing in order \(QP\) and dividing the raw factor products by two gives the doubled factors \((-2k,2k)\) of \(K\). In the table, a transition \(m\to n\) with action \(g\) is the rule \(X\mapsto (n/m)gX\).

| Source tag | Destination tag | Three-tag program | Source tag | Destination tag | Four-tag program |
|---:|---:|---|---:|---:|---|
| 3 | 11 | \(F\) | 3 | 5 | \(F\) |
| 11 | 5 | \(I\) | 5 | 3 | \(F^{-1}\) |
| 5 | 13 | \(F^{-1}\) | 7 | 11 | \([(1,-1,1,-1);(1,1,-1,1)]\) |
| 13 | 3 | \(I\) | 11 | 7 | \([(1,1,-1,-1);(1,-1,1,1)]\) |
| 7 | 17 | \(P\) | | | |
| 17 | 7 | \(Q\) | | | |

Use initial tags \((3,5,7,7)\) for \((E_0,E_1,M_0,M_1)\) in the first program and \((3,5,7,11)\) in the second. The denominator of each rule is its distinct prime source tag, so exactly the intended rule passes at each stage. Direct multiplication gives \(F(E_0)=E_1\), \(F^{-1}(E_1)=E_0\). The listed single letters in the four-tag program send \(M_0\) to \(M_1\) and \(M_1\) to \(M_0\), respectively. The three-tag program performs \(S\) every two ticks and returns exactly to each original tagged input after four ticks. The four-tag program does so every tick with exact return after two. A rule applying \(S\) on its index-thirteen rational guard achieves the same signed exchange in one tick with a common untagged input.

## Reproduction

The exact integer [Rust replay](guard-replay.rs) checks the trace criterion and all 45 distinct plane descriptions against the group enumeration, the exact support of each action on the four swapped targets, the even-norm witness outside all 45 planes, and the literal integral execution and returns of both rule tables.

~~~sh
replay_dir=$(mktemp -d)
rustc --edition=2021 -O -C overflow-checks=yes -D warnings guard-replay.rs -o "$replay_dir/guard-replay"
"$replay_dir/guard-replay"
~~~
