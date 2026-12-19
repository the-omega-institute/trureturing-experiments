# Closed low-spread exclusion at 14.31

Let \(\tau\) be the top-five eigenvalue sum of a Hermitian PSD Gram on \(\mathbb C^5\otimes\mathbb C^5\) under unit complex product cap. If \(\tau\ge1431/100\), the fixed least-spread pencil of its cap-preserving top-five truncation cannot have \(y\in[0,6183/25000]\). Here \(a=3-\tau/5\), \(A=69/500\) and \(y=\sqrt{4h_i/5}\), where \(h_i\) is the squared centered Frobenius norm of the chosen coefficient marginal. The physical bound is \(0\le y\le4a\le69/125\). The portion \((6183/25000,69/125]\) remains open in this replay.

## Marked costs and closed panels

Keep the R354 reduction, Chern crossing, two closed branches \(R\ge u\) and \(R\le u\), first-order fourth-minor charge, packing secants, quadratic cofactor floor and phase checker. Every panel retunes its rational mark \(u\) in the same fixed pencil. Use \(s=1-A-y\), \(R=s-u+z\), \(W=R-f\), \(\delta=2-r_1-r_2\), and \(B(y)=25((4A)^2-y^2)/24\). The definitions of \(z,f,r_1,r_2\) follow R354. In particular \(z\) is measured from \(3-A-y\) while the true slack \(t=z-(A-a)\) belongs to \([0,z]\). [R354 proof](https://github.com/the-omega-institute/trureturing-experiments/blob/db7e859079aba8953124ce9240ae2872012d6740/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/full-spread-1432/proof.md)

At \(u=99/250\), the Chern count reserves are positive and the four-square cube inequality gives \(F_0\ge2u(1-A-u-y)\). The quadratic difference \(2u(1-A-u-y)-B(y)\) is decreasing on \([0,7/100]\) and its right-end value is \(8017/6000000\).

On every remaining panel the reciprocal guard uses \(0<v<1/4\) and \(6v^2>B(y_l)\), then sets \(k=1/[9(3+2v)]\). The reciprocal lemma holds on this range by the fixed-sum minimization over reciprocals with \(j\) unit entries and the other entries equal. The checker evaluates all six cases. Both branches of each closed split are tested. A branch can be empty after intersecting its physical bounds with the necessary marked slack bound. A cofactor comparison retains its degree-two contribution only if the combined degree-one and degree-two losses in the side-spread increment \(\Delta=h_j+h_k-2h_i\) fit inside \(5\Delta/6\). [Reciprocal lemma](https://github.com/the-omega-institute/trureturing-experiments/blob/de5fc50d7ab087623ff666fd3bf08df34169bcd7/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/two-principal-minors.md#L13)

## A local perpendicular spectral gap

In a coefficient basis beginning at the marked direction, let \(d_i\) be the diagonal entries of the centered coefficient marginal. Then \(\sum_i d_i=0\), \(\sum_i d_i^2\le5y^2/4\), and \(d_0=-y+t\). For any unit perpendicular direction choose it as the next basis vector. The four perpendicular diagonal entries have mean \((y-t)/4\) and centered sum of squares at most \((5/4)t(2y-t)\). A single deviation below this mean consumes at least \(4/3\) times its square, by Cauchy–Schwarz on the other three entries. Therefore its trace is at least
\[
3-A+(y-t)/4-\sqrt{15t(2y-t)/16}.
\]
For a cell restricted to \(z\le Z<y_l\), the replay bounds this below by \(T_*=3-A+(y_l-Z)/4-\sqrt{15Z(2y_h-Z)/16}\), with the square root rounded up. It checks \(T_*>11/4\) and \((2+k)b(T_*-2-b)>B(y_l)\) at \(b=1/4,1/2\). The marked spectral bound and concavity in \(b\) forbid every squared singular value in \([1/4,1/2]\) on the perpendicular space. Trace forces at least three high squares, and \(F\ge1/2>B(y_l)\) forbids four. Thus the inherited construction gives two orthogonal Chern witnesses at erased norm at least \(\min(u,R-f)\). The older R354 perpendicular guard also applies when its panel-wide conditions pass. The local estimate lets the proof use witnesses after clipping \(z\) by the marked and cofactor charges. [Witness construction and phase proof](https://github.com/the-omega-institute/trureturing-experiments/blob/412e115db437e68d3a684419f48dcdec7d1679e2/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/trial-14329.md)

## Positive finite latitude rules

Take the squared coordinates \(b_i\) of the perpendicular unit vector in a basis beginning with the two witnesses. The R354 finite rule weights the four axes by \(1/20\) each and the uniform square vector by \(4/5\). For the signed pair, use the following additional rule.

| \(b\) | Weight |
| --- | ---: |
| \((1,0,0,0)\), \((0,1,0,0)\) | \(1/20\) each |
| \((1/2,1/2,0,0)\) | \(1/15\) |
| \((1/5,1/5,3/10,3/10)\) | \(5/9\) |
| \((1/5,1/5,3/5,0)\), \((1/5,1/5,0,3/5)\) | \(5/36\) each |

Both rules give \(\mathbb E b_i=1/4\) and \(\mathbb E b_i b_j=(1+\mathbf1_{i=j})/20\). Give the coordinates independent uniform fifth-root phases. This enforces the full balanced moments and makes distinct holomorphic monomials through degree four orthogonal. The quartic latitude identity and the fourth-minor coefficients \(k\), \(5k\) and \(25k\) on degrees zero, one and two follow from those first two square moments. Within each degree the squared coefficient norm is computed with its Haar moments for degrees zero, one and two. The pure fourth-minor weights are \(625k\,\mathbb E b_i^4\). The first rule has \(\mathbb E b_i^4=17/320\) on each axis, giving \(c_4=(2125/64)k\). The signed-pair rule gives \(111/2000\) on each witness axis, hence \(c_2=(555/16)k\), and its other nonnegative terms can be dropped. Each comparison uses the budget from one rule. [R354 finite latitude identity](../west-proof.md#finite-moments-and-retained-monomials)

For the determinant floor, set \(\rho=\lfloor10000\min(u,W)\rfloor/10000\) at a point or round the lower cell endpoint, and set \(D=\lfloor100000(0.501+0.117\rho)\rho\rfloor/100000-0.00030\). With the R354 witness bounds the four-slice and signed-pair brackets are
\[
L_4=-4A+y-z+2D,\qquad
L_2=-2A+(y-z)/2+2D-\sqrt{5z(2y-z)/4}.
\]
Their credits are \(c_4(1-D)[L_4]_+\) and \(c_2(1-D)[L_2]_+\), respectively. The replay proves all signed affine sides positive before squaring. Its 21 closed panels above \(7/100\) have 764 terminal comparisons and 10 empty branches. The directed affine reserve is \(79225/10^{12}\) and the directed signed squared reserve is \(1054489/10^{12}\), both beyond the \(1/100000\) budget margin used to clip. The 93 phase floors cover 7,387 tiles with a directed upper bound \(-4727094/10^{12}\).

## Scalar obstacles at \(y=1/4\)

Set \(a=A\), \(\delta=\Delta=0\), and take the marked spectrum \((1,1,u,W,f)\) with \(W=R-f\). At a point use \(k=1/[9(3+2\sqrt{B(y)/6})]\), \(P=(2+k)u\), \(J=2+k(1+2u)\), and \(G=5ku\). Keep the full marked and first-order expression
\[
C=PR+JfW+G W\left(1+\frac{s-f}{2\max(u,R)}\right).
\]
Use the quadratic cofactor floor \(j_2=(\sqrt{S}-\sqrt{g f L(L+\mu)})_+^2\), where
\[
x=2-A-y-f,\quad S=uW(x^2+(x-1)^2)/20,\quad
g=\tfrac{3}{160}(2+u+W+\sqrt{2(u+W)}),\quad
\mu=3-A+y,\quad L=5-A+(2+\sqrt{3/2})y+2f.
\]
These are the pointwise versions of the R354 lower charge with the unreduced upper trace estimate. Both sample tuples meet the spectral box, count, perpendicular-gap and slack guards. Their determinant floors pass the phase replay. The following directed inequalities use \(E=C+25kj_2-B(y)\) because both witness brackets are negative.

| \((u,z,f)\) | Upper bound on \(L_2\) | \(L_4\) | Upper bound on \(j_2\) | Strict upper bound on \(E\) | Strict lower bound on \((B-C)/(25k)\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| \((61/200,21/500,3/1000)\) | \(-304502707/10^{12}\) | \(-431/25000\) | \(477289276/10^{12}\) | \(-3/2500\) | \(19/10000\) |
| \((77/250,1/4000,3/20)\) | \(-4161874609/10^{12}\) | \(-14279/100000\) | \(0\) | \(-39/50000\) | \(9/10000\) |

The tuples exhibit residual slack in the scalar necessary inequality. They describe crossing spectra in a relaxation of the Gram problem. Where the other comparison terms are held fixed, a cofactor-only exclusion would require \(J_2>(B-C)/(25k)\).

## Replay

Run from this directory with standard-library Python and compare the receipt bytes.

~~~sh
set -o pipefail
python3 -IBS verify.py | cmp - trial-1431-low.exact.json
~~~

The portable adapter pins the landed 14.32 solver and its two guarded inputs. The verifier also checks the original R354 receipt digest from the gzip copy, preserving the historical identity in the lower receipt. Its new arithmetic uses exact fractions and directed integer square roots. [Verifier](verify.py) · [Adaptation](adapt.py) · [Closed panel schedule](schedule.txt) · [Exact receipt](trial-1431-low.exact.json)
