# Closed central region at trial 14.332

At trial \(3583/250\) and marked square \(s=5427/20000\), the guarded
crossing condition in the least-spread complex contraction pencil requires
\(\mathcal E\le 0\). The directed bounds below exclude that crossing on the
listed union. The setup uses a raw Hermitian positive semidefinite Gram on
\(\mathbb C^5\otimes\mathbb C^5\) with unit complex product cap and the
cap-preserving rank-five truncation. The global trial remains open.
[Crossing reduction](../residual-gram-crossing-14334.md) ·
[Signed latitude floor](../14332-mixed-core/signed-floor.md)

All intervals are closed. Each row covers \(0\le L\le47/4000\), where
\(L=\delta+z/2+4\Delta/5\) with the inherited nonnegative slack constraints.
It covers every pair \(a_U,a_V\in[0,\kappa]\), where
\(\kappa=1-q/(1-f)\).

| Component | \(y\) | \(f\) | \(q\) | Lower bound on \(10^{12}\mathcal E\) |
| --- | --- | --- | --- | ---: |
| Lower-\(y\) slab \(A\) | \([67/200,339999/10^6]\) | \([27/5000,11/2000]\) | \([11/25,490001/10^6]\) | 266,999 |
| Broad extension \(B\) | \([339999/10^6,273/800]\) | \([0,11/2000]\) | \([489999/10^6,490001/10^6]\) | 126,341 |
| Corner \(C\) | \([339999/10^6,273/800]\) | \([27/5000,11/2000]\) | \([11/25,489999/10^6]\) | 337,863 |

The high-\(f\) box \(H=[67/200,273/800]\times[27/5000,11/2000]\times
[11/25,490001/10^6]\times[0,47/4000]\) is covered by \(A\), \(C\), and
the part of \(B\) on the high-\(f\) band. The latter has a directed
floor of \(3666177/10^{12}\), giving a uniform floor of \(266999/10^{12}\)
on \(H\). The full union \(A\cup B\cup C=H\cup B\) has a uniform
floor of \(126341/10^{12}\).

## The three contributions

Write \(P(w_0)=D\oplus k\) with \(k=\sqrt f\) and \(p=(\det D)^2\).
Let \(e\) be the perpendicular bottom-axis direction and let \(K\) be its
orthogonal three-plane in \(w_0^\perp\). The signed floor covers the scalar
terms, the five principal first-order entries, the eight first-order bottom
row and column entries, and the two pure quadratic terms. Its inherited
trace and spectral guards are checked on the enlarged range
\(0\le f\le11/2000\). The minimum signed trace parameter is
\(29649/2000000\) across the three components.
[Signed floor and scope](../14332-mixed-core/signed-floor.md)

For the mixed quadratic coefficient write
\(Q_v=U_eV_v+U_vV_e-\sqrt q\,M_v\) for \(v\in K\).
The rank-two contraction bound and the two one-sided projections give the
lower signals used by the connected-core replay. A two-sided projection
away from \(P(e)b_0\) and \(P(e)^*b_0\), where \(b_0\) is the bottom
coordinate vector, kills both rank-one terms in
\(\sqrt q\,P(v)=(-Q_v)\oplus0+(U_v,0)^T(V_e,\sqrt q)+(U_e,\sqrt q)^T(V_v,0)\).
If \(m=3-a\), \(A_0=167/1250\),
\(d=z-(A_0-a)\), \(d_f=q/(1-f)-q\),
\(g_i=\kappa-a_i\), and \(\sigma=\sqrt{15(2yd-d^2)/16}\), averaging over a
basis of \(K\) gives the additional lower signal
\[
\frac{m+2-5y/4-3d/4-\sigma-2\Delta/(5y)-2d_f-a_U-a_V+2f+
  (r_{\min}-f)\sum_i g_i/(q+g_i)}{3}.
\]
The two Rayleigh quotients on the full coefficient basis sum to at most
\(2m+2y+2\Delta/(5y)\), by centered marginal Cauchy–Schwarz. Their losses
on the axis are at least \(2-2d_f-a_U-a_V\), and on \(w_0\) at least
\(2f+(r_{\min}-f)\sum_i g_i/(q+g_i)\). The interval bound uses
\(m-3d/4\ge3583/1250-3z_{\max}/4\) and the lower endpoint of each loss
ratio. The squared mixed signal uses the maximum \(C\) of zero and the
four lower signals. With one RMS remainder bound \(R^+\), the single mixed
credit is \((3/4)\rho p[\sqrt{qC}-\sqrt f\,R^+]_+^2\). The mixed coefficient
has Haar weight \(1/20\) and is orthogonal to the pure quadratic terms.
[One-sided projections and RMS debit](../14332-connected-core/README.md#components-of-the-floor) ·
[Polarized extraction](../14332-mixed-core/README.md#mixed-cofactor-inequality)

For the twelve retained off-diagonal first-order entries, the cofactor
coefficient at indices \(i\ne j\) is
\(-k\sqrt p\,(M_v)_{ij}/\sqrt{r_i r_j}\), with Haar weight \(1/4\).
The connected-core evaluator bounds the total and low-row and low-column
masses using separate marginal estimates. For the second estimate let
\(\eta=1/r_*^+-1\), where \(r_*^+\) bounds the larger low retained square.
The two centered copies of \((0,0,\eta,\eta,-1)\) have total squared norm
\((8+8\eta+12\eta^2)/5\). Applying Cauchy–Schwarz once against the two
centered marginals, whose total squared norm is \(5y^2/2+\Delta\), bounds
the debit on the weighted off-diagonal mass. The constant lower bound
before that debit is
\(2m_0-1-A_0+f+q+2\eta(2m_0-4)\) with \(m_0=3583/1250\).
The first term comes from subtracting the bottom channels and the retained
diagonal caps. The increment comes from the low row and low column masses
with the two reciprocal-weight increments. Multiplying the positive part
by \(\rho pf/4\) gives the joint estimate. The replay takes the larger of
the two bounds on these same twelve entries and adds it to the signed and
mixed terms.
[First-order coefficient and separate marginal bound](../14332-connected-core/README.md#first-order-retained-entries-at-lower-q)

## Closed splits and replay

The \(A,C\) face is at \(y=339999/10^6\) through \(q=489999/10^6\).
The \(A,B\) face is at the same \(y\) from \(q=489999/10^6\) to
\(490001/10^6\). The \(B,C\) face is at \(q=489999/10^6\) for the full
\(y\) interval of \(B\). Their triple intersection has both equalities.
Each face carries the high-\(f\) band, full slack interval, and both
deficit orders. Thus, within the inherited guarded domain, remove a
point precisely when it lies in \(H\) or \(B\) for the regional subtraction
proved here. All previously certified cuts continue to apply, including
the inherited strict central cutoff at \(f=11/2000\). Slack above
\(47/4000\) remains subject to the inherited guards.

Each outer axis is a chain of closed intervals. The three Cartesian grids
contain 70, 840, and 112 panels for \(A,B,C\), respectively. Every panel
bisects the normalized deficit square along alternating axes with both
children closed at the midpoint. Only rectangles strictly beyond the
ordered triangle can be pruned. Transposition supplies the other deficit
order and preserves the equality line, zero, and saturation. The square
root grid is \(10^{-14}\) and floor brackets are directed on the
\(10^{-12}\) grid.

Use Bash and Python 3.10 or later with assertions enabled. The verifier
checks the digests of the shared signed floor and cofactor routines. It
uses the eastern evaluator's mixed projection bound with the same
directed root wrappers as the signed and retained contributions.
The transcript records each component's weakest panel and the digest of
its complete panel list, including all deficit-tree digests. Run from
this directory.

~~~sh
set -o pipefail
python3 -IBS verify.py | cmp - exact.json
~~~

[Verifier](verify.py) · [Exact transcript](exact.json) ·
[Shared eastern cofactor evaluator](../14332-east/east_floor.py)

## Complete the Central to East seam at low $`f`$

At trial $`3583/250`$ and marked square $`5427/20000`$, the raw
Hermitian PSD Gram reduction excludes the guarded marked crossing on the
closed cut

$$
(y,f,q,L)\in[67/200,339999/10^6]\times[0,27/5000]
\times[489999/10^6,490001/10^6]\times[0,47/4000].
$$

Here $`L=\delta+z/2+4\Delta/5`$ under the inherited nonnegative slack
constraints. The Central evaluator certifies
$`\mathcal E\ge15718/10^{12}`$ on 810 closed panels and 6,072 positive
ordered-deficit leaves. Transposition covers both deficit orders, including
equality, zero, and saturation. [Floor derivation](#the-three-contributions)

The cut meets the high-$`f`$ box at $`f=27/5000`$ and the broad Central
box at $`y=339999/10^6`$. The broad box meets the
[East strip](../14332-central-east-strip/README.md) at $`y=273/800`$.
Together they cover the closed corridor from $`y=67/200`$ to $`89/250`$
with $`f\in[0,11/2000]`$ and the same $`q,L`$ intervals. The corridor
has the same directed floor. The replay checks all 729 endpoint and
interval strata. The new band fills both coarse open cells left by the
earlier boxes. The global trial remains open.

```sh
set -o pipefail
python3 -IBS verify_central_east_lower_f.py | cmp - central-east-lower-f.exact.json
```

[Verifier](verify_central_east_lower_f.py) ·
[Exact transcript](central-east-lower-f.exact.json)

## Lower \(q\) across the full slack range

The same high-\(f\) footprint extends to the closed cell
\[
 (y,f,q,L)\in[67/200,273/800]\times[27/5000,11/2000]
 \times[2/5,11/25]\times[0,47/4000].
\]
The cell meets the original high-\(f\) region at \(q=11/25\) for the entire slack range. At trial \(3583/250\) and marked square \(5427/20000\), the signed trace \(t\) is at least \(1593/40000\) on the cell. The same signed floor and mixed and retained credits therefore apply throughout.

The verifier checks that 48 closed panels cover all 3,645 coordinate strata induced by their endpoints. The ordered deficit trees have 4,101 positive leaves, and exchanging the two marginals covers the other order. The directed floor on the whole cell is \(E\ge104411/10^{12}>0\). The subcell \(L\ge3/500\) needs one deficit leaf and gives the stronger lower bound \(223362402/10^{12}\).

Run from this directory with assertions enabled.

~~~sh
set -o pipefail
python3 -IBS verify_lower_q.py | cmp - lower-q.exact.json
~~~

[Verifier](verify_lower_q.py) · [Exact transcript](lower-q.exact.json)

## Below \(q=2/5\)

On the same \(y\) and \(f\) footprint, \(E\ge28839/10^{12}\) on the
following closed union at the same trial and marked square.

| \(q\) | \(L\) |
| --- | --- |
| \([3/8,2/5]\) | \([0,47/4000]\) |
| \([7/20,2/5]\) | \([1/1000,47/4000]\) |

The full face \(q=2/5\) joins the accepted lower-\(q\) cell above.
Within the high-\(f\) footprint and \(7/20\le q\le2/5\), the remaining
region has \(q\in[7/20,3/8)\) and \(L\in[0,1/1000)\). The global trial
remains open.

The replay uses 19 closed panels and 6,281 positive ordered leaves.
Transposition covers the other deficit order. The panel
\(q\in[7/20,3/8]\), \(L\in[1/1000,1/500]\) has a directed floor of
\(381643/10^{12}\). The accompanying transcript also records the
depth-18 deficit rectangle where the bound on the unsplit full-slack
panel is negative. On the refined panel the bound is positive when
both the mixed and retained credits are included.

~~~sh
set -o pipefail
python3 -IBS verify_below_q.py | cmp - below-q.exact.json
~~~

[Verifier](verify_below_q.py) · [Exact transcript](below-q.exact.json)

## Two small-slack panels below \(q=3/8\)

On \(y\in[67/200,273/800]\), \(f\in[27/5000,11/2000]\), the guarded
exclusion at trial \(3583/250\) and marked square \(5427/20000\) extends
to these closed panels.

| \(q\) | \(L\) | Directed floor |
| --- | --- | --- |
| \([37/100,187/500]\) | \([1/2000,9/10000]\) | \(354352/10^{12}\) |
| \([187/500,3/8]\) | \([0,1/1000]\) | \(28159/10^{12}\) |

The shared face is \(q=187/500\) over \(L\in[1/2000,9/10000]\).
The second panel touches the preceding certificate at \(q=3/8\) for
\(L\in[0,1/1000]\) and at \(L=1/1000\) for \(q\in[187/500,3/8]\).
The earlier \(q=2/5\) join covers \(L\in[0,47/4000]\).

Including the two earlier certificates, the directed floor on the union
below is \(28159/10^{12}\).

| \(q\) | \(L\) |
| --- | --- |
| \([187/500,11/25]\) | \([0,47/4000]\) |
| \([7/20,11/25]\) | \([1/1000,47/4000]\) |
| \([37/100,11/25]\) | \([1/2000,9/10000]\) |

Within the high-\(f\) footprint and \(7/20\le q\le11/25\), the
remaining region has \(q\in[7/20,37/100)\) with \(L\in[0,1/1000)\),
and \(q\in[37/100,187/500)\) with
\(L\in[0,1/2000)\cup(9/10000,1/1000)\). The global trial remains open.

The first panel has 481 positive ordered deficit leaves. The second uses
15 closed tiles with 1,221 positive ordered leaves. Transposition covers
the other deficit order. The replay checks the closed coordinate strata
and records the negative unsplit bound for the second panel along with
its positive refinements at the same deficit rectangle.

~~~sh
set -o pipefail
python3 -IBS verify_tiny_clearance_pair.py | cmp - tiny-clearance-pair.exact.json
~~~

[Verifier](verify_tiny_clearance_pair.py) · [Exact transcript](tiny-clearance-pair.exact.json)

## Remaining small slack at \(q\ge37/100\)

On the same closed \(y,f\) footprint, the complement through
\(q=187/500\) is covered by these closed panels.

| \(q\) | \(L\) | Directed lower bound on \(10^{12}\mathcal E\) |
| --- | --- | ---: |
| \([37/100,187/500]\) | \([0,1/8000]\) | 63,231 |
| \([37/100,187/500]\) | \([1/8000,3/8000]\) | 291,917 |
| \([37/100,187/500]\) | \([3/8000,1/2000]\) | 1,390,542 |
| \([37/100,187/500]\) | \([9/10000,1/1000]\) | 761,169 |

The three lower bands each use six tiles. The upper band uses one.
The 19 tiles have 2,105 positive ordered deficit leaves. Transposition
covers the other order, including zero, equality, and saturation. The
strict trace lower bound is \(2913/40000\).

The prior small-slack panels supply the faces at \(L=1/2000\),
\(L=9/10000\), and \(q=187/500\). The clearance certificate supplies
the face \(L=1/1000\). Inside the hull \(q\in[7/20,11/25]\),
\(L\in[0,47/4000]\), the joined union is
\[
[37/100,11/25]\times[0,47/4000]
\ \cup\
[7/20,11/25]\times[1/1000,47/4000]
\]
in the \(q,L\) coordinates. Its uniform directed floor is
\(28159/10^{12}\). The remaining part of the hull is
\([7/20,37/100)\times[0,1/1000)\). The global trial remains open.

The existing driver checks every coordinate stratum of the join and
records the digest of all ordered tile results.

~~~sh
set -o pipefail
python3 -IBS verify_tiny_clearance_pair.py --remaining-slack | cmp - remaining-slack.exact.json
~~~

[Exact transcript](remaining-slack.exact.json)

## Small slack from \(q=46/125\) to \(q=37/100\)

At the same trial and marked square, the upper part of the Central
\(y\) band extends across the following closed cells. Both rows use
\(y\in[17/50,273/800]\), \(f\in[27/5000,11/2000]\), and
\(L\in[0,1/8000]\).

| \(q\) | Closed tiles | Positive ordered deficit leaves | Directed lower bound on \(10^{12}\mathcal E\) |
| --- | ---: | ---: | ---: |
| \([46/125,369/1000]\) | 4 | 441 | 387,500 |
| \([369/1000,37/100]\) | 1 | 127 | 1,974,732 |

The four left tiles split at \(q=737/2000\) and \(L=1/16000\).
The strict trace lower bound is \(2993/40000\) across the extension.
Transposition covers both deficit orders, including equality, zero, and
saturation.

The new cells share the full \(y,f,L\) face at \(q=369/1000\).
At \(q=37/100\), the bridge meets the preceding complement across the full
\(y,f,L\) face of the extension. On this \(y,f,L\) footprint the closed
rectangle now runs through \(q=11/25\). The full joined union consists of
the two preceding regions and the new extension, with a uniform directed
floor of \(28159/10^{12}\). The remaining part of the preceding hull is
\(q\in[7/20,37/100)\), \(L\in[0,1/1000)\), after removing the new closed
cells. The global trial remains open.

The replay reproduces the preceding complement transcript before checking
both faces and the coordinate strata of the extension, the rectangle
through \(q=11/25\), and the full joined union.

~~~sh
set -o pipefail
python3 -IBS verify_tiny_clearance_pair.py --lower-q-seam | cmp - lower-q-seam.exact.json
~~~

[Exact transcript](lower-q-seam.exact.json)

## Extend the small-slack seam to \(y=339/1000\)

At the same trial and marked square, one closed panel covers
\(y\in[339/1000,17/50]\), \(f\in[27/5000,11/2000]\),
\(q\in[46/125,37/100]\), and \(L\in[0,1/8000]\).
The Central adaptive cover certifies \(\mathcal E\ge215444241/10^{12}\) on 429 positive
ordered deficit leaves at maximum depth 14. Transposition covers the
other deficit order, including the closed boundary. The strict trace
lower bound is \(1509/20000\). [Floor derivation](#the-three-contributions)

The upper seam shares the full face at \(y=17/50\). The joined box
reaches \(y=273/800\) with a floor of \(387500/10^{12}\).
Across \(q=37/100\), the remaining-slack slab extends this box
through \(q=11/25\) with a floor of \(28159/10^{12}\).
[Upper seam](lower-q-seam.exact.json) · [Remaining-slack slab](remaining-slack.exact.json)

The residual in the preceding hull is \(q\in[7/20,37/100)\),
\(L\in[0,1/1000)\), with the joined seam box removed.
The global trial remains open.

~~~sh
set -o pipefail
python3 -IBS verify_tiny_clearance_pair.py --lower-q-seam-y-extension | cmp - lower-q-seam-y-extension.exact.json
~~~

[Exact transcript](lower-q-seam-y-extension.exact.json)

## Extend the lower-\(q\) seam to \(q=9/25\)

At the same trial and marked square, one closed panel covers
\(y\in[339/1000,273/800]\), \(f\in[27/5000,11/2000]\),
\(q\in[9/25,46/125]\), and \(L\in[0,1/8000]\).
The Central adaptive cover uses 516 positive ordered-deficit leaves
and gives \(\mathcal E\ge76722/10^{12}\). Transposition covers the
other order. [Floor derivation](#the-three-contributions)

The two previously certified \(y\) bands cover the full face
\(q=46/125\) and meet each other at \(y=17/50\). Together with the remaining-slack
slab to the right, the certified rectangle reaches \(q=11/25\) over
the same \(y,f,L\) intervals. Its inherited floor is \(28159/10^{12}\).
The global trial remains open.
[Upper band](lower-q-seam.exact.json) · [Lower band](lower-q-seam-y-extension.exact.json) · [Right slab](remaining-slack.exact.json)

~~~sh
set -o pipefail
python3 -IBS verify_tiny_clearance_pair.py --below-lower-q-seam | cmp - below-lower-q-seam.exact.json
~~~

[Exact transcript](below-lower-q-seam.exact.json)

## Extend the lower-$`q`$ seam to $`q=7/20`$

At the same trial and marked square, one closed panel covers
$`y\in[339/1000,273/800]`$, $`f\in[27/5000,11/2000]`$,
$`q\in[7/20,9/25]`$, and $`L\in[0,1/8000]`$.
The Central adaptive cover certifies $`\mathcal E\ge2456/10^{12}`$ on
1,246 positive ordered-deficit leaves at maximum depth 17. Transposition
covers the other order. [Floor derivation](#the-three-contributions)

The replay pins the preceding transcript and checks the full shared
face at $`q=9/25`$. The joined rectangle covers $`q\in[7/20,11/25]`$
over the same $`y,f,L`$ intervals with floor $`2456/10^{12}`$.
The global trial remains open. [Preceding transcript](below-lower-q-seam.exact.json)

~~~sh
set -o pipefail
python3 -IBS verify_tiny_clearance_pair.py --extend-to-q350 | cmp - q350-extension.exact.json
~~~

[Exact transcript](q350-extension.exact.json)

## Close the upper-y small-slack gap

At trial $`3583/250`$ and marked square $`5427/20000`$, both closed panels use
$`y\in[339/1000,273/800]`$, $`f\in[27/5000,11/2000]`$, and
$`L\in[1/8000,1/1000]`$.

| $`q`$ | Positive ordered-deficit leaves | Directed lower bound on $`10^{12}\mathcal E`$ |
| --- | ---: | ---: |
| $`[7/20,9/25]`$ | 1,977 | 23,764 |
| $`[9/25,37/100]`$ | 1,099 | 11,756 |

The inherited Central cover has maximum depth 18 on these panels. Transposition
covers both deficit orders, including equality, zero, and saturation.
The strict trace lower bound is $`2993/40000`$.
[Floor derivation](#the-three-contributions)

The panels meet at $`q=9/25`$. The preceding union supplies the faces at
$`L=1/8000`$, $`L=1/1000`$, and $`q=37/100`$. The joined upper-y rectangle
covers $`q\in[7/20,11/25]`$ and $`L\in[0,47/4000]`$ over the same $`y,f`$
intervals with a uniform directed floor of $`2456/10^{12}`$. Inside the
preceding hull the remaining region has $`y\in[67/200,339/1000)`$,
$`q\in[7/20,37/100)`$, and $`L\in[0,1/1000)`$ across the full $`f`$ band.
The global trial remains open. [Landed q350 transcript](q350-extension.exact.json)

The replay pins the q350 transcript and checks the panel partition, the
shared faces, and the joined coverage on all coordinate strata.

~~~sh
set -o pipefail
python3 -IBS verify_tiny_clearance_pair.py --upper-y-slack | cmp - upper-y-slack.exact.json
~~~

[Exact transcript](upper-y-slack.exact.json)

## Close the lower-y, low-slack gap

At trial $`3583/250`$ and marked square $`5427/20000`$, four closed panels
cover $`y\in[67/200,339/1000]`$, $`q\in[7/20,37/100]`$,
$`f\in[27/5000,11/2000]`$, and $`L\in[0,1/1000]`$. They split at
$`y=337/1000`$ and $`q=9/25`$. Their 4,209 positive ordered-deficit leaves give
the directed floor $`24644/10^{12}`$. Transposition covers both deficit orders.

The replay verifies the whole joining faces at $`y=339/1000`$,
$`q=37/100`$, and $`L=1/1000`$, and confirms the union on all 1,323
coordinate strata. The accepted continuation meets it at $`q=11/25`$.
The final high-$`f`$ rectangle uses the same $`f`$ band and covers

$$
y\in[67/200,273/800],\qquad
q\in[7/20,490001/1000000],\qquad
L\in[0,47/4000].
$$

The directed floor of that rectangle is $`2456/10^{12}`$. The global trial
remains open. [Accepted upper-y transcript](upper-y-slack.exact.json)

~~~sh
set -o pipefail
python3 -IBS verify_lower_y_slack.py | cmp - lower-y-slack.exact.json
~~~

[Exact transcript](lower-y-slack.exact.json)

[Central lower-q slack and f guards](central-wide-guards.md)

[Central north and west closure](central-north.md)

[Northern Central extension to q = 0.39](central-north-west-extension.md)

[Central lower-q bridge](central-lower-q-bridge.md)

[Exact zero-q and southern Central extension](central-zero-and-south.md)
