# Reachable tag-0 entries for native suffix `122`

Fix one retention \(c\) throughout the native gate history and start from \((2,1,1,-2)\). Consider every finite prefix reaching native quotient tag 0, including the empty prefix, followed by chronological rows `122`. The certificate bounds the absolute laboratory Bell score strictly below \(2799/1000\) from \(c=0.81916\) through \(c=0.819200\). A 58-beat tag-0 prefix followed by `122` gives a laboratory score above the cap at \(c=0.819206\). [Prior boundary analysis](/tmp/ch39-8453-evidence/sshx-r539-equality-and-terminal-transfer.oHOt8zBR/suffix122-topology/boundary-proof.md)

## Necessary entry conditions

Use the positive chart \((u,v,t,h)\), with \(R=u^2+v^2\), \(e=(1-c)/(1+c)\), \(\phi_e(y)=(e+y)/(1+ey)\), and \(M=3/200\). PSD gives \(R\le1\) and \(t\ge |h|v\). The transport uses the chronological retained row of the cumulative frame. Integer native weights \((\operatorname{den}c,\operatorname{num}c)\) realize rational \(c\) because their common scale cancels. The chart certificate covers real \(c\) in the same interval. [Chart transport](/tmp/ch39-8453-evidence/sshx-r537-ordered-pair-and-depths.DGsT9R7q/suffix122-physical-transfer/suffix122-proof.md)

The seed has chart \((4/5,3/5,0,0)\). For all prefixes, \(0\le t\le M\) and \(|h|\le M\). A side row sends both magnitudes to at most \(\phi_e(M)^2<M<e\). Row 3 sends both to at most \(M^2\) using its pinch \((u,cv,t,h)\) followed by a square. A side row sends \(t\) to at least \(e^2/2\), since the pinched plus radius squared is at most one and the pinched minus trace coordinate is at least \(e\). Its output \(|h|\) is at least \(e\phi_e(-M)>0\), with sign positive for row 1 and negative for row 2.

| Target tag | Incoming source tag and row |
| --- | --- |
| 0 | \((2,1),(3,1)\) |
| 2 | \((0,2),(7,2)\) |
| 3 | \((0,3),(8,3)\) |

The only nonempty endings are therefore `21` and `31`. Just before their last row 1, the `21` branch gives
\[
e^2/2\le t_0\le\phi_e(M)^2,\qquad
-\phi_e(M)^2\le h_0\le-e\phi_e(-M).
\]
The `31` branch gives \(0\le t_0\le M^2\) and \(|h_0|\le M^2\).

Let \(r=U^2+V^2\) and \(x=V^2/r\) immediately after that row-1 pinch. Put
\[
a=\frac{1-x}{(1-e)^2},\qquad b=\frac{x}{(1+eh_0)^2},\qquad J=\phi_e(t_0),\qquad G=\phi_e(h_0).
\]
Undoing the pinch yields \(r(1+et_0)^2(a+b)\le 1\). For the `31` branch the tighter right-hand side is \(4q/(1+q)^2\), where
\[
x_3=\frac b{a+b},\qquad q=\frac{1}{1+(c^{-2}-1)x_3}.
\]
Here \(x_3\) is the share after row 3 and before row 1. The square at row 3 preserves share, and its pinch multiplies \(v\) by \(c\). Inverting that pinch in the original plus disk bounds the pre-square radius squared at row 3 by \(q\). The square maps \(q\) to \(4q/(1+q)^2\), increasingly on \([0,1]\).

The ending row 1 gives the tag-0 chart
\[
(R,\xi,t,h)=
\left(\frac{4r}{(1+r)^2},\,x,\,\frac{J^2+G^2rx}{1+r},\,JG\right).
\]
At radius zero any assigned share is valid and the radial inequalities hold. The conditions cover arbitrarily long prefixes. The relaxed point at \(c=0.81917\) has \(t=h=0\) and \(v=4085000/6917489\). Every nonempty prefix has \(t>0.004\) and \(h>0\) in the band. The empty prefix has \(v=3/5\). The relaxed point itself exceeds the cap by an amount in \((0.0000014,0.0000015)\).

## Interval certificate

The checker covers the empty chart directly. For each returning branch it covers \((e,r,x,t_0,h_0)\) by a product of outward rational intervals. Each subdivision uses two closed halves that cover their parent. The checker clips \(r\) to the necessary radius bound. It propagates the last prefix square, two suffix beats with signs \(+,-\), and the final pinch with sign \(-\). PSD justifies clipping the physical pinched radii squared to one.

At the final pinch the squared positive arm sum is
\[
\frac{16\,r_f\,\bigl(1+2\sqrt{x_f(1-x_f)}\bigr)}
     {\bigl(1+J_f^2+(1+G_f^2x_f)r_f\bigr)^2}.
\]
The checker bounds the share factor at the share closest to \(1/2\), rounds the square root up with integer arithmetic, and takes lower bounds for the two denominator coefficients. It maximizes the resulting function of \(r_f\) at its critical point clipped to the interval. These comparisons use integers at scale \(10^{15}\).

The quotient follows \(0\to1\to5\to10\) on `122`. The native replay verifies the tag-10 readout forms. Their absolute scores are bounded by the positive arm sum and the PSD bound \(x'+z'\le2\) for the center form.

## Earlier native crossing

The prefix
```text
2323212312123231323132121313132323232323212121321232312131
```
reaches tag 0. The replay selects the lexicographically least native address path for this prefix and `122` ending in the positive Bell frame. It checks each cumulative pullback row and the last Bell pullback, then propagates the actual laboratory matrices with outward rational rounding at scale \(10^{120}\), normalizing by the positive trace after each square.

| Retention | Laboratory score minus cap |
| --- | --- |
| \(0.819205\) | \((-0.00000039,-0.00000038)\) |
| \(0.819206\) | \((0.00000000011,0.00000000012)\) |

The signs give a crossing for this witness by continuity. The infimum of native retentions at or above \(0.81916\) where the strict bound fails lies in \([0.819200,0.819206]\). The certificate inspects 1 box for the empty prefix, 1,590,897 for `21`, and 62,523 for `31`.

## Reproduction

Run the two replays from the experiments repository root.

~~~sh
folder=experiments/ch39-omega-research/replay/ch39-folded-pell-suffix122
python3 -EBS "$folder/certify_reachable.py" > reachable-interval.txt
python3 -EBS "$folder/replay_native.py" > reachable-native.txt
sha256sum reachable-interval.txt reachable-native.txt
~~~

The expected SHA-256 values are `bb4a6a7b305a62cf6f0794856b882571f44c9ec7bfab88c704042521e6e11150`
and `ba3ecabf8d1ca47c400bafc07bf2137c6aabd163bc44def1b3ca3de9ddb8a939`.
The scripts reuse the exact interval and native matrix suppliers.
[Previous retention interval](boundary.md) · [Native suffix certificate](README.md)

The predecessor certificate extends strict rooted safety through \(c=0.819203874918221100\). [Proof and exact replay](refinement/README.md)
