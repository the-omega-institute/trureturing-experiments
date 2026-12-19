# Eastern closed exclusions at the 14.332 trial

A marked crossing at \(s=5427/20000\) in the least-spread pencil would require latitude excess \(\mathcal E\le0\). The following closed boxes have strictly positive directed floors for a raw complex Hermitian PSD Gram on \(\mathbb C^5\otimes\mathbb C^5\) with unit complex product cap after cap-preserving rank-five truncation. All endpoints are included. Write \(L=\delta+z/2+4\Delta/5\) with nonnegative \(\delta,z,\Delta\), and \(0\le a_U,a_V\le1-q/(1-f)\) for the physical shifted deficits. [Crossing reduction](../residual-gram-crossing-14334.md) · [Signed latitude and mixed-minor proof](../14332-mixed-core/README.md)

| Box | Closed \(y\) | Closed \(f\) | Closed \(q\) | Closed \(L\) | Lower bound on \(10^{12}\mathcal E\) |
| --- | --- | --- | --- | --- | ---: |
| Middle | \([357/1000,183/500]\) | \([0,3/1000]\) | \([2/5,12/25]\) | \([0,21/2000]\) | 110,232 |
| Tiny slack | \([89/250,77/200]\) | \([0,1/125]\) | \([12/25,49/100]\) | \([0,1/2000]\) | 157,781 |
| Moderate slack | \([357/1000,183/500]\) | \([0,3/1000]\) | \([12/25,49/100]\) | \([1/2000,21/2000]\) | 993,533 |
| Joint tile | \([9/25,3601/10000]\) | \([1/200,51/10000]\) | \([7/20,1751/5000]\) | \([0,1/2000]\) | 118,868 |

Over the middle \(y,f\) rectangle the two eastern slack parts meet at \(L=1/2000\), and both meet the middle box at \(q=12/25\). Together these cover the complete closed product of that rectangle with \([2/5,49/100]\times[0,21/2000]\). The tiny-slack box also extends outside the rectangle, and the joint tile gives a separate exclusion in lower \(q\). The full \(14.332\) trial and realizability of the remaining scalar tuples remain open. [Exact intervals and partition](exact.json)

## Directed floors

In the signed regions use the [shared signed latitude floor](../14332-mixed-core/signed-floor.md) on the stated domain and add the mixed axis–kernel fourth-minor contribution. Its three quadratic monomials are orthogonal to the pure kernel and axis-square terms. Projecting the rank-two residual on either side gives the rank-two bound and the two one-sided bounds as in the [connected region](../14332-connected-core/README.md#components-of-the-floor). The fourth estimate uses both axial masses. Writing \(g_i=\kappa-a_i\) and \(\kappa=1-q/(1-f)\), the two-sided signal credits the losses \(g_i/(q+g_i)\) in the low retained modes. Each denominator is positive on the region. Bound the smallest retained square gap below by \(\min(s,w_l)-f_u\) and the centered coefficient debit above using \(m-3d/4\ge m-3z_u/4\) in the refined evaluator. Take the maximum of the valid projection signals and pay the common root mean square remainder once. This bounds one squared norm.

The middle and joint bounds add the twelve off-diagonal retained entries of the linear adjugate coefficient. Those coordinates are distinct from the principal and bottom-axis linear entries and the mixed quadratic monomials. The first-order contribution contains a factor \(f\) and its interval credit is zero when the lower \(f\) endpoint is zero. The mixed extraction divides by the retained diagonal block and includes \(f=0\). The replay checks the specializations on both sides of the small-slack join. [Retained first-order derivation](../14332-connected-core/README.md#first-order-retained-entries-at-lower-q)

The small-slack evaluator takes \(U=1/2000\) as a common cap and uses \(\delta\le U\), \(z\le2U\) and \(\Delta\le5U/4\). Write \(W=w+z\) for the unmarked retained square before adding \(\delta\), and \(x\) for the total normalized bottom off-diagonal mass in the first-minor bound. The weighted first-minor contribution uses
\[
 \phi(x)=m_1x-(m_1-p_0)\min(1,x),\quad
 m_1=\min(s(1-\delta),W),\quad p_0=sW.
\]
The slopes of this function are \(p_0\) and \(m_1\), both nonnegative on the checked domain. The spatial and slack estimates bound \(x\) below. This first-minor step applies through \(t=0\), where \(t=(1-A-y-f-q)/2\) is the trace term of the signed floor. The tiny evaluator combines it with directed quadratic minima, the disk bound and the paired kernel moments at the full cap \(U\). The eight tiny outer cells with a strictly positive lower endpoint for \(t\) also take the mixed credit. The other nine cells use their cofactor floor across both signs and the zero surface.

## Closed subdivisions and replay

Use Bash and Python 3.10 or later with assertions enabled.

~~~sh
set -o pipefail
python3 -IBS verify.py | cmp - exact.json
~~~

The replay covers 2,304 middle cells, 17 tiny cells, six moderate cells and one joint tile. The signed evaluators split the normalized square \([0,1]^2\). The tiny evaluator starts with the physical enclosing square \([0,\kappa_{\max}]^2\). At each closed split the ordered intersection is empty exactly when the first lower endpoint exceeds the second upper endpoint. Transposition exchanges the two deficits and preserves the bound, including the diagonal and saturation. The replay verifies the directed minima, tree coverage and the closed geometric joins. It uses the shared signed evaluator with an explicit interval domain and runs the mixed and first-order cofactor identity checks. [Verified arithmetic](verify.py) · [Eastern evaluator](east_floor.py)

## Moderate \(f\) extension

At trial \(3583/250\) and marked square \(5427/20000\), the same bounds exclude a guarded crossing on the closed cell
\[
(y,f,q,L)\in[357/1000,183/500]\times[3/1000,1/250]
\times[12/25,49/100]\times[0,21/2000].
\]
The cell shares the \(f=3/1000\) face with the original moderate region and its entire \(L\le1/2000\) band lies in the earlier tiny region. The extension therefore covers the adjoining \(f>3/1000\) portion above that band.

The replay checks all 24 panels, including the join at \(L=1/2000\). The ordered deficit trees have 709 positive leaves and the transposed trees cover the other order. Throughout the cell, \(t\ge2/625\). The floor is \(E\ge428839/10^{12}>0\). At the weakest leaf the same bound without the retained first-order credit has downward bracket \([-85437427,-85437426]/10^{12}\). The mixed credit and retained first-order credit act on the distinct coefficient channels described above.

Run from this directory with assertions enabled.

~~~sh
set -o pipefail
python3 -IBS verify_moderate_f.py | cmp - moderate-f.exact.json
~~~

[Verifier](verify_moderate_f.py) · [Exact transcript](moderate-f.exact.json)

## Higher \(f\) along the East band

At trial \(3583/250\), extend the same \(y\in[357/1000,183/500]\) and \(L\in[0,21/2000]\) ranges to \(f\in[1/250,1/200]\). Two certificates cover \(q\in[47/100,12/25]\) and \(q\in[12/25,49/100]\). They share the complete \(q=12/25\) face, and the higher-\(q\) cell meets the previous moderate-\(f\) region at \(f=1/250\).

The first cell uses the refined signed evaluator through zero slack. The second uses the tiny evaluator at zero slack and the refined evaluator above its first closed slack band. In both cells, the normalized deficit split covers the full ordered region, and transposition covers the opposite ordering. The two cells have 208 and 84 closed panels, with directed floors \(1007347/10^{12}\) and \(1098465/10^{12}\), respectively. Both floors exclude the guarded crossing throughout their stated ranges.

~~~sh
set -o pipefail
python3 -IBS verify_moderate_f.py --two-tiles | cmp - east-two-tiles.exact.json
~~~

[Exact transcripts](east-two-tiles.exact.json)

## Lower \(q\) along the East band

At the same \(y,f,L\) ranges and trial, a third closed certificate extends
the band to \(q\in[23/50,47/100]\). It shares the complete \(q=47/100\)
face with the first higher-\(f\) cell, so the three certificates cover
\(q\in[23/50,49/100]\) for those \(y,f,L\) ranges and all physical shifted
deficit pairs. The 208 new panels use the refined signed evaluator through
zero slack. Their directed floor is \(1003568/10^{12}\), also the floor for
the joined band.

~~~sh
set -o pipefail
python3 -IBS verify_moderate_f.py --tile east-lower-q.exact.json | cmp - east-lower-q.exact.json
~~~

## East certificates down to \(q=0.45\)

Two closed certificates cover \(q\in[0.45,0.46]\),
\(f\in[0.004,0.005]\), \(L\in[0,0.0105]\), and both physical shifted
deficit orders with the same signed evaluator, including zero slack.

| Fixture | \(y\) | Closed panels | Positive ordered leaves | Directed floor |
| --- | --- | ---: | ---: | ---: |
| [Lower y](east-q45-seam.exact.json) | \([0.356,0.357]\) | 56 | 2,216 | \(1267700/10^{12}\) |
| [Upper y](east-q45-above-seam.exact.json) | \([0.357,0.366]\) | 208 | 11,245 | \(1020260/10^{12}\) |

The two certificates meet at \(y=0.357\). For \(y\in[0.357,0.366]\)
the upper certificate shares its full \(q=0.46\) face with the preceding
band, producing coverage from \(q=0.45\) to \(q=0.49\) with a directed
floor of \(1003568/10^{12}\). For \(y\in[0.356,0.357)\) these fixtures
cover \(q\in[0.45,0.46]\). The East evaluator starts at \(y=0.356\).
The global trial remains open.

~~~sh
set -o pipefail
python3 -IBS verify_moderate_f.py --tile east-q45-seam.exact.json | cmp - east-q45-seam.exact.json
python3 -IBS verify_moderate_f.py --tile east-q45-above-seam.exact.json | cmp - east-q45-above-seam.exact.json
~~~
