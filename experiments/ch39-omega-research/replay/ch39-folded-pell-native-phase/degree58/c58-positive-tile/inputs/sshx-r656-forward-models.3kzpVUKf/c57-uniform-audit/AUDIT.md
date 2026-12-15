# Independent audit of the Chapter 39 degree-57 lower bound

For the pinned finite Pell model, both \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\) obey
\[
D\ge P_{57}(\eta)-(9\cdot3^{56}+6\cdot2^{928})\eta^{58},
\qquad 0\le\eta\le\frac{1}{2^{30}54^2\,124^{54}}.
\]
The word may be empty. The full coefficient vector in ascending order is in [ranking.json](ranking.json). The coefficients at degrees 0 and 1 vanish. The negative coefficients are at degrees 41–43, 47–49 and 53–55. The other 47 coefficients are positive. The leading coefficient is \(293321892840666590942588660561428363556539750497189673762795201958333/2^{167}\).

## Correction to the source proof

In the paragraph on the degree-58 phase penalty, the source gives \(F_a(0,y)=1-\operatorname{sech}(y/2)\). With \(y=\log(V/U)\) one has \(z=\tanh(y/2)\), so the exact expression is
\[
 F_a(0,y)
 =1-(1+\tanh^2(y/2))^{-1/2}
 =1-\frac{\cosh(y/2)}{\sqrt{\cosh y}}.
\]
Its second derivative at zero is \(1/4\), as used in the proof. For a displacement \(\lambda\eta^{29}+O(\eta^{30})\) around the critical phase, stationarity therefore gives the same penalty \(\lambda^2\eta^{58}/8+O(\eta^{59})\). The independently matched phase probes confirm that coefficient. The correction leaves the lower-bound inequality, interval and vector valid. [Original proof](evidence/PROOF.md)

## Exact stationary jets and ranking

The independent recurrence normalizes by the plus-block trace after every square. For pinched coordinates \((p,q,u,v,t)\) put \(A=p^2+(u^2+v^2)/2\). The new projective coordinates are
\[
 (p',q',u',v',t')
 =\left(1,\frac{q^2+t^2/2}{A},\frac{2pu}{A},\frac{2pv}{A},\frac{2qt}{A}\right).
\]
The loss is \(1-(u+v)/(2(1+q))\). A rational parameter on the pure circle gives an inlet Hessian of 4. Newton lifting sets the linear inlet derivative to zero modulo \(\eta^{30}\) for the final jets. Stationarity makes the error in evaluation \(O(\eta^{60})\). The terminal log phase is computed from the ratio \((1+z)/(1-z)\). The verifier derives every earlier pruning branch, the six final branches, their reflections and all 58 coefficients of \(P_{57}\) before comparing archived numbers. [Stationary recurrence](jets.py) [Ranking verifier](rank_audit.py)

On ending row 1 let \(s=(10)^{26}21\). The strict order is \(10s,00s,20s,01s,11s,21s\). Reflection swaps rows 0 and 1 and sends \(T\) to \(-T\), covering the other compatible ending row. Relative to the smallest jet, the degree-57 gaps are \(0,0,3/2^{114},167772157/2^{110},167772157/2^{110},167772157/2^{110}+3/2^{114}\). The two degree-58 gaps that resolve the ties are \(268435453/2^{112}\) and \(939524081/2^{112}\). The nested reference chain and the checked first-loss signs cover arbitrary leading rows. [Exact branch and gap records](ranking.json)

## Interval and Taylor remainder

Write \(x=(b,q,T)/\eta^2\) for the scaled mass, \(J=\eta x\), and \(R=2^{-16}\). The analytic row map has \(x'=\Phi(\eta,J,z)\) and \(z'=z+\eta\Psi(\eta,J,z)\). The exact rational majorants give \(\|\Phi\|_\infty<5\) and \(|\Psi|<2\) on the larger complex box. Cauchy on complex lines gives the derivative caps \((30,40,12,16)\) on the smaller box \(\|J\|_\infty\le1/2,\ |z|\le1/8\), in the order \(D_J\Phi,D_z\Phi,D_J\Psi,D_z\Psi\). At depth 56, \(5R<1/2\), the phase drift is at most \(112R<1/32\), and \(3/32+112R<1/8\). Matching the terminal phase using Rouché's theorem gives a simple analytic inlet for \(|z|\le1/16\) and \(|\eta|\le R\). The terminal loss differs from \(1-(1+z^2)^{-1/2}\) by at most \(16|\eta|^2\). Cauchy's bounds on the two \(z\) derivatives on \(|z|\le1/32\) are \(512|\eta|^2\) and \(32768|\eta|^2\). Rouché gives the analytic critical point there, and positive real curvature makes it the minimum on the real segment. The critical value and the critical values of the real convex interpolations have modulus below 3. [Rational bounds](bounds_audit.py)

At equal terminal phase, take the maximum mass and phase differences divided at cut \(i\) by \((31|\eta|)^i\). The derivative bounds give a phase maximum at most \(12|\eta|^2/(1-47|\eta|)\) times the mass maximum. The inequality \(30+480R/(1-47R)<31\) makes the initial cut realize the mass maximum. Taking the terminal loss and integrating over interpolated critical values gives a single-prepend bound \(16\cdot31^j|\eta|^{j+2}\) for a tail of length \(j\). Thus a pair with first gap \(g\) in degree \(d\) and common tail of length \(j\) has normalized Cauchy deviation at most \(2A R^{j+1-d}\eta\) from \(g\). Here \(A=32\cdot31^j\) for a single prepend on each word and \(64\cdot31^j\) for longer extensions, using \(31R<1/2\). Extensions of an earlier first-loss comparison at depth \(r\), with \(d=r+1\), add at most \(64\cdot31^r\eta\) after normalization. The 211 first-loss tests and 15 depth-56 pair tests give a maximum combined deviation divided by \(g\) of \(31/34992<1/2\) at the claimed cutoff. This proves strict order throughout the positive interval. Summing the Cauchy coefficient bounds \(3R^{-k}\) from \(k=58\) gives \(6R^{-58}\eta^{58}=6\cdot2^{928}\eta^{58}\). [Exact comparison records](ranking.json)

## Both reader signs and the physical remainder

The pinned gate literals give 576 reachable doubled frames and 36,864 transitions, with the chart projections checked directly in the fixed basis. For each reader sign, eight compatible frames split equally between final rows 0 and 1. At each of the other 568 frames for that sign, the positive axes give a plus-block score at most \(2p\) by the checked rational inequality \((2-c)^2\ge\max(d,0)^2+\max(e,0)^2\) and \(c\le2\). The minus-block contribution is at most \(2\sqrt2 q\) by symmetry of the reader and \(B^3=8B\). The incompatible loss floor is \(1/5\). Use the positive sign for the signed loss and the actual score sign for the absolute loss. A zero score gives loss one. [Native graph verifier](native_audit.py)

Pinching preserves positivity and preserves \(U>0,\ V>|T|\) in the chart. The largest plus eigenvalue of the pinched state is at least \((1-\eta)(1-b-q)>189/200\) on the real box, so squaring propagates \(b+q\le2\eta^2\). Positivity then yields \(|T|\le3\eta^2\). Each row changes \(V/U\) by a factor in \([1-\eta,(1-\eta)^{-1}]\). For at most 55 rows from the seed the terminal ratio is bounded above by \((3/4)/(1-55\cdot2^{-19})<6/7\), giving the short-word floor \(1/1000\). For \(|y|\ge2^{-12}\), the compatible loss is at least \(2^{-30}\) from \(|z|\ge2^{-14}\) and \(1-(1+z^2)^{-1/2}\ge z^2/4\) for \(|z|\le1\). The absolute-term sum of \(P_{57}\) at \(2^{-29}\) is below all three floors. At zero defect the spectral bound gives \(D\ge0=P_{57}(0)\). [Exact floor checks](bounds_audit.py)

All other words have a compatible pure match on the last 56 rows at the actual terminal \(z\). Backward phase drift and the mass invariant place both trajectories in \(|z|,\|J\|_\infty<2^{-12}\). The independently rounded real intervals give the derivative caps \((2,1,1,2)\) there for \(\eta\le2^{-19}\). For tail maxima \(M_i,Z_i\) of the scaled mass and phase differences, zero terminal phase difference gives \(Z_i\le56\eta^2M_i+112\eta Z_i\), hence \(Z_i\le112\eta^2 M_i\). The mass equation gives \(M_{i+1}\le3\eta M_i\), with \(M_0\le3\). The terminal equal-phase loss has scaled mass weight at most \(3\eta^2\), so the physical discrepancy is at most \(9\cdot3^{56}\eta^{58}\). Add the Taylor remainder after applying the pure minimum. [Interval and transfer verifier](bounds_audit.py)

## Correction terms and the physical witness

The independent mixed-inlet matches and pure-prepend jets give the degree-57 physical side correction \(2^{-114}\) at depth 55 and the degree-58 corrections \(2^{-116}\) after a side and \(2^{-114}\) after a center at depth 56. In the leading scaled mass Jacobian the center kills the \(q,T\) contrast and multiplies \(b\) by \(1/2\). A side multiplies \(b\) by \(1/4\). With terminal weight 2, the leading response to an incoming \(b/\eta^2=\beta+O(\eta)\) is \(4^{-(L-1)}\beta\eta^{L+2}\) for the suffix of length \(L\) with one penultimate center. The native trace confirms \(+B\) for the 59- and 61-address attachments, on \(00s\) and \(10s\) respectively. The bank-23 selection in the archived positive proof gives a terminal \(Y_{28}+O(\eta^{29})\) on the 59-address attachment. This matches the independent stationary phase through degree 28, so the quadratic phase error and the depth-56 physical transfer give attainment of \(P_{57}+O(\eta^{58})\). The attainment audit uses the archived selector proof and its certificate replay, with independently checked local jets and attachment. [Positive witness](evidence/inputs/c56-positive/PROOF.md) [Exact correction probes](ranking.json)

## Reproduce

Python 3.11 and standard-library arithmetic suffice. The entire archived source directory is copied under this target. The evidence snapshot and published inputs can be checked byte for byte.

~~~sh
set -o pipefail
sha256sum -c audit.sha256
(cd evidence && sha256sum -c evidence.sha256)
python3 -B rank_audit.py | cmp - ranking.json
python3 -B assemble_audit.py | cmp - result.ready.json
(cd evidence && python3 -B replay_c57.py | cmp - certificate.json)
(cd evidence/inputs/c56-uniform && python3 -B verify.py | cmp - certificate.json)
(cd evidence/inputs/c56-positive && python3 -B verify_c56_positive.py | cmp - certificate.json)
~~~
