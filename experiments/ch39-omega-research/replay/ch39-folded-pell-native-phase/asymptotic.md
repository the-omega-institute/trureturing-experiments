# Exact phase selection and eventual compatible depths

Use the native fixed-retention chart for the definite-sheet seed \((2,1,1,-2)\), chronological rows, and pinching followed by trace-normalized squaring. The positive-arm inlet is \((R,s,t,h)=(3/4,0,0,0)\). The native DFA starts at 0 and accepts at \(0,2,4,10\). Assume the archived chart invariant \(|s|\le1/4,\ 0\le t\le M,\ |h|\le M\) with \(M=0.0137\). Fix one \(\eta\) in the closed bracket in [inputs.json](inputs.json) throughout each word, set \(c=1-\eta\), and write \(J=[J_-,J_+]\) for the ratio window defined there. The finite suffix coverage and inlet cuts are separate certificate hypotheses in [README.md](README.md).

## Phase selection

Set \(e=(1-c)/(1+c)\), \(g=(1-e)^{-1}\) and \(q=g/c\). Row 3 multiplies \(R\) by \(c\) and sends \(h\) to \(th\). A side with sign \(\sigma\) (row 1 for \(+1\), row 2 for \(-1\)) multiplies \(R\) by \(g(1+\sigma eh)\) and sends \(h\) to
\[
\sigma A\,\frac{e+\sigma h}{1+\sigma eh},
\qquad A=\frac{e+t}{1+et}.
\]
Since \(e>M\), each side gives \(h\) its strict sign. The trace \(t\) is positive after a side and remains positive after each subsequent center. Leading centers preserve \(h=0\). Thus the first side contributes a phase factor of 1. At a later side \(j\), if \(H>0\) is the magnitude of the preceding side's output and the intervening center inlets have traces \(t_i\), the phase factor is exactly
\[
1+\sigma_{j-1}\sigma_j eH\prod_i t_i .
\]
The sign of the correction gives the side-sign selection at every gap.

For the chronological matrices \(\operatorname{diag}(1,t)\) on a center and \(\begin{pmatrix}1&\sigma e\\\sigma Ae&A\end{pmatrix}\) on a side, the vector starts at \((1,0)\). An update takes \((F,hF)\) to \((F',h'F')\) because the top coordinate is unchanged on a center and is multiplied by \(1+\sigma eh\) on a side. This proves that \(F\) is both the first matrix coordinate and the product of the phase factors. For depth \(d\) and actual center count \(K\),
\[
R=(3/4)g^d q^{-K} F,\qquad
R\in J \iff J_-q^K\le (3/4)g^d F\le J_+q^K.
\]
The rational bound \(J_+/J_-<q\) makes these closed intervals disjoint for distinct integers \(K\). This also establishes uniqueness in the equivalent logarithmic phase test. At rational strength the selector compares rational endpoints directly, including exact equality.

The smaller cap \(C=0.01361\) on \(t,|h|\) is invariant. In the chart write \(Y=V^2\), \(Z=U^2+V^2\). Since \(0\le Y\le Z\), the numerator of \(t'\) divided by \(1+Z\) is at most the square of the maximum of the absolute values of the two factors \(A\) and \((e+\sigma h)/(1+\sigma eh)\) on a side, or of \(t,h\) on a center. A side therefore gives a cap of \(((e+C)/(1+eC))^2<C\) and a center squares its inlet cap. The next correction after \(b\) centers has magnitude at most \(eC^{2^b}\). With no intervening center it has magnitude at least \(e^2(e-M)/(1-eM)\). Across the strength bracket use \(L_0=0.000954,\ U_0=0.001405,\ U_1=0.00001912\) as a strict adjacent lower bound, adjacent upper bound, and positive-gap upper bound, respectively. For \(m\ge1\) sides, \(z\) zero internal gaps and \(u\) equal-sign zero gaps, this gives
\[
(1+L_0)^u(1-U_0)^{z-u}(1-U_1)^{m-1-z}
\le F\le
(1+U_0)^u(1-L_0)^{z-u}(1+U_1)^{m-1-z}.
\]

The offset obstruction uses \(\Delta=d-3K\), \(p=cg^2\), and \(\epsilon=0.001414>U_0\). Every side phase factor is at least \(1-\epsilon\). Using \(g^3=pq\) and \(3(d-K)=2d+\Delta\) gives
\[
R^3\ge (3/4)^3 [p(1-\epsilon)^2]^d [q(1-\epsilon)]^\Delta .
\]
Both bases exceed one throughout the bracket. Their uniform rational comparison at \(d=151,\Delta=-1\) already exceeds \(J_+^3\). For \(d\ge151\) a hit therefore requires \(\Delta\le-2\).

## Ratio hits at every sufficiently large compatible depth

Use the landed steering estimates from *All-tags closure*, as audited in R538. For the root-0 loops \(D=31\), \(W_m=32(31)^m\), \(W_{m+1}\), \(G=21\), the boundary log gains per loop are \(B,B_m,B_{m+1}<0<A\). The three shrinking runs \(D^nW_m^jW_{m+1}^k\) from the seed give log ratio
\[
C_m+nB+jB_m+kB_{m+1}+o(1)
\]
and a transverse state tending to \(z_{m+1}\) as \(\min(n,j,k)\to\infty\). For any of the fixed continuations below, write \(I_\ell(y,z)\) for the log inlet giving terminal log ratio \(y\) after \(G^\ell v\) and with transverse inlet \(z\). The estimates give \(I_\ell(y,z)+\ell A=O(1)\) and a Lipschitz constant in \(z\) uniform in \(\ell\). These statements use the geometric decrease through the shrinking runs and backward through the growing run.

Take \(y=\log R_0\) and the two inner target ratios \(R_0/(1+r),R_0(1+r)\), where \(r\) is the radius parameter of \(J\). The audit bounds the growth in the separation of the log-ratio trajectories with common transverse inlet by \(2^{24}\) over \(G^\ell v\) for \(|v|\le75\). The inverse margin on either side is then greater than \(r/((1+r)2^{24})>2\cdot10^{-36}\). In the boundary expression
\[
\Delta_m=B+B_m-B_{m+1}=\log\bigl(f(\rho^m)/f(\rho^{m+1})\bigr)
\]
the function \(f\) is strictly increasing and \(0<\rho<1/500\). The audited inequality \(0<\Delta_m<10\rho^m\) for \(m\ge1\) gives \(0<\Delta_{14}<10^{-36}\). These estimates give a common choice \(m=14\) throughout the bracket.

Prescribe an integer budget \(S=(d-|v|)/2\). Let \(H=2m+4=32\) and \(T'=B+B_m+B_{m+1}\). Choose \(N\) nearest to \(AS/(AH-T')\), put \(\ell=S-HN\), and use \((n,j,k)=(N+a,N+a,N-a)\). Both \(N\) and \(\ell\) grow linearly with \(S\) because \(A>0>T'\). The length in row pairs and the center count of the shrinking part are both
\[
n+(m+1)j+(m+2)k=HN.
\]
The same integer \(a\) preserves both quantities because \(1+(m+1)-(m+2)=0\). Including \(G^\ell\) gives exactly \(S\) pairs. At \(a=0\) the ideal log inlet plus \(\ell A\) is \(C_m+AS+(T'-AH)N\), which stays bounded by rounding. The desired inverse inlet plus \(\ell A\) stays bounded as well. Choose \(a\) by rounding the difference between the desired and ideal inlets divided by \(\Delta_m\). This keeps \(a\) bounded in \(S\) and leaves ideal error at most \(\Delta_m/2\). The three counts tend to infinity. Their transient error and the inverse-inlet error from the transverse displacement tend to zero. The final log inlet lies between the two inverse endpoints for all sufficiently large \(S\), so the terminal ratio is in \(J\).

For a canonical length-74 suffix \(s\) take \(v=2s\), which sends tag 0 to 10. For its mirror \(\bar{s}\) take \(v=\bar{s}\), which sends 0 to 4. The loops stay rooted at tag 0 at their cuts. The argument gives physical ratio hits at every sufficiently large odd depth for the canonical orientation and at every sufficiently large even depth for the mirror. The onset may depend on the fixed strength and continuation.

There are also eventual misses with the same depth, \(K\), oriented suffix and terminal tag. In the hit construction let \(K_s=HN\). Before the fixed continuation the \(K_s\) shrinking sides contribute at most \((1+U_1)^{K_s-1}\). The sides of \(G^\ell\) alternate after its first side, which contributes at most \(1+U_0\). The prefix \(3^{K_s}1^{K_s+2\ell}\) has the same length and center count and has phase at least \((1+L_0)^{K_s+2\ell-1}\). The fixed continuation contributes a factor bounded above and below by positive constants in both words. As \(L_0>U_1\), the ratio of the replacement to the hit tends to infinity. Its terminal tag follows from the same suffix and parity. The conclusion concerns the ratio window at fixed strength. It leaves the strict Bell inequality and the onset depth open.

Source paths and SHA-256 hashes for the landed chart and steering estimates, R536 proof and R538 audit are in [inputs.json](inputs.json).
