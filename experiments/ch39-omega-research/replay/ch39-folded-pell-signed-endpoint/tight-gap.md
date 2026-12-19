# Conditional Pell strength gap for Book #8453

Let \(\tau\) be the full accepted fixed-strength depth-tail crossing and \(\sigma\) the supremum of strengths in \([0,1]\) admitting a strict finite rooted excess. Under the premises below,
\[
0\le \sigma-\tau<1.42\times10^{-81}.
\]
At and above \(\tau\), the pairs with canonical prepends \(\texttt{213113132}\) and \(\texttt{123113132}\) close at every rooted continuation depth. The pair with canonical prepend \(\texttt{223113132}\) has 58 remaining length-74 suffixes at tag 10 and their row exchanges at tag 4. Their signed upper bound holds with arbitrary earlier prefixes.

## Premises

1. Use the definite-sheet seed \(ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)\), the 64 native J.5 addresses, chronological rows, one external retention \(c=1-\eta\) throughout each word, pinching followed by trace-normalized squaring, and the fixed sheet-blind \(ZZ+ZX+XZ-XX\) readout. The native inlet is \((R,s,t,h)=(3/4,0,0,0)\). The 16-state DFA starts at 0 and accepts \(0,2,4,10\). The eligible arm is realized and all other absolute scores are at most 2. The empty word ties \(T=196/25\). On the eligible arm the squared score is
   \[
   H(R,s,t)=\frac{4(1+R)^2(1-s^2)}{(1+R^2)(1+t)^2}.
   \]
   Row exchange \(1\leftrightarrow2\) preserves \(R,s^2,t,H\) and reverses \(h\). Its conjugacy on all 48 DFA transitions is checked, including \(0\leftrightarrow2\) and \(10\leftrightarrow4\).

2. Use the invariant box \(|s|\le1/4,\ 0\le t\le137/10000,\ |h|\le137/10000\) at positive ratios. Use uniquely matched charts for every positive terminal ratio and every transverse inlet in this box, with the inherited differentiability and derivative convergence. The global bounds on \(|d(s,t,h)/dx|\) are \((0.146,0.006,0.001)\) for \(x=\log R\). The admissible comparator tails have an interior log-score optimizer in the ratio window \([801/800,100193/100000]\) and satisfy \(-3/4\le d^2\log H/dx^2\le-3/10\) on \(R\in[3/4,4/3]\). Use the all-tag realization of accepted tails and finite approximation at fixed strength. The full accepted depth-tail maximum is \(T\) at \(\tau\), and strengths with strict tail excess accumulate at \(\tau\) from below.

3. Use the R525–R527 eligible-ending and endpoint reductions feeding the 6.208e-57 replay. These give the R526 one-pair cut to the length-40 suffix \(v\) at tag 10 and its mirror at tag 4, localized strict hits at \(\tau\) with \(|\log(R_w/R_{\rm trial})|<10^{-21}\), and rooted exclusions through depth 49. The inherited adjacent endpoints for \(R_{\rm trial}\) have numerators \(\texttt{TRIAL_RATIO_LOWER}\) and \(\texttt{TRIAL_RATIO_LOWER}+1\) over \(10^{80}\) in the vendored source. The original signed replay then checks the three-pair reduction and the ratio exclusions at depths 50–53. Complete inherited seven-block cuts apply at their own terminal tags. The present bound uses the inherited endpoint reduction and the signed tree, which suffice for arbitrary prefix length.

4. The exact bracket for \(\tau\) is \([a,b]\) in the following display and lies inside the analytic band \([46767/250000,3743/20000]\). Use the all-depth finite upper-strength exclusion on \([S,1]\), where \(S=0.187101096662163536144233935499481236628340844468618+6\times10^{-48}<b\). For a remaining strict hit at \(\eta>\tau\), use continuity and the inherited native derivative \(d\log H_w/de<-17/200\) along its eligible superlevel component in the band, where \(e=\eta/(2-\eta)\). This is a total derivative at the moving physical ratio for the eligible rooted words of depth at least 20 containing a center row. The surviving suffixes contain centers. The superlevel component then reaches \(\tau\) with strict excess.

~~~text
a = 0.1871010966621635361442339354994812366283408444686970436993084599703193
b = 0.187101096662163536144233935499481236628340844486726034276229843177192744057248
v = 2311322311322311322311322312312312132132
~~~

## Signed comparison

The inherited replay obtains the three tagged pairs and encloses every eligible strict hit at \(\tau\) in the ratio interval \(J\). Set
\[
 R_0=1.00155661247005355152590421080527037820301919654065,
 \qquad d=4.627\times10^{-29}+3.4\times10^{-42}.
\]
Every such hit has log ratio within \(4.627\times10^{-29}\) of the optimizer of \(C\), and that optimizer is within \(3.4\times10^{-42}\) in log ratio of \(R_0\). Since \(\exp(d)<1+2d\), the checker rounds \([R_0/(1+2d),R_0(1+2d)]\) outward to \(J\) on the \(10^{105}\) grid. All signed inequalities below hold uniformly on \([a,b]\times J\).

For each row, write \(x'=x+d_i(u)\) and \(u'=F_i(x,u)\) with \(u=(s^2,t,h)\). The maps and their partial derivatives are in the signed budget in this directory. Fix the terminal \(x\). Put \(K_i=dx_i/du_i\) along the matched path and let \(g_i\) be the derivative of the terminal log score with respect to \(u_i\) under this constraint. Differentiating \(x_{i+1}=x_i+d_i(u_i)\) and substituting \(dx_{i+1}=K_{i+1}du_{i+1}\) gives
\[
 K_i=\frac{K_{i+1}\partial_u F_i-\partial_u d_i}{1-K_{i+1}\partial_x F_i},
 \qquad g_i=g_{i+1}\left(\partial_u F_i+\partial_x F_i K_i\right).
\]
Start backward with \(K_n=0\) and \(g_n=(-1/(1-s_n^2),-2/(1+t_n),0)\). The checker propagates ratio boxes backward, intersects state boxes forward, and verifies positive denominators. Nonzero matched denominators justify the implicit derivative, with boundary values interpreted by continuity.

For two words or profiles sharing a suffix, enclose their states \(u_X,u_Y\) at the start of that suffix by allowing any older inlet in the invariant box. With the same terminal \(R\), the log score difference is
\[
 \log(H_Y/H_X)=\int_0^1 g_R((1-\lambda)u_X+\lambda u_Y)
                    (u_Y-u_X)\,d\lambda .
\]
The transverse rectangle in \((s^2,t,h)\) is convex and every point lifts to the signed box. An outward derivative enclosure on each integration cell bounds its integral by the cell length times its range. This gives a uniform signed comparison over every possible older inlet. It also applies to the infinite tails by matching and convergence, since their states on the retained finite portions are enclosed by the same invariant box.

| Profile | Period | Ending | Canonical loop tag | Canonical and mirror root access |
| --- | --- | --- | --- | --- |
| \(C\) | \(\texttt{31}\) | \(\texttt{13223113132}\,v\) | 0 | empty, \(\texttt{2}\) |
| \(D\) | \(\texttt{113223}\) | \(\texttt{113223113132}\,v\) | 9 | \(\texttt{111}\), \(\texttt{1112}\) |
| \(E\) | \(\texttt{31}\) | \(\texttt{1313223113223113223113223113132}\,v\) | 0 | empty, \(\texttt{2}\) |

The DFA checks give reachable repeatable loops and terminal tags 10 and 4 in both orientations. Hence \(H_D(\tau,R)\le T\) and \(H_E(\tau,R)\le T\). The signed checker uses 53 shared rows for \(D/C\) and 69 for \(E/D\). The lower log-gain numerators on the grid are \(215874573985257400978292857181070148657231\) and \(4467232088279302358763\), respectively.

## Arbitrary-depth coverage and bound

For each length-49 root suffix, subtract the uniform lower bound for \(\log(H_D/H_C)\) from the inherited \(C\)-relative upper. At each node, take the minimum of the inherited upper and the direct upper on \(\log(H_w/H_D)\) for that suffix. An upper at most zero excludes strict excess for every word ending in the suffix at its tag and with native ratio in \(J\). The inherited localization excludes strict excess at \(\tau\) outside \(J\).

A split tests the word that terminates there from physical root 0 in each accepted orientation, using its native Pauli ratio and score. For longer words the next row to the left is exactly one of \(1,2,3\). Each complete branch therefore ends at an excluded leaf or at a retained length-74 suffix, regardless of how long the earlier prefix is. The verifier checks these three children at every split, the absence of overlaps between leaves, and total mass \(3^{25}\) per canonical root by giving a leaf of length \(k\) mass \(3^{74-k}\). All 81 accepted split terminations miss \(J\) at their native ratios, 49 at tag 10 and 32 at tag 4.

| Canonical prepend to \(v\) | Excluded leaves | Splits | Retained length-74 leaves |
| --- | ---: | ---: | ---: |
| \(\texttt{213113132}\) | 3 | 1 | 0 |
| \(\texttt{123113132}\) | 5 | 2 | 0 |
| \(\texttt{223113132}\) | 99 | 78 | 58 |

For the retained leaves, the largest upper on \(\log(H_w/H_D)\) has numerator \(77786258982895371946397\) over \(10^{105}\). Subtract the lower numerator for \(\log(H_E/H_D)\) to obtain
\[
 U=\frac{73319026894616069587634}{10^{105}}<7.34\times10^{-83}.
\]
At a possible strict hit the endpoint log excess is at most \(U\), since \(H_E(\tau,R_w)\le T\). Curvature and the optimizer window also give the necessary conditions
\[
 0\le\log(T/H_E(\tau,R_w))<U,\qquad
 |\log(R_w/R_{*,E})| \le \sqrt{(20/3)\log(T/H_E(\tau,R_w))}
 < 2.213\times10^{-41}.
\]
Here \(R_{*,E}\) is the optimizer of the relevant orientation of \(E\).

For a strict hit at \(\eta>\tau\), the inherited derivative and \(de/d\eta=2/(2-\eta)^2\ge 2/(2-a)^2\) imply
\[
 0<\log(H_w(\eta)/T)
 \le U-\frac{17}{200}\frac{2}{(2-a)^2}(\eta-\tau).
\]
Taking the supremum preserves the weak upper bound \(U(2-a)^2/(2\cdot17/200)\). This exact rational is approximately \(1.417473483706389\times10^{-81}\) and is strictly below \(1.42\times10^{-81}\). Cofinal strict tail excess and fixed-strength finite approximation give \(\sigma\ge\tau\).

## Replay

From the experiments repository root, run with assertions enabled.

~~~sh
python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-signed-endpoint/tight_gap.py
~~~

The verifier calls the existing three-pair replay to reproduce the incoming
partition. Its report contains both comparator enclosures, the complete
signed cover of 246 nodes, all accepted split terminations, the frontier
with physical tags and the exact transport quotient. The report SHA-256
is 839827be782fb9acca00b8fcda316b52470c9fee778b5cf10eccbbb721eba23c.
[Three-pair replay](three-pair-gap.md)

## Open question

For accepted root-0 continuations of the 58 tagged suffix pairs, inside \(J\) and within \(2.213\times10^{-41}\) in log ratio of \(E\)'s optimizer, does \(H_w(\tau)\le T\) hold at every actual native ratio? Apply complete inherited seven-block cuts at their own tags where available. An endpoint excess in this family persists above \(\tau\) by continuity, and a universal endpoint exclusion gives \(\sigma=\tau\) by transport.
