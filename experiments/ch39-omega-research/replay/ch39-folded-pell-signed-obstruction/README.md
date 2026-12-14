# Whole-word extension obstruction below the Pell threshold

In the fixed native Pell model for Trureturing chapter 39, Book #8453, the chronological word

~~~text
1233331111111132311322311322311322312312312132132
~~~

has depth 49 and runs from tag 0 to tag 10. Its rooted squared score \(Q_w\) satisfies \(T-10^{-9}<Q_w<T-9\cdot10^{-10}\), where \(T=196/25\). At the rooted terminal ratio \(R_w\), every admissible full backward extension ending in all 49 rows has strictly lower squared score. The class is nonempty. A left-infinite string of row 3 follows the reachable \(9\leftrightarrow14\) cycle, and the word sends inlet tag 14 to tag 10.

## Model and strength range

Use the definite-sheet seed \((2,1,1,-2)\), all 64 native J.5 addresses, one common \(c=1-\eta\) per chronological word, pinching followed by normalized squaring, and the fixed sheet-blind readout \(ZZ+ZX+XZ-XX\). The DFA starts at 0 and accepts \(0,2,4,10\). The possible end tags of this word from all 16 inlet tags are \(10,14\), so every accepted extension ends at tag 10. The native inlet is \((R,s,t,h)=(3/4,0,0,0)\). The pure guide starts with \((s,t,h)=0\) and chooses a positive inlet ratio to hit the specified terminal \(R\). Its value at \(R_w\) is \(Q_w\). The tag-10 squared arm is \(H=4(1+R)^2(1-s^2)/((1+R^2)(1+t)^2)\). The other absolute score forms are at most 2. [Native language](../ch39-folded-pell-native-language.md)

The bounds hold on the entire closed strength interval below. The refined replay of experiment #3783 places the full accepted depth-tail crossing \(\tau\) in its interior, where the optimized tail squared score is \(T\). [Refined tail replay](../ch39-folded-pell-global-tail/README.md)

~~~text
0.187101096662163536144233935499481236628340844468618
0.187101096662163536144233935499481236628346385448
~~~

The certificate uses the landed signed invariant box \(|s|\le1/4,\ 0\le t\le137/10000,\ |h|\le137/10000\) and row bound \(3/5\le Z\le(101/100)^2\). Fixed-terminal matching in \((s,t,h)\) uses \((\alpha,\beta,\gamma,q)=(16/25,4/25,11/100,7/10)\). All-tag closure realizes each admissible backward itinerary at every positive ratio with its suffix and tag and gives continuity in the itinerary and ratio. For endings \(132\) or \(231\), the optimizer lies in \((1.00125,1.00193)\), and \(f=\log H\) satisfies \(-3/4\le f''\le-3/10\) in \(\log R\) for \(R\in[3/4,4/3]\). The guide/profile squared-score error is at most \(5(5/8)^{n_{\rm side}}(17/40)^{n_3}\) at the same ratio. [Fixed retention](../ch39-folded-pell-fixed-retention.md) · [All-tag closure](../ch39-folded-pell-all-tags-closure.md) · [Profile curvature](../ch39-folded-pell-profile-curvature.md) · [Tail replay](../ch39-folded-pell-global-tail/README.md)

## Exact signed comparison

Write \(u=(k,t,h)\) with \(k=s^2\). Backward ratio and forward state enclosures put the whole-word inlet ratio in \((0.74,0.76)\). An extension inlet is the image of an immediate predecessor, including for an infinite history by fixed-strength approximation and passage to a convergent subsequence at the cut. With \(P=R^2/(1+R^2)\), \(Y=(1-k)PD^2\) and \(Z=(1-k)((1-P)A^2+PD^2)\), the row map sends \(R'=RD/A\), \(k'=((1-Z)/(1+Z))^2\), \(t'=(J^2+G^2Y)/(1+Z)\), \(h'=\sigma JG\). Here \(A,D,J,G\) are the side and center factors in the replay. The predecessor identity \(Y/Z=R'^2/(1+R'^2)>1/3\), AM–GM and \(16Z/3>(1+Z)^2\) give \(|h'|\le2t'\). A side predecessor gives \(t'>1/400\). A center predecessor gives \(Z\le8/9\) and \(k'\ge1/289\). Thus the extension inlet has \(k+t\ge1/400\).

Rematch the terminal ratio along the straight transverse segment from zero to the extension inlet. The replay bounds the fixed-terminal gradient \(g=\partial_{u_{\rm in}}\log H\) along this segment using outward integer intervals on the \(10^{-100}\) grid. For a row \(u'=F(x,u),\ x'=x+d(u)\) with \(x=\log R\), write \(du=S\,dx+U\,du_{\rm in}\). Starting at \(S=0,U=I\), propagate \(S'=(F_x+F_u S)/(1+d_uS)\) and \(U'=(F_u-S'd_u)U\) with positive denominators. The terminal covector in \(u\) is \((-1/(1-k),-2/(1+t),0)\).

In units of \(10^{-60}\), the three upper bounds for \(g_k,\ g_t+2g_h,\ g_t-2g_h\) at \(R_w\) are \((-35359,-28708,-4716)\). Their maximum over the eight closed ratio cells in \([1.00125,1.00193]\) is \(-3071\). Because \(u=(k,A_0+B_0,2(A_0-B_0))\) for \(A_0,B_0\ge0\) and \(k+A_0+B_0\ge1/400\), integration bounds \(\log(H_{\rm extension}/H_{\rm guide})\) above by \(-(4716/400)10^{-60}\) at \(R_w\) and by \(-(3071/400)10^{-60}\) throughout the window. The whole-word itinerary space is compact. Continuity and the common optimizer window yield an attained cylinder maximum strictly below the guide maximum. [Exact inputs and bounds](fixture.json)

The optimized guide is itself below \(T-10^{-41}\) throughout the strength interval. At its optimizer a different tag-10 history exceeds its squared score by more than \(6\cdot10^{-42}\). That history repeats \(123123\) at tag 6 before the suffix in the fixture. These two bounds use the landed curvature and weighted error with a 221-row guide for the different history. [Exact replay](verify.py)

## Replay and provenance

Run the standard-library replay with Python 3.10 or later from the experiments repository root. The script also works by path from another directory and checks its output against the adjacent fixture.

~~~bash
python3 -IB experiments/ch39-omega-research/replay/ch39-folded-pell-signed-obstruction/verify.py
~~~

Both original replays reproduced their reference output byte for byte. Run each command in its original seat work target.

R524 seat 1, flight 6b1f3de4fa512fb07a48218d, attempt 1. The reference SHA-256 is 51578f8fb26010a8e4aee77a2432bfef4006bf870a9cc8ac4f7d403f922d373f.

~~~bash
set -o pipefail
python3 -B check_signed.py | cmp - signed-check.json
~~~

R525 seat 4, flight 6b1f4282c2e25db6d09fe8bb, attempt 1. The reference SHA-256 is 2bca02266e8331678df02f3a401232afa46468012b41234710e7d9f51f83a625.

~~~bash
set -o pipefail
python3 -B verify_obstruction.py | cmp - raw-verification.json
~~~

The R524 replay uses a backward adjoint. The portable replay preserves the R525 forward differential and both rooted-score calculations, in chart and homogeneous Pauli coordinates. Its fixture keeps the witness and its tagged length-38 suffix pair from the #3783 cover.

## Open endpoint

The R524 endpoint reduction uses the finite exclusions through depth 43 in the comparison bracket and for all words at and above the global finite upper endpoint. It also uses the negative moving-ratio slope at native threshold contacts. Under that reduction, equality of the finite strict-excess supremum with \(\tau\) requires \(Q_v(R_v)\le T\) at \(\tau\) for the remaining rooted words of depth at least 44 in the 33 tagged length-38 mirror pairs, with any further certified pruning applied. For the best whole-word extension score \(C_v(R_v)\) at the native ratio, the exact requirement is

\[
\log\!\frac{Q_v(R_v)}{C_v(R_v)}
\le \log\!\frac{T}{C_v(R_v)}.
\]

The positive threshold margin can absorb a signed shortfall. The witness rules out requiring a nonpositive left-hand side throughout the original 33-pair domain. Dominance for actual threshold contenders, or using the larger same-ratio envelope of other histories, remains open in general.
