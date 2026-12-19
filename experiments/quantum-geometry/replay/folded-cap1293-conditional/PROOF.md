# Conditional reverse-cylinder exclusion at paid cap 1293

Fix the registered deterministic nine-symbol controller, common supported public label, signed frame, assignment \(+1\), and precommitted larger-allowance instrument schedule. The instrument commits before each fresh fair basis draw. Each active observation, including erasure, costs one attempt. Pad to the paid horizon with observations from the prescribed schedule and freeze an original decision after it stops. Use the registered row hulls at every supported full raw history and rectangular pasting of attained rows. The two anchors \(u=72\) and \(v=83\) have the same suffix-law family for each hypothesis on the common padded horizon \(n=1291\). The first-record continuations 0 through 4 are free. Release both R137 conditional floors at \(51,u,v\). At the other 33 late two-record prefixes, retain both directed R137 lower endpoints minus \(1/6000000\). [Registration](../../folded-singlet-herald-transport.md) · [Accepted fold and parent bound](../folded-singlet-cap1293-prefix-free-parents.md)

Let \(A\) be worst null acceptance and \(B\) worst signal rejection on the good port, with subscript 0 for the root and \(u,v\) for the anchors. Write \(D=\{\text{accept at }u,\ \text{reject at }v\}\) and \(R=\{\text{reject at }u,\ \text{accept at }v\}\) as sets of padded suffix words. Assume \(D\subseteq E\), where every legal law under hypothesis \(H\) gives \(P_H(E)\le U_H\) for the available mass upper bounds. Also assume \(R_0=\bigcup_{z\in Z}[z]\subseteq R\) for a supplied prefix-free list \(Z\) of nonempty words over \(\{7,8\}\). Membership means that both indicated decisions hold throughout each listed cylinder. The list of words specifies the premise independently of whether a controller satisfying it has been exhibited.

## Inherited fold

Set
\[
\begin{aligned}
a&=809539/13750809539,& C(r)&=a+(1-a)r,&
t&=(1/100-a)/(1-a),\\
w&=510283/500000,& f&=9/500,& c&=wf=4592547/250000000,\\
G&=5673319286607/(2^{48}-1),&&&
\delta&=\frac{169844021295798240830391645237229081340729}
{70368744177663750000000000000000000000000000000}.
\end{aligned}
\]
The directed support bound is \(wA+B\ge G\) for a deterministic 1291-record test in the registered suffix model. The attained signal row \(S_0\) gives first-record reaches \(9/50\) at both 7 and 8. At the second record it assigns \(1/10\) to 2 and \(3/50\) to 3. The anchor signal weights are therefore \(f=9/500\) and \(g=27/2500\). Set \(T=f+g=18/625\), so \(T/f=8/5\). The attained weighted null reaches at 7 and 8 are \((9/50)w\) each. The second null row \(N_1\) has probabilities 0 and \(4/25\) at 2 and 3, giving anchor weights 0 and \(wT\).

The inherited checker adds the other directed contributions and \(TG\), then subtracts \((1+w)t\) to obtain \(\delta\). Leaving the original anchor risks in that fold gives
\[
wA_0+B_0\ \ge\ (1+w)t+\delta-TG+wT A_v+f B_u+g B_v. \tag{1}
\]
This step uses attained rows and the directed support and floor bounds for the original controller. The packed grid and the accepted replay pin the directed constants. [Inherited fold checker](../folded-singlet-cap1293-single-cylinder.py) · [Public fold replay](../folded-singlet-cap1293-single-cylinder.md#reproduce-from-public-inputs)

## Forward mass bounds

For fixed cylinders, start with value 1 at their prefix-free leaves and value 0 off the occupied tree. At each ancestor maximize the row dot product of its nine child bounds, over the null bank or the enclosing signal bank. Conditional on a full raw past, the next-symbol distribution lies in the relevant hull. The leaf bounds and backward induction therefore bound the probability at each compatible history. For a prefix-free capped parent \(p\), the \(k_p\) possible length-\(m_p\) descendant cylinders are disjoint and each has conditional mass at most \(q_H^{m_p}\) by repeated conditioning, where \(q_H\) is the largest entry of the corresponding bank. The leaf bound is then \(\min(1,k_p q_H^{m_p})\). [Accepted parent bound](../folded-singlet-cap1293-prefix-free-parents.md)

For the R261 profile the forward container includes \([1773]\) and optional tails below \(3776\) and \(3777\), of respective lengths two and three over \(\{1,2,5,6,7,8\}\). In each group one digit short of the end, allow one last digit when the first tail digit is 7 and two otherwise. Keep the heaviest one or two words per group according to its cap, then choose the heaviest \(K\) of those words for pooled cap \(K\). To see that this computes the exact signal capacity, use the attained row \(S_1\) at the root and at prefix \(177\), and \(S_2\) from prefix \(377\) along the optional branches. These rows attain all required signal column maxima jointly at the indicated prefixes. Columns 7 and 8 are constant along the intermediate steps. Each optional word therefore has mass bounded by \(S_1(3)(9/50)^2\) times the product of its \(S_2\) entries from the fourth digit onward, and the same pasted law attains all these bounds together with \(S_1(1)(9/50)^2 S_1(3)\) for \([1773]\). The ranking gives 77 available slots and \(U_S(77)=49569327/195312500000\). [Registered row literals](../folded-singlet-charged-nine-symbol-tolerance.py) · [Ranking and capacity replay](checker.py)

## Required reverse union and deterministic replacement

The columns for digits 7 and 8 both equal \(q=9/50\) in every registered row for either hypothesis. Iteration of conditional probabilities at full raw histories gives \(P_H([z])=q^{|z|}\) for every legal law. The cylinders are disjoint by prefix-freeness, so their union has the same mass \(\eta=\sum_{z\in Z}q^{|z|}\) under each law of either hypothesis.

Choose a single integer \(h\) with \(0\le h\le n-\max_{z\in Z}|z|\) for nonempty \(Z\). On a match with \(z\), use the same deterministic score test at both anchors for the next \(h\) paid records. It adds \(+1\) on 0, \(-1\) on 1, and zero otherwise, and accepts at scores at least a fixed integer threshold. On paths without a match keep the original frozen decision. This defines deterministic decisions on the common padded records. It can be evaluated within the cap using the prescribed schedule, since every replacement branch uses at most \(2+|z|+h\) paid records before its new decision. The original frozen decision can be stored as a fallback while checking the prefix, including on paths whose original decision came before the match. For an empty list, take the modified tests to be the originals and set their credit to zero.

Let \(M=10^{12}\), let \(d\) be the score deficit to the threshold, and put \(X_0(d)=M\mathbf{1}_{d\le 0}\) for null acceptance or \(M\mathbf{1}_{d>0}\) for signal rejection. For a bank \(K_H\) of probability rows use
\[
X_j(d)=\left\lceil
\max_{r\in K_H}\big(r_0 X_{j-1}(d-1)+(1-r_0-r_1)X_{j-1}(d)+r_1X_{j-1}(d+1)\big)
\right\rceil .
\]
Induction conditions on the next record at every supported full raw history. Each continuation is bounded by its indicated child value even when subsequent law choices depend on the full raw history, including records that score zero. Convexity of the hull bound and upward rounding thus give uniform upper risks \(\bar A,\bar B\) by dividing the two banks' values by \(M\). The checker minimizes \(w\bar A+\bar B\) among the integer thresholds, including the constant decisions. For \(h=1284\) it selects threshold 31 and gets
\[
\bar A=30652413611/10^{12},\qquad
\bar B=31196894583/10^{12},\qquad
\gamma=1+(T/f)(w-w\bar A-\bar B)=791543147133838087/312500000000000000.
\]

## Risk comparison and charging

Write \(A',B'\) for the risks of the modified suffix decisions. Under every null law, the original decision at \(v\) accepts on all of \(R_0\), while the new one accepts there with probability at most \(\eta\bar A\). Under every signal law, the original decision at \(u\) rejects on \(R_0\) and the one at \(v\) accepts there. The replacement rejects there with probability at most \(\eta\bar B\). The differences off \(R_0\) are zero. Taking the respective suprema gives
\[
A_v\ge A'_v+\eta(1-\bar A),\qquad
B_u\ge B'_u+\eta(1-\bar B),\qquad
B_v\ge B'_v-\eta\bar B.
\]
The modified decisions agree throughout \(R_0\), so their forward disagreement is contained in \(E\). Under any common signal law the difference of their rejection probabilities at \(v\) and \(u\) is at most \(P_S(E)\le U_S\). Taking the supremum of the rejection probability at \(v\) bounded by the rejection probability at \(u\) plus \(U_S\) gives \(B'_v-B'_u\le U_S\). The support bound at the modified \(v\) yields
\[
wT A'_v+f B'_u+g B'_v=T(wA'_v+B'_v)-f(B'_v-B'_u)\ge TG-fU_S.
\]
Inserting the three risk comparisons into (1) gives
\(wA_0+B_0\ge (1+w)t+\delta-f(U_S-\gamma\eta)\).

When \(U_N\) is available, the original acceptance-indicator difference at \(u,v\) is also at most \(\mathbf{1}_E\), giving \(A_u-A_v\le U_N\) on the common null family after taking suprema. In (1) split the anchor term as \(f(wA_u+B_u)+g(wA_v+B_v)-wf(A_u-A_v)\) and use the support bound at both originals. This gives \(wA_0+B_0\ge (1+w)t+\delta-cU_N\). With \(L\) the smaller available weighted loss bound, the premise \(C(A_0)\le1/100\) implies \(A_0\le t\), so \(B_0\ge t+\delta-L\). The no-call has unit loss and zero paid attempts. Charging once at the root yields
\[
C(B_0)\ge 1/100+(1-a)(\delta-L).
\]

For \(K=77\) and eight depth-seven cylinders, the signal loss uses \(\eta=8(9/50)^7\). The resulting exact charged miss floor is
\[
\frac{193526955914833208354339629887555740922298967611}{19352543973713388084690225000000000000000000000000}
> \frac1{100}.
\]
Any controller whose reverse disagreement contains at least eight such cylinders admits a choice of eight. With seven, the same bound leaves feasibility open even at the ideal zero-error credit \(\gamma=1+(T/f)w\). Forward containment, reverse membership, the retained floors and the fixed model are premises. Unrestricted cap-1293 feasibility remains open. [Exact cases](exact.json) · [Independent weighted-fold comparison](baselines/unequal-weights.json)
