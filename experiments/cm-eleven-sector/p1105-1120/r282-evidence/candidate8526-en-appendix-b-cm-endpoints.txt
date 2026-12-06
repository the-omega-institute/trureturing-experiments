# I.4.1.1 Exact Endpoints for Complete Eleven-Sector Matching Blocks

This table preserves the original Gamma lower endpoint $L_p$ and arithmetic norm upper endpoint $C_p$ for every complete matching block with $2\le p\le1104$, including the complete rounding-error-row improvements at $p=2,3$, the Hermitian diagonal refinement for $785\le p\le848$, and the complete residue rows for $849\le p\le864$, and the least integer residue ceilings for $865\le p\le880$, the sign-guarded quartic norm test for $881\le p\le896$, complete chord residue rows with staged square roots for $897\le p\le912$, and positive-diagonal weighted Schur bounds for $913\le p\le928$, and exact shifted-weight updates for $929\le p\le944$, and two exact Schur updates for $945\le p\le960$, and the original unweighted target test for $961\le p\le1104$. Every number is an exact rational. These are manual integer certificates, not Lean verification.

Each block has dimension $5632$, retaining the length-ten interval, all $322$ signed arithmetic terms, three primitive corrections, zero extension at both endpoints and ordered matrix products. Each $L_p$ retains the complete positive Gamma head and logarithmic tail; each $C_p$ uses complete rounded fourth-power row bounds and neighboring integer-square comparisons. See the [complete mixed lower bounds](appendix-b-cm-five-sector.md) for the proof, integer-width conditions and weighted form domain.

Complete reproduction sources and original integer receipts are grouped by carrier: [$2\le p\le16$](https://gist.github.com/AlyciaBHZ/affc3027a4f1adfaee0cb596818317ec/4444c16640768148087f654e5c5aabc6244e0e65), [$17\le p\le32$](https://gist.github.com/AlyciaBHZ/a992b751a82c12f81b294520f0711547/91d328f5063b6faa648eedbdcc9b7dafb7ba3d1b), [$33\le p\le48$](https://gist.github.com/AlyciaBHZ/3835faa11ef166b5656a35d404bda0c9/50cffbdefb5f1f8bf005c89aa10d4cf3d98f98a9), [$49\le p\le64$](https://gist.github.com/AlyciaBHZ/0ec6976ba90d7f9a663b6a12279c9eba/cb04d785c068dde0e7657774f92eb18ec7a68b6d), [$65\le p\le80$](https://gist.github.com/AlyciaBHZ/5e4160a172406dccd9e4a9831ab9db9c/55b8d7fef2f7451adb439f94959366534c8e5723), [$81\le p\le96$](https://gist.github.com/AlyciaBHZ/a111dd58bbb62811aeb94d671d85e528/a6f60608e0bcd65f905e78e5b05d6f98447b2778), [$97\le p\le112$](https://gist.github.com/AlyciaBHZ/40488b0add18c373b90f899f2a25443a/97c775c755098505a12a86737e74b66753fe61f6), [$113\le p\le128$](https://gist.github.com/AlyciaBHZ/1c2dbd13c395eae50c716aaacf0fb944/01dbf574883e0f84877bc092b7b9525069294144), [$129\le p\le144$](https://gist.github.com/AlyciaBHZ/ff394ce1af433fd698548addbe449d01/d6e0eb9780099598b62f41ebe831e38226285a6d), [$145\le p\le160$](https://gist.github.com/AlyciaBHZ/c34f2eef1b38f209c98c71629280d79a/4140c6d325e2ef6d6f997fbd106e066f7157354c), [$161\le p\le176$](https://gist.github.com/AlyciaBHZ/fba47ae7508c739bb52ff857380a22d2/e2c9b99f963fa1d4baaf4630e82f0c05b45e6e44), [$177\le p\le192$](https://gist.github.com/AlyciaBHZ/9e9fa2b69ccb299a7087d54b4367b33c/ce6813d8ac72dfdaa584e696e1abcf93e4a43a7c), [$193\le p\le208$](https://gist.github.com/AlyciaBHZ/744e1dd191a4a98a1b660006107f155a/042f791ede17dc37f6747add13b321fe81bb0490), [$209\le p\le224$](https://gist.github.com/AlyciaBHZ/c82a6f8066fc92e28275ac26b6aa9d35/4a76b99b49d82d468085addf7933807080cdb316), [$225\le p\le240$](https://gist.github.com/AlyciaBHZ/fec575fd37b700576e7b8215a9bedbd6/f882861cc7764ff079c0cc3f7e5ca921ba1a841a), [$241\le p\le256$](https://gist.github.com/AlyciaBHZ/ff9036448c693ea5e4bcb868c327d08f/b5531587746900cbcbf88ad67cf53562e648b39d), [$257\le p\le272$](https://gist.github.com/AlyciaBHZ/8b1e23e7777eee10e950bf8d9372fe47/174bc4ac6de86aa0bc684926a2e1482a57fd6d42), [$273\le p\le288$](https://gist.github.com/AlyciaBHZ/f29ce16da437ac52d9d9cd09747b7ef2/73eea5f2577cdb5185756c5b462b86e68ef9f7dd), [$289\le p\le304$](https://gist.github.com/AlyciaBHZ/b7607e40420e2045394a6ddc3322690d/ac15a2d677490d7e49726c7211db683ab305f56c), [$305\le p\le320$](https://gist.github.com/AlyciaBHZ/b765116b3ced32bfdc6c75c80c6df3f9/42aa2729f5d95605f0420d9b85d7130fed29ea97), [$321\le p\le336$](https://gist.github.com/AlyciaBHZ/649954b2af2c9a1bc5a6f21b9baaff67/526764df115ba9bf70dfede5a653a40fc857c6ac), [$337\le p\le352$](https://gist.github.com/AlyciaBHZ/228190a0c57013cd0767e27292c5cbf8/9f9e84314d50fe3c432ae21f672708f1480ad109), [$353\le p\le368$](https://gist.github.com/AlyciaBHZ/7c5b9c3ba6578b6cf889cc5dee6c9cde/155805ed88239e814f0a1c491d2c57db851ec3c2), [$369\le p\le384$](https://gist.github.com/AlyciaBHZ/6acd63d5579166fd84b167f11a077b69/0c52d9bd679e14321afe216f3d16784d85c742c4), [$385\le p\le400$](https://gist.github.com/AlyciaBHZ/e10eba95547f96cbfb8a1efb82a1cf03/c0171fa0a02aae2ff04739b18f216e2cdcbdedb1), [$401\le p\le416$](https://gist.github.com/AlyciaBHZ/4dbde860b9044298bfff705e32df881a/bbc060a679c0a574beb423e233b8bd4535a3d515), [$417\le p\le432$](https://github.com/the-omega-institute/trureturing-experiments/tree/1f4d6299483e826653e812c4db8fc459db914657/experiments/cm-eleven-sector/p417-432), [$433\le p\le448$](https://github.com/the-omega-institute/trureturing-experiments/tree/5be397eaea9de553ff103939efe82616fbd51e15/experiments/cm-eleven-sector/p433-448), [$449\le p\le464$](https://github.com/the-omega-institute/trureturing-experiments/tree/4b1e14b621bd642fde90b0441b983dd2840cf9e3/experiments/cm-eleven-sector/p449-464), [$465\le p\le480$](https://github.com/the-omega-institute/trureturing-experiments/tree/2ff43cffcda0feafa85c3b6190853ecf37f886b6/experiments/cm-eleven-sector/p465-480), [$481\le p\le496$](https://github.com/the-omega-institute/trureturing-experiments/tree/510d7ce06385eb6abd389c0e7bf7c48287b441cf/experiments/cm-eleven-sector/p481-496), [$497\le p\le512$](https://github.com/the-omega-institute/trureturing-experiments/tree/a614df5de21c50c7abd17a4301bd8020dffee2a4/experiments/cm-eleven-sector/p497-512), [$513\le p\le528$](https://github.com/the-omega-institute/trureturing-experiments/tree/5b487e170ae6b47e32e54e0dd27eb880102419b9/experiments/cm-eleven-sector/p513-528), [$529\le p\le544$](https://github.com/the-omega-institute/trureturing-experiments/tree/195b077fbed9700bbe1d4c234c5dd87acfce9364/experiments/cm-eleven-sector/p529-544), [$545\le p\le560$](https://github.com/the-omega-institute/trureturing-experiments/tree/0a5c623b16545d0e562695f56df4a1596f15a7fb/experiments/cm-eleven-sector/p545-560), [$561\le p\le576$](https://github.com/the-omega-institute/trureturing-experiments/tree/4990fe46b578a7cc80976515bf529ca64cde2070/experiments/cm-eleven-sector/p561-576), [$577\le p\le592$](https://github.com/the-omega-institute/trureturing-experiments/tree/60c4b7eff057a8d615719f39f3f6054c7d79ffb8/experiments/cm-eleven-sector/p577-592), [$593\le p\le608$](https://github.com/the-omega-institute/trureturing-experiments/tree/f37ccd55d1e27d9ecc87d5944c0e289947e041a2/experiments/cm-eleven-sector/p593-608), [$609\le p\le624$](https://github.com/the-omega-institute/trureturing-experiments/tree/6515efba8f4e2aad1a13abc030141d5fb6526ac6/experiments/cm-eleven-sector/p609-624), [$625\le p\le640$](https://github.com/the-omega-institute/trureturing-experiments/tree/2f5826925c05146919bea15354d629b079a8e48c/experiments/cm-eleven-sector/p625-640), [$641\le p\le656$](https://github.com/the-omega-institute/trureturing-experiments/tree/146ebc3fa5ec36d31b4aed6010f36a22ec6a982e/experiments/cm-eleven-sector/p641-656), [$657\le p\le672$](https://github.com/the-omega-institute/trureturing-experiments/tree/46b223ee4eedf2f4581015c303c0a2c6bd3e7ba1/experiments/cm-eleven-sector/p657-672), [$673\le p\le688$](https://github.com/the-omega-institute/trureturing-experiments/tree/05460ef93987ebb254334e7306e01fdad547ca3a/experiments/cm-eleven-sector/p673-688), [$689\le p\le704$](https://github.com/the-omega-institute/trureturing-experiments/tree/f0912bcb5cf362f02e09c90dc2a6e322763ed6f0/experiments/cm-eleven-sector/p689-704), [$705\le p\le720$](https://github.com/the-omega-institute/trureturing-experiments/tree/10c43ef8444a54eba5da8d809409c2280113d5e5/experiments/cm-eleven-sector/p705-720), [$721\le p\le736$](https://github.com/the-omega-institute/trureturing-experiments/tree/ba815a617f8410f8b844834f0738108c453cee0a/experiments/cm-eleven-sector/p721-736), [$737\le p\le752$](https://github.com/the-omega-institute/trureturing-experiments/tree/0e1f9eee0500cdb6639636ff8212148b019f0653/experiments/cm-eleven-sector/p737-752), [$753\le p\le768$](https://github.com/the-omega-institute/trureturing-experiments/tree/1cbe3d263582abbcf17f0611e2371dee09a15981/experiments/cm-eleven-sector/p753-768), [$769\le p\le784$](https://github.com/the-omega-institute/trureturing-experiments/tree/f964039cb304157bec7f1b6c92d77936810bdcd1/experiments/cm-eleven-sector/p769-784), [$785\le p\le800$](https://github.com/the-omega-institute/trureturing-experiments/tree/a22cdee903c5b53fbf3658481ee6989c30c612c9/experiments/cm-eleven-sector/p785-800), [$801\le p\le816$](https://github.com/the-omega-institute/trureturing-experiments/tree/fb79aa1d26543b1fd59fc532b4acf314868441ea/experiments/cm-eleven-sector/p801-816), [$817\le p\le832$](https://github.com/the-omega-institute/trureturing-experiments/tree/16e0baa72b44d7ce24e13ca78b8e223817dd7406/experiments/cm-eleven-sector/p817-832), [$833\le p\le848$](https://github.com/the-omega-institute/trureturing-experiments/tree/d587258882096b37006282057739d08e326fe7c9/experiments/cm-eleven-sector/p833-848), [$849\le p\le864$](https://github.com/the-omega-institute/trureturing-experiments/tree/8c75224b7b13daf80e86973101815b3b50d0eec4/experiments/cm-eleven-sector/p849-864), [$865\le p\le880$](https://github.com/the-omega-institute/trureturing-experiments/tree/6af8312196a47709d0feab2b45141ad6bf33b706/experiments/cm-eleven-sector/p865-880), [$881\le p\le896$](https://github.com/the-omega-institute/trureturing-experiments/tree/73534af805958a4ec83d09460d5016ec3e52fea2/experiments/cm-eleven-sector/p881-896), [$897\le p\le912$](https://github.com/the-omega-institute/trureturing-experiments/tree/04fc2ed8192362bb0bbab5e6b7945fff098d312b/experiments/cm-eleven-sector/p897-912), [$913\le p\le928$](https://github.com/the-omega-institute/trureturing-experiments/tree/554995f5dbe4498fb8f17391420a39dee00036e3/experiments/cm-eleven-sector/p913-928), [exact update sources and receipts for $929\le p\le944$](https://gist.github.com/AlyciaBHZ/2550e5c4f93593458562d875555acea4/8a9697cab5783091e814f235375f97add6a8403d), [two-update sources and original receipts for $945\le p\le960$](https://gist.github.com/AlyciaBHZ/9cbb6b390bc9510880d168579b881c18/630baf9e4734ae9a793742a2b9a21d9862c12bac), [original unweighted target sources and receipts for $961\le p\le976$](https://github.com/the-omega-institute/trureturing-experiments/tree/c4452bc580c5995470607e7ef5c8a6cc16b1942c/experiments/cm-eleven-sector/p961-976). The table lists exact rational endpoints from left to right; $C_p$ bounds $\|V^{pp}\|$, [$1009\le p\le1024$](https://github.com/the-omega-institute/trureturing-experiments/tree/ce0ab94084f1522993e0ec0d7a92591fef265265/experiments/cm-eleven-sector/p1009-1024). [$1025\le p\le1040$](https://github.com/the-omega-institute/trureturing-experiments/tree/a53bf032932cd5a5c106ea2a25a2e5368fe69986/experiments/cm-eleven-sector/p1025-1040).

**The weak boundary of a strict matching target.** Put $D=2^{20}$, $P=2^{28}$, $\delta_{11}=58443/524288$ and $T_0=2057305236341/409600000000$. Retain the complete residue-row bound $H_p$ and complete fourth-power majorant $B_0$, and define

$$
\begin{aligned}
\xi&=D(L_p/2-\delta_{11}-T_0),\qquad K=\lceil\xi\rceil-1,\\
d_j&=2j^2-H_p,\qquad
\mathcal A(j):=[d_j\ge0\ \land\ d_j^2\ge2B_0P^2].
\end{aligned}
$$

Take the least nonnegative integer satisfying $\mathcal A(k_p)$. The predicate is eventually true and is monotone in nonnegative integers $j$ once $d_j\ge0$. The preceding Hermitian norm argument gives $C_p=k_p/D+\delta_{11}$, so for $K\ge0$ the exact equivalence is

$$
L_p/2-C_p>T_0
\quad\Longleftrightarrow\quad k_p<\xi
\quad\Longleftrightarrow\quad k_p\le K
\quad\Longleftrightarrow\quad d_K\ge0\ \land\ d_K^2\ge2B_0P^2.
$$

The last step uses leastness and monotonicity; the sign condition before squaring is essential. This characterizes the endpoint supplied by this unweighted bound, rather than the true operator norm. Equality in the row threshold can retain a strict matching margin: in the scalar example $D=E=P=1$, $Q=R=1$, $H=0$, $B_0=2$, $L=4$ and $\delta=T_0=0$, we have $\xi=2$, $K=k=1$ and $d_K^2=2B_0P^2=4$, yet $L/2-C=1>0$. This is an abstract boundary example, not an actual CM block; strict row slack is sufficient rather than necessary.

At $p=961$, the original parameters are $B_0=414875680011$, $H_p=2337268129881$, $k_p=11109838$, while the target integer is $K=17185443$. The [original sources, complete row receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/c4452bc580c5995470607e7ef5c8a6cc16b1942c/experiments/cm-eleven-sector/p961-976) preserve all $90112$ target-row comparisons and production of $253800448$ upper-triangle entries, with arbitrary-precision direct samples of $9680$ first-square and $80$ fourth-power entries. These samples are not an independent complete replay. All sixteen first-square bounds miss the same target; all original fourth-power bounds reach it. This proves neither optimality of the unweighted supplier nor redundancy of the earlier stronger weighted certificates. The positive Gamma head, complete logarithmic tail, independent fifty-term enclosure with explicit remainder, all signed arithmetic terms, both endpoints, product order and integer-width guards remain intact. This is a manual certificate (`ARGUED`), without Lean verification.

All sixteen actual blocks $977\le p\le992$ have $d_K>0$, and every scalar row satisfies $2P^2\sum_j u_{ij}<d_K^2$. The original unweighted test already passes with $m=1$ and weight $\mathbf1$, without weight refinement. At $p=992$, the parameters are $B_0=444941528005$, $H_p=2340925554160$, $k_p=11304110$ and $K=17218734$. The [original sources, complete row receipts and exact reconciliation](https://github.com/the-omega-institute/trureturing-experiments/tree/79e25389cdbcfb5a363d9a4abdf0cefc0d09341f/experiments/cm-eleven-sector/p977-992) preserve all $90112$ target-row comparisons, production of $253800448$ upper-triangle entries and independent arbitrary-precision samples of $9680$ first-square and $80$ fourth-power entries; these samples are not an independent complete numerical replay. Every first-square bound misses the same target; this proves neither optimality of the unweighted bound nor redundancy of the earlier stronger weighted certificates. Full Gamma tails, independent enclosures with explicit remainders, signed terms, both finite endpoints, ordered products and integer-width guards are retained. This is a manual derivation (`ARGUED`), without Lean verification. [original unweighted target sources and receipts for $993\le p\le1008$](https://github.com/the-omega-institute/trureturing-experiments/tree/9f03ec9939bbdbeee8c2da878537b490dad97a2f/experiments/cm-eleven-sector/p993-1008).

**Compare the rational target directly.** The integer-root test can avoid its final integer rounding. Retain the same Hermitian decomposition, $B_0,H_p\ge0$, $D,P>0$ and coefficient error, and define the unrounded supplier root. For any rational number $r=a/c$, the following criteria are exact:

$$
\begin{aligned}
\alpha_p&=\sqrt{\frac{H_p+\sqrt{2B_0P^2}}2},\qquad
\|Q_p\|\le\alpha_p/D,\\
r&=a/c,\quad c>0,\qquad Z=2a^2-H_pc^2,\\
\alpha_p<r&\quad\Longleftrightarrow\quad
a>0\ \land\ Z>0\ \land\ Z^2>2B_0P^2c^4,\\
\alpha_p\le r&\quad\Longleftrightarrow\quad
a\ge0\ \land\ Z\ge0\ \land\ Z^2\ge2B_0P^2c^4.
\end{aligned}
$$

Since $\alpha_p\ge0$, strict comparison first requires $r>0$. Comparing nonnegative squares, $\alpha_p<r$ is equivalent to $\sqrt{2B_0P^2}<2r^2-H_p$; the right side must be positive. A second comparison of nonnegative squares and multiplication by the positive denominator $c^4$ gives the first criterion. The same two steps with nonnegative signs preserve equality and give the weak criterion; $a=0$ is admitted exactly when $B_0=H_p=0$. A negative sign branch cannot be admitted merely because its square is large. For the complete row maximum $B_0=\max_i\sum_j u_{ij}$, the last comparison is equivalent to checking every complete row. These large integers use arbitrary precision, independently of the native matrix-product width guards.

Take $r=D(L_p/2-\delta_{11}-T_0)$. The strict criterion exactly characterizes the unrounded endpoint $L_p/2-\delta_{11}-\alpha_p/D>T_0$. The weak criterion gives only the numerical endpoint $\ge T_0$; actual CM blocks separately satisfy the complete Gamma bound $\tau_0(pT)>L_p$, so the true matching-block margin is still strictly above $T_0$. This does not make the numerical endpoint itself strictly above $T_0$. For example, $D=P=1$, $Q=R=[1]$, $B_0=2$, $H_p=0$ and $r=1$ give $\alpha_p=r$: the strict criterion rejects and the weak one accepts. These criteria characterize the supplier; rejection neither refutes the true operator-norm target nor supplies a negative vector. Complete Gamma tails, crossings and the form domain retain their separate obligations.

The original integer criterion is equivalent to $\lceil\alpha_p\rceil<r$, which implies the direct strict criterion; the converse fails. A Gaussian-integer example retaining the original decomposition has $D=P=E=1$, $Q=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)$, $R=Q^2=2I$, $H_p=0$, $B_0=8$ and $r=3/2$, so $\alpha_p=\sqrt2$. The integer target $K=1$ rejects, whereas $a=3,c=2,Z=18$ gives $324>256$ and the direct criterion accepts. Every previously accepted certificate remains valid. For the actual blocks $1009\le p\le1024$, both criteria pass all $90112$ rows; no additional block is rescued here, and no improvement to the norm supplier or running time is claimed.

Accumulation uses signed $128$-bit integers. Before conversion, check $0<a_i+w_i<2^{62}$ coordinatewise and $B_0\max_i v_i<2^{126}$ for every nonnegative partial sum; integer row ceilings must remain below $2^{61}$. An independent computation reconstructs all $90112$ initial weights from complete saved matrices, then every row of $a,v,\mathsf Uv$ from the full majorant. Split $v$ into four $16$-bit limbs, check $B_0(2^{16}-1)<2^{63}$ for each, and recombine using arbitrary-precision integers. Separate direct products check $9680$ first-square and $80$ fourth-power entries, covering both endpoints. The [original sources, full row receipts and exact acceptance](https://gist.github.com/AlyciaBHZ/2550e5c4f93593458562d875555acea4/8a9697cab5783091e814f235375f97add6a8403d) distinguish production of all $253800448$ upper-triangle entries, complete row-action replay and independent product samples; the latter two are not a second complete fourth-power replay. Every Gamma endpoint retains the positive head, complete logarithmic tail and an independent enclosure with explicit remainder. This is a manual certificate (`ARGUED`), without Lean verification.

The second updated positive integer weights and row actions require at most $92$ and $130$ bits respectively, so signed $128$-bit accumulation is insufficient. Expand each weight into nonnegative $16$-bit digits, check $B_0(2^{16}-1)<2^{63}$ before each limb dot product, and recombine exactly with arbitrary-precision integers. Neither weight update uses componentwise scaling or rounding; the earlier one-update $2^{62}$ and $2^{126}$ guards remain. Reconstruct all $90112$ second weights and row actions from the complete majorant, and directly check another $192$ complete row actions with arbitrary-precision integers. The [original sources and acceptance receipts](https://gist.github.com/AlyciaBHZ/9cbb6b390bc9510880d168579b881c18/630baf9e4734ae9a793742a2b9a21d9862c12bac) preserve production of all $253800448$ upper-triangle entries, complete row-action reconstruction and direct samples of $9680$ first-square and $80$ fourth-power entries. These are not a second complete fourth-power replay. Every Gamma endpoint retains the positive head, complete logarithmic tail and an independent enclosure with explicit remainder. This is a manual certificate (`ARGUED`), without Lean verification.

All sixteen least roots are strictly smaller than their once-updated roots. The second update alone gains $50104/1048576$ to $96522/1048576$. Compare two updates, one update, initial diagonal weights, unweighted quartic and staged chord bounds only on identical matrices and $H_p$. The uniform Hermitian and conservative estimates still use their original unweighted $B_0$; earlier least-integer residue bounds retain their original scope.

**One complete-row envelope for a family of carriers.** On a nonempty finite carrier set $I$, retain each Hermitian decomposition. Suppose every absolute row sum of $R_p^2$ and $U_p$ is at most $B_p/2$ and $H_p/2$ respectively, where $B_p,H_p\ge0$ and $D,P>0$. Apply the preceding complex quadratic-row estimate once to each matrix, with both weights one and $a_i=\overline{x_i}$. Hermitian symmetry supplies the required symmetry of entry norms and $x^*R_p^2x=\|R_px\|^2$. Taking the family maxima of the complete row bounds leaves a single common integer comparison:

$$
\begin{aligned}
U_p&=D^2Q_p^2-PR_p,\qquad B_*:=\max_{p\in I}B_p,\quad H_*:=\max_{p\in I}H_p,\\
2\|R_px\|^2&\le B_*\|x\|^2,\qquad 2|x^*U_px|\le H_*\|x\|^2,\\
d&:=2k^2-H_*\ge0,\qquad d^2\ge2B_*P^2,\qquad k\in\mathbb Z_{\ge0},\\
(2P\|R_px\|)^2&\le2B_*P^2\|x\|^2\le d^2\|x\|^2,\\
2D^2\|Q_px\|^2&\le2P\|x\|\|R_px\|+H_*\|x\|^2\le2k^2\|x\|^2.
\end{aligned}
$$

Both sides of the first square comparison are nonnegative, so $2P\|R_px\|\le d\|x\|$. Take real parts in the quadratic identity and apply Cauchy–Schwarz to obtain the last line; another nonnegative square comparison gives $\|Q_px\|\le(k/D)\|x\|$, including $x=0$. No matrices from distinct carriers are multiplied or required to commute. If every complete Gamma diagonal is strictly above $L_*/2$ and $\|V^{pp}-Q_p\|\le\delta_{11}$, each nonzero component has matching quotient strictly above $L_*/2-\delta_{11}-k/D$. A nonzero finite tuple has at least one nonzero component, so summing preserves strictness. Subtract $\ell_{11}$ once for the whole tuple, including reflected negative carriers and cross-sector couplings. The mixed floor is $L_*/2-\delta_{11}-k/D-\ell_{11}$; do not add subband floors that have already paid this crossing debit.

For $1025\le p\le1040$, both $B_*=430990965801$ and $H_*=2359489123302$ come from $p=1039$. Take $L_*=L_{1025}=43175957501/1000000000$: the complete positive Gamma series and its integral tail at $t=327680\cdot1025<1025T$ give a strict lower endpoint, and monotonicity of the complete Gamma symbol extends it to every $p\ge1025$. No monotonicity of arithmetic norms or matching endpoints is assumed. The least common root is $k=11215681$, giving common norm upper endpoint $11332567/1048576$, matching endpoint $22078260559149/2048000000000$ and, after one debit, $284187469117129/43008000000000>33/5$. The common target integer for the fixed $T_0$ is $K=17253049$, which passes the sign-guarded quartic gate. The original individual endpoints remain stronger: the minimum at $p=1039$ is $884241757237/81920000000$, giving mixed floor $11390836796977/1720320000000>331/50$. The common-envelope loss is exactly $27132199/2000000000$. Here both row extrema occur at the weakest carrier, so the loss is exactly half the Gamma lower-endpoint increase from the left carrier. All sixteen original endpoint pairs are retained.

A common envelope can lose dependence on the carrier. With $D=P=1$, the scalar carriers $(Q_1,R_1,U_1)=(1,1,0)$ and $(Q_2,R_2,U_2)=(1,0,1)$ satisfy the same decomposition. Their exact suppliers are $(B_1,H_1)=(2,0)$ and $(B_2,H_2)=(0,2)$, with individual unrounded norm bounds one. The common envelope $B_*=H_*=2$ instead gives $\alpha_*=\sqrt2>5/4$. Thus every individual target can pass while the common envelope fails. This is an abstract Hermitian supplier example, not a native CM rounding example or a refutation of the true norm target. The method reuses complete rows, adds no matrix computation and claims no running-time improvement. An infinite carrier union still needs the original Gamma weighted form domain, finite-carrier form core and complete crossing bound.

The original unweighted target test passes all $90112$ rows for $1025\le p\le1040$. Complete production covers $253800448$ upper-triangle entries, supplemented by independently recomputed arbitrary-precision samples of $9680$ first-square and $80$ fourth-power entries, including interior positions and both finite endpoints. These samples are not an independent complete numerical replay. All $322$ signed terms, three primitive corrections, ordered endpoint products, conjugation-compatible truncation toward zero, integer width guards before products and accumulation, and arbitrary-precision quartic gates remain intact. Every Gamma lower endpoint retains $64$ positive terms, the complete integral tail and an independent fifty-term rational logarithm enclosure with explicit remainder. See the [original sources, complete row receipts and common-envelope proof](https://github.com/the-omega-institute/trureturing-experiments/tree/a53bf032932cd5a5c106ea2a25a2e5368fe69986/experiments/cm-eleven-sector/p1025-1040). These are manual certificates (`ARGUED`), without Lean verification.

**One weighted gate preserves both suppliers in every row.** Let $Q,R,U$ be Hermitian complex matrices on a nonempty finite index set, with $D,P>0$ and $D^2Q^2=PR+U$. Let $M$ be symmetric and entrywise nonnegative, with $M_{ij}\ge2|(R^2)_{ij}|$, and let $H_i\ge2\sum_j|U_{ij}|$. Choose one positive weight vector $w$ and $r\ge0$. If every row satisfies the following conditions, then $\|Q\|\le r/D$ in the original complex Euclidean norm:

$$
\begin{aligned}
a_i&:=\sum_j M_{ij}w_j,\qquad d_i:=2r^2-H_i\ge0,\\
d_i^2w_i&\ge2P^2a_i,\qquad
c_i:=d_i/(2P)\ge0,\quad C:=\operatorname{diag}(c_i).
\end{aligned}
$$

The first inequality below follows by expanding a nonnegative square. Multiply by $M_{ij}$ and exchange the symmetric finite double sum. Equivalently apply the previously cited frozen complex quadratic-row estimate to $R^2$, using coefficients $a_i=\overline{x_i}$, scaling vector $w$ and energy weights $c_i^2$; apply it to $U$ with unit scaling and energy weights $H_i/2$. For every complex vector $x$ this gives

$$
\begin{aligned}
2|x_i||x_j|&\le(w_j/w_i)|x_i|^2+(w_i/w_j)|x_j|^2,\\
\|Rx\|^2&\le\frac12\sum_i(a_i/w_i)|x_i|^2\le\|Cx\|^2,\\
\operatorname{Re}(x^*Ux)&\le\sum_i(H_i/2)|x_i|^2.
\end{aligned}
$$

To prove $R\le C$, suppose $C-R$ has a negative eigenvalue $\mu<0$ with nonzero eigenvector $v$. Then $Rv=Cv-\mu v$ and

$$
\|Rv\|^2-\|Cv\|^2
=\mu^2\|v\|^2-2\mu\sum_i c_i|v_i|^2>0.
$$

This contradicts $\|Rv\|\le\|Cv\|$. No commutation of $R,U,C$ is required. The exact Hermitian decomposition now gives

$$
\begin{aligned}
D^2\|Qx\|^2
&=P\operatorname{Re}(x^*Rx)+\operatorname{Re}(x^*Ux)\\
&\le\sum_i(Pc_i+H_i/2)|x_i|^2=r^2\|x\|^2.
\end{aligned}
$$

Comparing nonnegative squares proves the claim, including $x=0$; an empty index set is separately trivial. A zero $d_i$ is allowed: the gate forces $a_i=0$, and $M\ge0,w>0$ force that entire row of $M$ to vanish. For integral native suppliers and positive integer weights, rational targets have the entirely integral form

$$
z_i:=2n^2-H_i e^2\ge0,\qquad
z_i^2w_i\ge2P^2e^4a_i,\qquad r=n/e,\quad n\ge0,\ e>0.
$$

Both sign guards are essential. Weights are fixed before checking the whole gate; taking coordinatewise minima from different witnesses is invalid. These auxiliary Schur weights change neither the vector norm nor the global Gamma form domain. Unit weights recover the paired supplier $D^2\|Q\|^2\le\max_i[H_i/2+P\sqrt{B_i/2}]$, where $B_i=\sum_jM_{ij}$. Replacing both rows by separate maxima recovers the original rectangular bound. For fixed witnesses, the least accepted integer is the maximum of the individual row roots. Weak equality is allowed, and rejection gives neither a true norm lower bound nor a negative vector.

The recovered unit-weight row bound is sharp in the abstract supplier class: take $R=\operatorname{diag}(\sqrt{B_i/2})$, $U=\operatorname{diag}(H_i/2)$ and $Q=D^{-1}\operatorname{diag}(\sqrt{P\sqrt{B_i/2}+H_i/2})$ to attain the maximum. This asserts no sharpness under the actual truncation and Toeplitz constraints. An exact strict-improvement example is $D=P=1,Q=I_2,R=\operatorname{diag}(0,1),U=\operatorname{diag}(1,0)$. The row suppliers are $(B,H)=(0,2),(2,0)$: the paired gate accepts $k=1=\|Q\|$, whereas the original rectangular envelope requires $k=2$.

For the actual CM blocks, $Q=Q_{\rm int}/D$, $D=2^{20}$ and $P=2^{28}$, while the proof uses the integer matrix $R=\operatorname{trunc}(Q_{\rm int}^2/P)$. The physically normalized rounded square is $R/E$, where $E=4096$ and $D^2=PE$. The complete fourth-power row suppliers bound $R^2$, not $(R/E)^2$. Truncation toward zero respects conjugation, making $R,U=Q_{\rm int}^2-PR$ Hermitian. The original `fourth_rows` and `residue_rows` share index $11i+s$ and must be paired row by row, without sorting either array independently. This postprocessor produces no new matrix or row.

Coefficients and complex products use signed $64$-bit integers, and first-square row sums use $128$-bit integers; the fourth-power check $8n^2M_R^2<2^{61}$ also covers the complete chord row sums, where $n=5632$ and $M_R$ is the largest absolute component of $R_p$. All norms here are complex Euclidean operator norms; the final ceiling is checked by integer squared inequalities. The 1103 complete fourth powers cover $6212096$ scalar rows and $17496368384$ upper-triangle entries, with integer ranges checked before products, endpoint updates and row-sum accumulation. Arbitrary-precision integers independently check $667315$ first-square entries and $5515$ fourth-power entries, including interior positions and both endpoints; these independent entry checks supplement the complete row-sum computation. The smallest certified matching lower bound in the table occurs at $p=3$, whose receipt gives $B_3=418788713682$ and $r_3=457597$, hence $\min_{2\le p\le1104}(L_p/2-C_p)=L_3/2-C_3=2057305236341/409600000000$, and $L_3/2-C_3-149240179/125000000=7679543057719/2048000000000>0$.

Set $C_p^{\rm pair}=k_{{\rm pair},p}/D+\delta_{11}$ and retain the original $C_p$. The true Gamma diagonal is strictly above $L_p/2$, so the true matching quotient is strictly above $L_p/2-C_p^{\rm pair}$. Alternatively set $r=D(L_p/2-\delta_{11}-T_0)>0$ and check the same quartics row by row. Weak equality preserves strictness of the true matching quotient, but does not make the numerical endpoint itself strict. Take the minimum endpoint over a finite carrier family, reflect by conjugation, and subtract $\ell_{11}$ once for the entire vector. Infinite closure still requires the original Gamma weighted form domain and finite-carrier form core.

**Relative supplier headroom at the same target.** Fix a nonempty finite carrier family and each $r_p=D(L_p/2-\delta_{11}-T_0)>0$. Relax the correspondingly indexed suppliers simultaneously to $sB_{p,i},sH_{p,i}$, with dimensionless $s\ge1$. This compares supplied upper bounds without assuming an error model for the actual matrices. Write $r_p=n_p/d_p$, $s=u/v$, where $n_p,d_p,u,v$ are positive integers. The paired gate is exactly equivalent to the following two integer comparisons:

$$
\begin{aligned}
z_{p,i}&:=2n_p^2v-H_{p,i}u d_p^2\ge0,\\
z_{p,i}^2&\ge2P^2B_{p,i}u v d_p^4.
\end{aligned}
$$

To prove this, multiply both $2r_p^2-sH_{p,i}\ge0$ and its squared comparison by positive denominators; the sign guard cannot be dropped. The equivalent scalar supplier bound is $sH_{p,i}/2+P\sqrt{sB_{p,i}/2}\le r_p^2$, continuous and nondecreasing in $s$. If $s=1$ is admitted and at least one supplier is positive, the finite family's common admissible set is a closed interval $[1,s_{\max}]$ with finite right endpoint. Taking $B_{p,*}=\max_iB_{p,i}$ and $H_{p,*}=\max_iH_{p,i}$ separately at each carrier gives the rectangular envelope. Its admissible set is contained in the paired set; when its baseline is admitted too, $s_{\rm rect}\le s_{\max}$.

For each fixed $s$, diagonal matrices $R_{ii}=\sqrt{sB_i/2}$, $U_{ii}=sH_i/2$, $Q_{ii}=\sqrt{PR_{ii}+U_{ii}}/D$ attain the bound in the abstract supplier class. These matrices at different $s$ do not describe a perturbation path for the actual fixed truncation or Toeplitz matrices, or establish their true tolerance. Rejection supplies no actual negative vector. Equality at the threshold gives a weak norm bound; strict true matching still comes from the separately strict complete Gamma lower bound.

For $1041\le p\le1056$, every original unweighted bound passes the fixed target. The weakest carrier $p=1041$ has matching endpoint $137594311347/12800000000$ and mixed floor $7071522087523/1075200000000>657/100$. Pairing the same complete rows gives $k_{{\rm pair},1041}=11262228<11264266$ and $C_{1041}^{\rm pair}=5689557/524288$. The weakest carrier remains $p=1041$, with matching endpoint $2201907028427/204800000000$ and, after one debit, $28294447334467/4300800000000>3289/500$. The exact improvement is $1019/524288$. The following table keeps every original root and lists the paired roots separately. Neither the original endpoint table nor stronger historical subbands are overwritten; the complete prefix remains strictly above $17/20$.

| $p$ | $k_p$ | $k_{{\rm pair},p}$ |
| ---: | ---: | ---: |
| $1041$ | $11264266$ | $11262228$ |
| $1042$ | $10857099$ | $10854624$ |
| $1043$ | $11243178$ | $11241149$ |
| $1044$ | $10990712$ | $10988446$ |
| $1045$ | $11193088$ | $11190577$ |
| $1046$ | $10918192$ | $10915789$ |
| $1047$ | $10679549$ | $10677217$ |
| $1048$ | $10855368$ | $10852998$ |
| $1049$ | $11013895$ | $11011566$ |
| $1050$ | $10778927$ | $10776926$ |
| $1051$ | $10826976$ | $10824822$ |
| $1052$ | $10757430$ | $10755323$ |
| $1053$ | $10722376$ | $10720165$ |
| $1054$ | $10950166$ | $10948039$ |
| $1055$ | $10972558$ | $10970586$ |
| $1056$ | $10831062$ | $10828553$ |
| $1057$ | $10827419$ | $10825371$ |
| $1058$ | $10828168$ | $10825565$ |
| $1059$ | $10735866$ | $10733594$ |
| $1060$ | $11268719$ | $11266420$ |
| $1061$ | $11149246$ | $11146550$ |
| $1062$ | $10767090$ | $10764921$ |
| $1063$ | $10866496$ | $10864607$ |
| $1064$ | $10833801$ | $10831275$ |
| $1065$ | $10877328$ | $10875024$ |
| $1066$ | $10980656$ | $10978531$ |
| $1067$ | $10653627$ | $10650885$ |
| $1068$ | $10920781$ | $10918612$ |
| $1069$ | $10991337$ | $10989536$ |
| $1070$ | $11127949$ | $11125516$ |
| $1071$ | $10811659$ | $10809223$ |
| $1072$ | $10917545$ | $10914857$ |

All $90112$ complete fourth-power rows and their correspondingly indexed residue rows pass the paired test, with rejection checked at every preceding integer. Original production covers $253800448$ upper-triangle entries, supplemented by independent arbitrary-precision samples of $9680$ first-square and $80$ fourth-power entries. These samples are not an independent complete replay. All $322$ signed terms, three primitive corrections, both finite endpoints, ordered products, complex chord ceilings and integer-width guards are retained. Every Gamma lower endpoint keeps $64$ positive terms, the complete integral tail and an independent fifty-term rational logarithm enclosure with explicit remainder. The paired postprocessor also passed $2767$ exact diagnostics. The finite Hermitian proof received mathematical and source review but has not been compiled in Lean; the actual interval, matrix-row and Gamma suppliers still require separate formalization. See the [original sources, complete row receipts and paired-row proof](https://github.com/the-omega-institute/trureturing-experiments/tree/c3598606ba53ba90ec122d92e0db8e8d825eee1b/experiments/cm-eleven-sector/p1041-1056). This is a manual argument (`ARGUED`), without Lean verification.

For $1057\le p\le1072$, all original unweighted target tests pass. The weakest carrier $p=1060$ has original matching endpoint $22043434968583/2048000000000$ and, after one debit, $283456131715243/43008000000000>659/100$. Pairing corresponding rows gives matching endpoint $11023962601479/1024000000000$ and mixed floor $141775213318559/21504000000000>824/125$. The weakest carrier remains $p=1060$, and the band floor improves by exactly $2299/1048576$. The table continues with all sixteen original and paired roots; the original endpoints and stronger historical subbands are retained.

For the same $1057\le p\le1072$ carrier family and fixed $T_0$, complete rowwise integer comparisons give

$$
\begin{aligned}
\frac{23264092561}{4294967296}&\le s_{\max}<\frac{11632046281}{2147483648},\\
\frac{2902734219}{536870912}&\le s_{\rm rect}<\frac{23221873753}{4294967296},\\
s_{\max}-s_{\rm rect}&>\frac{5277351}{536870912}.
\end{aligned}
$$

Both brackets have width $1/4294967296$. The paired upper factor is first rejected at $p=1060$, zero-based scalar row $5625$. All $90112$ complete row pairs participate; direct rational comparisons of both boundary factors total $180256$ checks, supplemented by an independent review of selected boundaries and endpoints. These postprocessors produce no new matrices. Original production covers $253800448$ upper-triangle entries; independent arbitrary-precision direct products sample only $9680$ first-square and $80$ fourth-power entries, including both endpoints, and are not an independent complete replay. All $322$ signed terms, three primitive corrections, ordered products, complex chords and integer-width guards remain. Each Gamma lower endpoint retains $64$ positive terms, the complete integral tail and an independent fifty-term rational logarithm enclosure with explicit remainder. The relative-factor criterion and actual suppliers still need separate formalization. This is a manual argument (`ARGUED`), not yet compiled in Lean. See the [original sources, complete row receipts and relative-supplier proof](https://github.com/the-omega-institute/trureturing-experiments/tree/be4d4e175e4da06f48ef564bab7ffe01346a068c/experiments/cm-eleven-sector/p1057-1072).

**The exact weak and strict comparison boundaries.** Retain the finite real symmetric entrywise nonnegative $M$ above, and put $\theta_i:=d_i^2/(2P^2)\ge0$, $\Theta:=\operatorname{diag}(\theta_i)$ and $L:=\Theta-M$. The following is a manual proof (`ARGUED`), not compiled in Lean:

$$
\begin{aligned}
\exists w>0:\ Mw\le\Theta w&\quad\Longleftrightarrow\quad L\text{ is positive semidefinite},\\
\exists w>0:\ Mw<\Theta w&\quad\Longleftrightarrow\quad L\text{ is positive definite}.
\end{aligned}
$$

First prove the weak criterion. For any positive $w$, write $s=Lw$. Expanding squares and exchanging the symmetric finite double sum gives, for every real vector $x$,

$$
x^{\mathsf T}Lx=\sum_i\frac{s_i}{w_i}x_i^2+
\frac12\sum_{i,j}M_{ij}w_iw_j\left(\frac{x_i}{w_i}-\frac{x_j}{w_j}\right)^2.
$$

The expanded square terms total $\sum_i((Mw)_i/w_i)x_i^2-x^{\mathsf T}Mx$; cancellation with the first term proves the identity. If $s\ge0$, the right side is nonnegative, so $L$ is positive semidefinite; if every $s_i>0$, it is positive for $x\ne0$. Splitting a complex vector into real and imaginary parts gives the same conclusion. Matrix order here is quadratic-form order, not entrywise comparison.

For the converse, induct on matrix size, allowing the empty matrix in recursive calls. The real symmetric $L$ has nonpositive off-diagonal entries; write

$$
L=\begin{pmatrix}a&b^{\mathsf T}\\b&C\end{pmatrix},\qquad
S=C-bb^{\mathsf T}/a\quad(a>0).
$$

Positive semidefiniteness gives $a\ge0$, $b\le0$. If $a=0$, each two-by-two principal determinant gives $-b_j^2\ge0$, hence $b=0$; recurse on $C$ to obtain $v>0,Cv\ge0$, and take $w=(1,v)$. If $a>0$, evaluating the original quadratic form at $(-b^{\mathsf T}y/a,y)$ gives $y^{\mathsf T}Sy$, so $S$ is positive semidefinite and still has nonpositive off-diagonal entries. Recurse to obtain $v>0,Sv\ge0$. When $b\ne0$, take $w_1=-b^{\mathsf T}v/a>0$, giving $L(w_1,v)=(0,Sv)\ge0$; when $b=0$, take $w_1=1$, whose residual is instead $(a,Sv)\ge0$. This covers singular blocks, disconnected blocks and isolated zero coordinates without Perron theory. Rational data give rational recursive operations and witnesses; clearing finitely many positive denominators gives positive integer weights, with no bit-length or complexity bound.

The identity also determines the exact kernel. Join $i,j$ when $M_{ij}>0$, $i\ne j$. For a positive weak witness $w$ with $s=Lw\ge0$, zero energy requires $x_i/w_i$ to be constant on each connected component; one $s_i>0$ in that component forces the constant to vanish. Each component with entirely zero residual contributes exactly one kernel direction generated by the restriction of $w$. Conversely these vectors directly satisfy $Lx=0$. Nullity therefore equals the number of components with entirely zero residual; one zero residual coordinate does not imply singularity.

For the strict converse, retain the short inverse argument. Positive definiteness makes $L$ invertible; solve $Lw=\mathbf1$. Set $u_i=\max(-w_i,0)$, $v_i=\max(w_i,0)$, so $w=v-u$ with disjoint supports. Nonpositive off-diagonal entries give $u^{\mathsf T}Lv\le0$. If $u\ne0$, then $0\le u^{\mathsf T}\mathbf1=u^{\mathsf T}Lv-u^{\mathsf T}Lu<0$, a contradiction. Thus $w\ge0$; a zero coordinate would give a nonpositive left side in that row, contradicting the right side $1$. Hence $w>0$ and $Lw=\mathbf1>0$. Rational data give a rational witness and, after clearing denominators, an integer witness.

A boundary example is $L=\left(\begin{smallmatrix}4&-2\\-2&1\end{smallmatrix}\right)$: it is singular positive semidefinite, unit weights give residual $(2,-1)$, and $w=(1,2)$ gives zero residual; there is no strict witness. For $L=\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)$, the induction can give $w=(1/2,1)$ with residual $(0,3/2)$; the matrix remains positive definite and $w=(1,1)$ is a strict witness. If some $\theta_i=0$, weak feasibility forces the entire corresponding row and column of $M$ to vanish; that coordinate admits weak acceptance but prevents strict feasibility on the full index set. Removing either signs or symmetry breaks the criterion: $L=\left(\begin{smallmatrix}1&2\\2&1\end{smallmatrix}\right)$ has positive residual at $w=(1,1)$ but energy $-2$ at $x=(1,-1)$; $L=\left(\begin{smallmatrix}1&-4\\0&1\end{smallmatrix}\right)$ has nonnegative residual at $w=(4,1)$ but negative energy at $x=(1,1)$.

For CM, first retain $d_i=2r^2-H_i\ge0$; a large square cannot admit a negative sign branch. A weak witness exists exactly when $L(r)=\operatorname{diag}(d_i^2/(2P^2))-M$ is positive semidefinite, and the preceding Hermitian proof then gives $\|Q\|\le r/D$. This optimizes only the comparison certificate: discarding signs in $M$ can still exclude a true norm bound. Weights change neither the Euclidean norm nor the global Gamma form domain. No Schur recursion or optimal-weight solve has been performed on a native $5632$-dimensional matrix; new weights require fresh integer-width checks and cannot inherit the old $2^{126}$ guard.

Only when every $\theta_i>0$, the finite nonnegative-matrix polynomial criterion also gives

$$
A:=\Theta^{-1}M,\qquad
\exists w>0:\ Mw<\Theta w
\quad\Longleftrightarrow\quad\exists m\ge1:\ A^m\mathbf1<\mathbf1.
$$

The proof is the [preceding appendix](appendix-b-cm-five-sector.md)'s telescoping identity: $Mw<\Theta w$ is exactly $Aw<w$, and the reverse direction takes $w=\sum_{j=0}^{m-1}A^j\mathbf1\ge\mathbf1$. If $A=G/q$ with integral $G$ and positive integer $q$, then $v_m=\sum_{j=0}^{m-1}q^{m-1-j}G^j\mathbf1$ satisfies $(qI-G)v_m=q^m\mathbf1-G^m\mathbf1$. At $A=I$ every positive weight is weakly feasible but all finite polynomial residuals vanish; the weak criterion includes this singular boundary, and a failed degree remains inconclusive. For $M=\left(\begin{smallmatrix}0&4\\4&0\end{smallmatrix}\right)$ and $\theta=(1,25)$, $A\mathbf1=(4,4/25)$ fails but $A^2\mathbf1=(16/25,16/25)<\mathbf1$; $w=(5,29/25)$ works. The integer version $q=25,G=\left(\begin{smallmatrix}0&100\\4&0\end{smallmatrix}\right),v_2=(125,29)$ gives residual $(225,225)>0$. A common denominator can be large; no running-time gain is claimed.

A dual obstruction is $y\ge0,y\ne0$ with $M^{\mathsf T}y\ge\Theta y$; multiplying any strict row inequality by $y$ gives a contradiction. This excludes the comparison certificate only. In dimension three, $R=3I-J$ and $Q^2=R$ have $\|Q\|^2=3$, while $M=2|R^2|$ has row sums $24$. At $H=0,r=9/5$, $\theta=2r^4<24$ excludes even weak weights by their minimum coordinate, although $3<r^2$. No negative native CM vector follows.

Later polynomial actions require new complete matrix actions. Let $J$ be the all-ones matrix, $v=(1,-2,1)$, $w=(1,2,3)$ and $M_\pm=4J\pm vv^{\mathsf T}$. These symmetric nonnegative matrices have the same $M_\pm\mathbf1=12\mathbf1$ and $M_\pm w=24\mathbf1$. For $\Theta=\operatorname{diag}(1,2,3)$ their $(\Theta^{-1}M_\pm)^2\mathbf1$ nevertheless differ by $8\Theta^{-1}v$. Saved row totals and one weighted action do not determine higher degrees.

**The same weights can improve the paired gate.** Take $D=P=1$, $R=\left(\begin{smallmatrix}1&2\\2&4\end{smallmatrix}\right)$, $U=\operatorname{diag}(1/2,0)$ and $Q=(R+U)^{1/2}$. Then $M=\left(\begin{smallmatrix}10&20\\20&40\end{smallmatrix}\right)$, $H=(1,0)$ and the diagonal rule gives $w=(3,5)$, with $Mw=(130,260)$. At $r=7/3$, $d=(89/9,98/9)$ passes the weighted paired gate. Unit weights fail since $(98/9)^2<120$; taking the common weighted ratio $52$ and common residue $1$ fails since $(89/9)^2<104$. This is an abstract Hermitian example, not a native CM carrier. Retain the unit fallback: the [diagonal-weight counterexample](appendix-b-cm-five-sector.md) has unweighted maximum $8$ and diagonal-weight maximum $10$; at $H=0,r=29/20$ only the unit witness passes.

For $1073\le p\le1088$, the original unweighted, unit-paired and diagonal-weight paired roots are retained separately below. Each new selected root is the minimum of the two complete paired witnesses, and here the diagonal witness wins in all sixteen blocks. This asserts leastness for those fixed witnesses, not optimality over all positive weights. Both band minima occur at $p=1080$: the original floor is $282796523440057/43008000000000>657/100$, the unit-paired floor is $8839830505451/1344000000000$, and the weighted floor is $77599876465483/10752000000000>36/5$. The respective exact gains are $672987/1048576$ over the original and $167771/262144$ over unit pairing. All original endpoints and stronger historical bands remain intact; the prefix stays $>17/20$.

| $p$ | $k_p$ | $k_{{\rm pair},p}$ | $k_{{\rm weighted},p}$ |
| ---: | ---: | ---: | ---: |
| $1073$ | $10691020$ | $10688315$ | $10086930$ |
| $1074$ | $10977862$ | $10975853$ | $10183078$ |
| $1075$ | $10889926$ | $10887862$ | $10156723$ |
| $1076$ | $10598265$ | $10596164$ | $9991739$ |
| $1077$ | $10760945$ | $10758635$ | $10284832$ |
| $1078$ | $10822329$ | $10820052$ | $10287061$ |
| $1079$ | $10675142$ | $10672842$ | $10195238$ |
| $1080$ | $11304401$ | $11302498$ | $10631414$ |
| $1081$ | $10588070$ | $10585861$ | $10007505$ |
| $1082$ | $10939964$ | $10937950$ | $10462075$ |
| $1083$ | $10880176$ | $10878035$ | $10147544$ |
| $1084$ | $10772013$ | $10769604$ | $10298760$ |
| $1085$ | $10860035$ | $10857921$ | $10216036$ |
| $1086$ | $10926606$ | $10924438$ | $10346484$ |
| $1087$ | $11166409$ | $11164385$ | $10593862$ |
| $1088$ | $10755721$ | $10753739$ | $10232702$ |
| $1089$ | $10893595$ | $10891401$ | $10291958$ |
| $1090$ | $11013120$ | $11010676$ | $10391307$ |
| $1091$ | $10683317$ | $10680641$ | $10106805$ |
| $1092$ | $10829385$ | $10827177$ | $10257048$ |
| $1093$ | $11120052$ | $11117833$ | $10532593$ |
| $1094$ | $10916560$ | $10914413$ | $10383679$ |
| $1095$ | $10895060$ | $10892695$ | $10468555$ |
| $1096$ | $10871058$ | $10868526$ | $10242706$ |
| $1097$ | $11113771$ | $11111866$ | $10375471$ |
| $1098$ | $10944495$ | $10941927$ | $10408539$ |
| $1099$ | $11035470$ | $11033031$ | $10134387$ |
| $1100$ | $10712070$ | $10709716$ | $10135218$ |
| $1101$ | $10637555$ | $10635324$ | $10119837$ |
| $1102$ | $11126656$ | $11124367$ | $10709340$ |
| $1103$ | $10745583$ | $10743045$ | $10288397$ |
| $1104$ | $10809672$ | $10807291$ | $10360883$ |

The producer derives $w_i=\max(1,\lceil\sqrt{\sum_j|R_{ij}|^2}\rceil)$ before the same upper-triangle fourth-power pass. This adds one diagonal-product pass, not another full matrix product. All $90112$ original and weighted rows and $253800448$ upper-triangle entries are retained, with paired residue indices unchanged. Before signed $128$-bit accumulation, the complete conservative row bound times the largest weight is checked below $2^{126}$; the original signed $64$-bit product guards remain. Python independently reconstructs every diagonal weight from the saved matrices. Independent arbitrary-precision products sample $9680$ first-square and $80$ fourth-power entries, including both endpoints; these are not an independent full replay. All $322$ signed terms, primitive corrections, ordered endpoints and full Gamma tails remain. The [original sources, full row receipts and unified proof](https://github.com/the-omega-institute/trureturing-experiments/tree/7334b560c14eff642bb0cb7dc2e1962e9c5cf16b/experiments/cm-eleven-sector/p1073-1088) include $11872$ exact finite diagnostic assertions. The general Hermitian proof, strict comparison reductions and native suppliers remain manual and uncompiled in Lean; no native inverse solve, full weight optimization is claimed.

For $1089\le p\le1104$, the same table continues with original, unit-paired and diagonal-weight roots; all original unweighted target tests pass, and all sixteen diagonal witnesses strictly improve their unit roots. The original band minimum is at $p=1093$, giving $145436155419263/21504000000000>169/25$ after one debit; the unit-paired band floor is $290963324510401/43008000000000$. The weighted minimum moves to $p=1102$, giving $154035303691019/21504000000000>179/25$, with strict margin $66663691019/21504000000000$. After separate minimization, the gains over unit pairing and the original bound are $814632517697/2048000000000$ and $102370812759/256000000000$; subtracting integer roots at one carrier cannot replace the band comparison. The preceding $>36/5$ and stronger historical subbands remain, and the prefix stays $>17/20$. Each complete production family retains $90112$ rows and $253800448$ upper-triangle entries; independent samples still cover only $9680$ first-square and $80$ fourth-power entries. The [original sources, complete receipts and weak comparison proof](https://github.com/the-omega-institute/trureturing-experiments/tree/9d361395879e610c3128a721f6806acff3ab81a2/experiments/cm-eleven-sector/p1089-1104) include $25751$ exact finite diagnostic assertions, supporting a manual proof rather than Lean verification or an independent full native replay. Full Gamma tails, all signed terms, primitive corrections, ordered endpoints, integer guards, the weighted domain and one crossing debit for the whole vector are retained.

| $p$ | $L_p$ | $C_p$ | $p$ | $L_p$ | $C_p$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| $2$ | $30697356079/1000000000$ | $10781591/1048576$ | $3$ | $6301657259/200000000$ | $11252715/1048576$ |
| $4$ | $802091261/25000000$ | $1384461/131072$ | $5$ | $32529937543/1000000000$ | $10806389/1048576$ |
| $6$ | $2055911291/62500000$ | $5571093/524288$ | $7$ | $1037590063/31250000$ | $10871619/1048576$ |
| $8$ | $33469944801/1000000000$ | $11063581/1048576$ | $9$ | $4213188859/125000000$ | $11057363/1048576$ |
| $10$ | $1059882247/31250000$ | $1374819/131072$ | $11$ | $34106852263/1000000000$ | $11339819/1048576$ |
| $12$ | $34280875017/1000000000$ | $695425/65536$ | $13$ | $34440960433/1000000000$ | $11001191/1048576$ |
| $14$ | $34589176377/1000000000$ | $11352907/1048576$ | $15$ | $868179053/25000000$ | $2745861/262144$ |
| $16$ | $17428119581/500000000$ | $11077133/1048576$ | $17$ | $17488744203/500000000$ | $11143039/1048576$ |
| $18$ | $35091805233/1000000000$ | $11128629/1048576$ | $19$ | $8799984919/250000000$ | $2808369/262144$ |
| $20$ | $7060505253/200000000$ | $11052443/1048576$ | $21$ | $35400106593/1000000000$ | $5512839/524288$ |
| $22$ | $69322552/1953125$ | $11013725/1048576$ | $23$ | $35582050149/1000000000$ | $2852783/262144$ |
| $24$ | $17833584689/500000000$ | $11022651/1048576$ | $25$ | $35748813367/1000000000$ | $11135525/1048576$ |
| $26$ | $17913627397/500000000$ | $348945/32768$ | $27$ | $718054709/20000000$ | $10941417/1048576$ |
| $28$ | $17987735369/500000000$ | $11010029/1048576$ | $29$ | $18022826689/500000000$ | $1393429/131072$ |
| $30$ | $36113456481/1000000000$ | $10915099/1048576$ | $31$ | $36179036127/1000000000$ | $5473411/524288$ |
| $32$ | $36242533523/1000000000$ | $342293/32768$ | $33$ | $36304076841/1000000000$ | $5640965/524288$ |
| $34$ | $36363782767/1000000000$ | $11273969/1048576$ | $35$ | $36421757841/1000000000$ | $5502143/524288$ |
| $36$ | $7295619919/200000000$ | $11097101/1048576$ | $37$ | $36532897543/1000000000$ | $11019291/1048576$ |
| $38$ | $36586234037/1000000000$ | $5505119/524288$ | $39$ | $3663818501/100000000$ | $10806891/1048576$ |
| $40$ | $18344410313/500000000$ | $2746673/262144$ | $41$ | $36738205851/1000000000$ | $10986729/1048576$ |
| $42$ | $18393200477/500000000$ | $11054799/1048576$ | $43$ | $36833461949/1000000000$ | $11284587/1048576$ |
| $44$ | $7375888197/200000000$ | $2760615/262144$ | $45$ | $36924386697/1000000000$ | $11140677/1048576$ |
| $46$ | $36968344511/1000000000$ | $10934943/1048576$ | $47$ | $37011356921/1000000000$ | $11139703/1048576$ |
| $48$ | $37053463739/1000000000$ | $2715567/262144$ | $49$ | $18547351157/500000000$ | $706333/65536$ |
| $50$ | $2320944233/62500000$ | $169979/16384$ | $51$ | $37174712983/1000000000$ | $702477/65536$ |
| $52$ | $7442709831/200000000$ | $11128775/1048576$ | $53$ | $7450329109/200000000$ | $11217261/1048576$ |
| $54$ | $37289029811/1000000000$ | $174585/16384$ | $55$ | $4665716011/125000000$ | $1374125/131072$ |
| $56$ | $37361765099/1000000000$ | $1378937/131072$ | $57$ | $37397164253/1000000000$ | $5551599/524288$ |
| $58$ | $37431947739/1000000000$ | $10964419/1048576$ | $59$ | $7493227321/200000000$ | $5653741/524288$ |
| $60$ | $18749875421/500000000$ | $5615663/524288$ | $61$ | $18766404723/500000000$ | $11099093/1048576$ |
| $62$ | $4695666311/125000000$ | $2734539/262144$ | $63$ | $3759733117/100000000$ | $11370667/1048576$ |
| $64$ | $9407206971/250000000$ | $5523011/524288$ | $65$ | $37659836257/1000000000$ | $1383317/131072$ |
| $66$ | $18845185601/500000000$ | $5453539/524288$ | $67$ | $9430111739/250000000$ | $2795329/262144$ |
| $68$ | $4718759641/125000000$ | $10985223/1048576$ | $69$ | $37779274727/1000000000$ | $2785297/262144$ |
| $70$ | $18904026101/500000000$ | $11039241/1048576$ | $71$ | $1182388171/31250000$ | $5533323/524288$ |
| $72$ | $9466098489/250000000$ | $10975351/1048576$ | $73$ | $189459903/5000000$ | $5420037/524288$ |
| $74$ | $1184974747/31250000$ | $1377979/131072$ | $75$ | $7589207589/200000000$ | $11260319/1048576$ |
| $76$ | $18986264199/500000000$ | $11023771/1048576$ | $77$ | $37998672561/1000000000$ | $5424397/524288$ |
| $78$ | $38024479371/1000000000$ | $11011335/1048576$ | $79$ | $38049957423/1000000000$ | $11283397/1048576$ |
| $80$ | $38075114987/1000000000$ | $10961077/1048576$ | $81$ | $38099960027/1000000000$ | $5579055/524288$ |
| $82$ | $9531125053/250000000$ | $706453/65536$ | $83$ | $38148742933/1000000000$ | $11329433/1048576$ |
| $84$ | $7634539063/200000000$ | $1388599/131072$ | $85$ | $38196364231/1000000000$ | $11268579/1048576$ |
| $86$ | $3821975631/100000000$ | $1399183/131072$ | $87$ | $7648575591/200000000$ | $11031053/1048576$ |
| $88$ | $38265735347/1000000000$ | $11032111/1048576$ | $89$ | $38288334457/1000000000$ | $10941839/1048576$ |
| $90$ | $19155340529/500000000$ | $10901255/1048576$ | $91$ | $38332780731/1000000000$ | $10950453/1048576$ |
| $92$ | $4794329859/125000000$ | $11133333/1048576$ | $93$ | $1199258147/31250000$ | $5554671/524288$ |
| $94$ | $19198825641/500000000$ | $11199061/1048576$ | $95$ | $38418815501/1000000000$ | $10823953/1048576$ |
| $96$ | $38439758101/1000000000$ | $11786585/1048576$ | $97$ | $1538419347/40000000$ | $11012173/1048576$ |
| $98$ | $1539239867/40000000$ | $11009819/1048576$ | $99$ | $19250650709/500000000$ | $11171061/1048576$ |
| $100$ | $3852140209/100000000$ | $11230723/1048576$ | $101$ | $38541302751/1000000000$ | $11220271/1048576$ |
| $102$ | $2410062959/62500000$ | $2743575/262144$ | $103$ | $19290259847/500000000$ | $5508457/524288$ |
| $104$ | $9649960879/250000000$ | $11044879/1048576$ | $105$ | $19309491209/500000000$ | $11284443/1048576$ |
| $106$ | $19318969953/500000000$ | $2762015/262144$ | $107$ | $38656719387/1000000000$ | $11178441/1048576$ |
| $108$ | $9668831043/250000000$ | $10984531/1048576$ | $109$ | $19346878741/500000000$ | $5406157/524288$ |
| $110$ | $38712022449/1000000000$ | $5500355/524288$ | $111$ | $968253053/25000000$ | $11092381/1048576$ |
| $112$ | $1937402973/50000000$ | $11042189/1048576$ | $113$ | $7753167471/200000000$ | $10930389/1048576$ |
| $114$ | $19391729307/500000000$ | $5595581/524288$ | $115$ | $19400462987/500000000$ | $10830557/1048576$ |
| $116$ | $388182421/10000000$ | $11117471/1048576$ | $117$ | $38835409587/1000000000$ | $10945521/1048576$ |
| $118$ | $38852430967/1000000000$ | $11127215/1048576$ | $119$ | $1214665897/31250000$ | $5517875/524288$ |
| $120$ | $38886045203/1000000000$ | $5458003/524288$ | $121$ | $38902642809/1000000000$ | $11530033/1048576$ |
| $122$ | $38919103807/1000000000$ | $1392507/131072$ | $123$ | $9733857607/250000000$ | $5529761/524288$ |
| $124$ | $38951624849/1000000000$ | $10877321/1048576$ | $125$ | $4870961149/125000000$ | $1416447/131072$ |
| $126$ | $9745906383/250000000$ | $1391301/131072$ | $127$ | $38999435891/1000000000$ | $5722345/524288$ |
| $128$ | $7803024449/200000000$ | $11079191/1048576$ | $129$ | $19515343263/500000000$ | $2888479/262144$ |
| $130$ | $39046130619/1000000000$ | $42843/4096$ | $131$ | $9765364091/250000000$ | $10954305/1048576$ |
| $132$ | $39076665563/1000000000$ | $1369155/131072$ | $133$ | $19545879987/500000000$ | $11195257/1048576$ |
| $134$ | $19553370659/500000000$ | $11087403/1048576$ | $135$ | $1564864451/40000000$ | $10994333/1048576$ |
| $136$ | $39136371489/1000000000$ | $5600687/524288$ | $137$ | $39151023569/1000000000$ | $2734483/262144$ |
| $138$ | $611962017/15625000$ | $1434547/131072$ | $139$ | $2448750599/62500000$ | $1412459/131072$ |
| $140$ | $39194346563/1000000000$ | $5431721/524288$ | $141$ | $19604290749/500000000$ | $11137243/1048576$ |
| $142$ | $39222715833/1000000000$ | $5591301/524288$ | $143$ | $19618375489/500000000$ | $2875971/262144$ |
| $144$ | $39250688317/1000000000$ | $11283481/1048576$ | $145$ | $19632264601/500000000$ | $5510907/524288$ |
| $146$ | $39278274961/1000000000$ | $10921485/1048576$ | $147$ | $39291926891/1000000000$ | $1379733/131072$ |
| $148$ | $7861097253/200000000$ | $1394285/131072$ | $149$ | $3931895433/100000000$ | $10722335/1048576$ |
| $150$ | $19666166153/500000000$ | $5565125/524288$ | $151$ | $39345621391/1000000000$ | $11031963/1048576$ |
| $152$ | $39358822759/1000000000$ | $11494533/1048576$ | $153$ | $984298439/25000000$ | $2767893/262144$ |
| $154$ | $19692483461/500000000$ | $1374253/131072$ | $155$ | $39397911951/1000000000$ | $10928949/1048576$ |
| $156$ | $9852693433/250000000$ | $1426653/131072$ | $157$ | $2463972083/62500000$ | $5466125/524288$ |
| $158$ | $4929531473/125000000$ | $5417395/524288$ | $159$ | $19724435061/500000000$ | $11087941/1048576$ |
| $160$ | $9865352337/250000000$ | $5994925/524288$ | $161$ | $2467116903/62500000$ | $11156165/1048576$ |
| $162$ | $9871563597/250000000$ | $1367409/131072$ | $163$ | $39498562119/1000000000$ | $11190919/1048576$ |
| $164$ | $39510794573/1000000000$ | $356821/32768$ | $165$ | $7904590533/200000000$ | $11099007/1048576$ |
| $166$ | $19767518647/500000000$ | $1405631/131072$ | $167$ | $19773524671/500000000$ | $5488491/524288$ |
| $168$ | $9889747419/250000000$ | $5567105/524288$ | $169$ | $39570859147/1000000000$ | $2808067/262144$ |
| $170$ | $1236958081/31250000$ | $5757391/524288$ | $171$ | $39594388831/1000000000$ | $84601/8192$ |
| $172$ | $39606050671/1000000000$ | $1377439/131072$ | $173$ | $39617644907/1000000000$ | $10975783/1048576$ |
| $174$ | $9907293079/250000000$ | $5536613/524288$ | $175$ | $7928126733/200000000$ | $5464791/524288$ |
| $176$ | $9913007427/250000000$ | $693137/65536$ | $177$ | $39663361183/1000000000$ | $2777021/262144$ |
| $178$ | $19837314409/500000000$ | $5616237/524288$ | $179$ | $39685833329/1000000000$ | $2794507/262144$ |
| $180$ | $39696975419/1000000000$ | $1411527/131072$ | $181$ | $1985402789/50000000$ | $11418925/1048576$ |
| $182$ | $9929768773/250000000$ | $5541089/524288$ | $183$ | $39730034023/1000000000$ | $86331/8192$ |
| $184$ | $39740933233/1000000000$ | $10924019/1048576$ | $185$ | $4968971671/125000000$ | $11352477/1048576$ |
| $186$ | $7952511013/200000000$ | $11083585/1048576$ | $187$ | $39773278951/1000000000$ | $5596847/524288$ |
| $188$ | $39783945643/1000000000$ | $11266761/1048576$ | $189$ | $9948638937/250000000$ | $11116775/1048576$ |
| $190$ | $19902554931/500000000$ | $11090999/1048576$ | $191$ | $19907804287/500000000$ | $10876111/1048576$ |
| $192$ | $19913026231/500000000$ | $10877383/1048576$ | $193$ | $7967288419/200000000$ | $5535137/524288$ |
| $194$ | $9961694509/250000000$ | $5516461/524288$ | $195$ | $7971412167/200000000$ | $2754013/262144$ |
| $196$ | $9966822759/250000000$ | $11172457/1048576$ | $197$ | $1595098767/40000000$ | $11011323/1048576$ |
| $198$ | $39887595779/1000000000$ | $10945211/1048576$ | $199$ | $39897671367/1000000000$ | $11047679/1048576$ |
| $200$ | $39907696451/1000000000$ | $5497043/524288$ | $201$ | $19958835767/500000000$ | $11113627/1048576$ |
| $202$ | $4990949639/125000000$ | $2745969/262144$ | $203$ | $9984368419/250000000$ | $2818363/262144$ |
| $204$ | $7989460341/200000000$ | $5554555/524288$ | $205$ | $9989270419/250000000$ | $10965173/1048576$ |
| $206$ | $7993362811/200000000$ | $5587139/524288$ | $207$ | $4997062413/125000000$ | $10871407/1048576$ |
| $208$ | $39986137877/1000000000$ | $5480941/524288$ | $209$ | $19997865111/500000000$ | $11199993/1048576$ |
| $210$ | $40005276779/1000000000$ | $5451785/524288$ | $211$ | $8002955597/200000000$ | $11546931/1048576$ |
| $212$ | $40024234267/1000000000$ | $5537789/524288$ | $213$ | $40033646049/1000000000$ | $11244795/1048576$ |
| $214$ | $10010753437/250000000$ | $11169361/1048576$ | $215$ | $20026168887/500000000$ | $11375067/1048576$ |
| $216$ | $40061618533/1000000000$ | $5687963/524288$ | $217$ | $1602834257/40000000$ | $10940673/1048576$ |
| $218$ | $40080051843/1000000000$ | $5661993/524288$ | $219$ | $40089205177/1000000000$ | $11016065/1048576$ |
| $220$ | $4009831681/100000000$ | $2809935/262144$ | $221$ | $40107387121/1000000000$ | $2799199/262144$ |
| $222$ | $40116416481/1000000000$ | $5534377/524288$ | $223$ | $40125405261/1000000000$ | $2734145/262144$ |
| $224$ | $40134353821/1000000000$ | $11015695/1048576$ | $225$ | $20071631261/500000000$ | $10995937/1048576$ |
| $226$ | $10038032929/250000000$ | $10976661/1048576$ | $227$ | $40160961753/1000000000$ | $11237701/1048576$ |
| $228$ | $2510609561/62500000$ | $10878493/1048576$ | $229$ | $1607140229/40000000$ | $2740421/262144$ |
| $230$ | $8037444067/200000000$ | $11772971/1048576$ | $231$ | $40195897139/1000000000$ | $11331923/1048576$ |
| $232$ | $40204536461/1000000000$ | $10986927/1048576$ | $233$ | $321705109/8000000$ | $11151739/1048576$ |
| $234$ | $10055425987/250000000$ | $11140981/1048576$ | $235$ | $20115116373/500000000$ | $11508763/1048576$ |
| $236$ | $2514920333/62500000$ | $5523023/524288$ | $237$ | $20123591/500000$ | $5495809/524288$ |
| $238$ | $8051120613/200000000$ | $11349239/1048576$ | $239$ | $40263988821/1000000000$ | $1462987/131072$ |
| $240$ | $10068084891/250000000$ | $11002325/1048576$ | $241$ | $8056131117/200000000$ | $5582397/524288$ |
| $242$ | $4028893717/100000000$ | $11168657/1048576$ | $243$ | $10074296151/250000000$ | $5582415/524288$ |
| $244$ | $5038174771/125000000$ | $5486767/524288$ | $245$ | $40313578139/1000000000$ | $11074329/1048576$ |
| $246$ | $40321724789/1000000000$ | $11190943/1048576$ | $247$ | $40329838391/1000000000$ | $11071903/1048576$ |
| $248$ | $4033791921/100000000$ | $1364291/131072$ | $249$ | $40345967511/1000000000$ | $11143331/1048576$ |
| $250$ | $40353983553/1000000000$ | $11259813/1048576$ | $251$ | $10090491899/250000000$ | $11169847/1048576$ |
| $252$ | $40369919893/1000000000$ | $11163615/1048576$ | $253$ | $8075568139/200000000$ | $11401027/1048576$ |
| $254$ | $10096432563/250000000$ | $5426729/524288$ | $255$ | $5049198601/125000000$ | $5602957/524288$ |
| $256$ | $40401416607/1000000000$ | $5661921/524288$ | $257$ | $40409213887/1000000000$ | $5461519/524288$ |
| $258$ | $40416980887/1000000000$ | $5598295/524288$ | $259$ | $40424717841/1000000000$ | $343877/32768$ |
| $260$ | $2021621249/50000000$ | $11245531/1048576$ | $261$ | $10110025633/250000000$ | $11011939/1048576$ |
| $262$ | $1617910029/40000000$ | $5492105/524288$ | $263$ | $20227684891/500000000$ | $5587315/524288$ |
| $264$ | $10115739981/250000000$ | $1390341/131072$ | $265$ | $4047052137/100000000$ | $11239969/1048576$ |
| $266$ | $8095610867/200000000$ | $10979491/1048576$ | $267$ | $20242779517/500000000$ | $11137645/1048576$ |
| $268$ | $40493035679/1000000000$ | $11033009/1048576$ | $269$ | $40500484477/1000000000$ | $10879653/1048576$ |
| $270$ | $10126976409/250000000$ | $1376443/131072$ | $271$ | $40515299359/1000000000$ | $11008365/1048576$ |
| $272$ | $810453317/20000000$ | $1387049/131072$ | $273$ | $10132501327/250000000$ | $5444931/524288$ |
| $274$ | $4053731793/100000000$ | $2730539/262144$ | $275$ | $40544603913/1000000000$ | $11170345/1048576$ |
| $276$ | $40551863449/1000000000$ | $10902089/1048576$ | $277$ | $4055909673/100000000$ | $2841447/262144$ |
| $278$ | $8113260789/200000000$ | $2770113/262144$ | $279$ | $40573485281/1000000000$ | $2762457/262144$ |
| $280$ | $10145160231/250000000$ | $2807409/262144$ | $281$ | $2536735691/62500000$ | $10967103/1048576$ |
| $282$ | $2029743793/50000000$ | $11211637/1048576$ | $283$ | $40601955513/1000000000$ | $11025715/1048576$ |
| $284$ | $20304505097/500000000$ | $5641975/524288$ | $285$ | $20308020039/500000000$ | $5519147/524288$ |
| $286$ | $40623045339/1000000000$ | $5556563/524288$ | $287$ | $40630026149/1000000000$ | $11276315/1048576$ |
| $288$ | $20318491339/500000000$ | $2737765/262144$ | $289$ | $20321957547/500000000$ | $5597447/524288$ |
| $290$ | $10162705891/250000000$ | $11073337/1048576$ | $291$ | $10164427063/250000000$ | $2760357/262144$ |
| $292$ | $20332284661/500000000$ | $11127105/1048576$ | $293$ | $5083925867/125000000$ | $11067627/1048576$ |
| $294$ | $10169555313/250000000$ | $1382339/131072$ | $295$ | $4068501243/100000000$ | $2827671/262144$ |
| $296$ | $20345890313/500000000$ | $1354391/131072$ | $297$ | $8139705199/200000000$ | $11051313/1048576$ |
| $298$ | $40705248691/1000000000$ | $11233935/1048576$ | $299$ | $636124201/15625000$ | $11121947/1048576$ |
| $300$ | $40718626667/1000000000$ | $10902911/1048576$ | $301$ | $40725282247/1000000000$ | $11105141/1048576$ |
| $302$ | $5091489469/125000000$ | $10957227/1048576$ | $303$ | $40738527329/1000000000$ | $11107547/1048576$ |
| $304$ | $127328491/3125000$ | $11145485/1048576$ | $305$ | $40751685271/1000000000$ | $1382543/131072$ |
| $306$ | $20379115961/500000000$ | $11127459/1048576$ | $307$ | $40764757213/1000000000$ | $11050761/1048576$ |
| $308$ | $10192815321/250000000$ | $11195269/1048576$ | $309$ | $40777744271/1000000000$ | $2782925/262144$ |
| $310$ | $40784206313/1000000000$ | $1371381/131072$ | $311$ | $20395323771/500000000$ | $5658363/524288$ |
| $312$ | $40797068093/1000000000$ | $5555605/524288$ | $313$ | $40803468099/1000000000$ | $5601153/524288$ |
| $314$ | $40809847689/1000000000$ | $11518291/1048576$ | $315$ | $8163241399/200000000$ | $11099961/1048576$ |
| $316$ | $8164509229/200000000$ | $11128019/1048576$ | $317$ | $8165773053/200000000$ | $11144621/1048576$ |
| $318$ | $40835164483/1000000000$ | $11032295/1048576$ | $319$ | $40841443923/1000000000$ | $11193597/1048576$ |
| $320$ | $40847703709/1000000000$ | $11049349/1048576$ | $321$ | $10213485991/250000000$ | $10858757/1048576$ |
| $322$ | $40860164809/1000000000$ | $696973/65536$ | $323$ | $10216591591/250000000$ | $5559089/524288$ |
| $324$ | $40872548749/1000000000$ | $5689709/524288$ | $325$ | $20439356041/500000000$ | $11230783/1048576$ |
| $326$ | $255530353/6250000$ | $1371837/131072$ | $327$ | $40890982059/1000000000$ | $2763175/262144$ |
| $328$ | $20448544467/500000000$ | $5557497/524288$ | $329$ | $40903177219/1000000000$ | $1369511/131072$ |
| $330$ | $40909247027/1000000000$ | $11000093/1048576$ | $331$ | $10228824617/250000000$ | $5659597/524288$ |
| $332$ | $8184266331/200000000$ | $10842101/1048576$ | $333$ | $20463673349/500000000$ | $5840475/524288$ |
| $334$ | $5116667963/125000000$ | $5658405/524288$ | $335$ | $40939322781/1000000000$ | $11304999/1048576$ |
| $336$ | $20472642019/500000000$ | $11142941/1048576$ | $337$ | $20475613789/500000000$ | $5443685/524288$ |
| $338$ | $40957153509/1000000000$ | $5673801/524288$ | $339$ | $10240765483/250000000$ | $11003065/1048576$ |
| $340$ | $40968952953/1000000000$ | $11099961/1048576$ | $341$ | $2560926667/62500000$ | $10950465/1048576$ |
| $342$ | $5122585399/125000000$ | $5491821/524288$ | $343$ | $10246630653/250000000$ | $10984593/1048576$ |
| $344$ | $5124043129/125000000$ | $11001253/1048576$ | $345$ | $5124768819/125000000$ | $2714055/262144$ |
| $346$ | $10250984817/250000000$ | $5627991/524288$ | $347$ | $20504855639/500000000$ | $11057437/1048576$ |
| $348$ | $41015466677/1000000000$ | $11027597/1048576$ | $349$ | $20510602781/500000000$ | $2784201/262144$ |
| $350$ | $41026928027/1000000000$ | $5566709/524288$ | $351$ | $8206526833/200000000$ | $5618627/524288$ |
| $352$ | $41038324069/1000000000$ | $11135379/1048576$ | $353$ | $41043997831/1000000000$ | $5607119/524288$ |
| $354$ | $5131206943/125000000$ | $5468749/524288$ | $355$ | $41055297297/1000000000$ | $5562419/524288$ |
| $356$ | $41060923179/1000000000$ | $11141943/1048576$ | $357$ | $41066533281/1000000000$ | $5674715/524288$ |
| $358$ | $4107212769/100000000$ | $2807753/262144$ | $359$ | $8215541299/200000000$ | $2802885/262144$ |
| $360$ | $41083269781/1000000000$ | $1365299/131072$ | $361$ | $20544408817/500000000$ | $5668845/524288$ |
| $362$ | $41094350141/1000000000$ | $5542637/524288$ | $363$ | $20549933693/500000000$ | $10949115/1048576$ |
| $364$ | $41105369453/1000000000$ | $5584225/524288$ | $365$ | $1644434257/40000000$ | $10990803/1048576$ |
| $366$ | $642442631/15625000$ | $11500925/1048576$ | $367$ | $20560892707/500000000$ | $10939111/1048576$ |
| $368$ | $20563613797/500000000$ | $5823365/524288$ | $369$ | $20566327503/500000000$ | $11265269/1048576$ |
| $370$ | $41138067729/1000000000$ | $5502007/524288$ | $371$ | $41143465843/1000000000$ | $2790597/262144$ |
| $372$ | $20574424713/500000000$ | $10982505/1048576$ | $373$ | $41154218557/1000000000$ | $11152103/1048576$ |
| $374$ | $643118333/15625000$ | $11134795/1048576$ | $375$ | $4116491377/100000000$ | $11209629/1048576$ |
| $376$ | $10292560001/250000000$ | $1391269/131072$ | $377$ | $41175552093/1000000000$ | $11124947/1048576$ |
| $378$ | $41180850109/1000000000$ | $5501249/524288$ | $379$ | $2574133383/62500000$ | $174963/16384$ |
| $380$ | $41191404223/1000000000$ | $11306007/1048576$ | $381$ | $10299165117/250000000$ | $5562693/524288$ |
| $382$ | $8240380587/200000000$ | $5555733/524288$ | $383$ | $2575445731/62500000$ | $10889525/1048576$ |
| $384$ | $41212346823/1000000000$ | $11280367/1048576$ | $385$ | $20608774193/500000000$ | $2771915/262144$ |
| $386$ | $41222736457/1000000000$ | $685321/65536$ | $387$ | $644186111/15625000$ | $11011101/1048576$ |
| $388$ | $41233072397/1000000000$ | $5645111/524288$ | $389$ | $8247644081/200000000$ | $10956695/1048576$ |
| $390$ | $10310838799/250000000$ | $11130725/1048576$ | $391$ | $20624238419/500000000$ | $10724245/1048576$ |
| $392$ | $41253585397/1000000000$ | $11380967/1048576$ | $393$ | $41258680941/1000000000$ | $5519393/524288$ |
| $394$ | $2578985221/62500000$ | $5575115/524288$ | $395$ | $41268833247/1000000000$ | $5414633/524288$ |
| $396$ | $2063694507/50000000$ | $11126995/1048576$ | $397$ | $41278934279/1000000000$ | $11175419/1048576$ |
| $398$ | $1290123929/31250000$ | $2726325/262144$ | $399$ | $41288984551/1000000000$ | $5576313/524288$ |
| $400$ | $10323497703/250000000$ | $1383971/131072$ | $401$ | $10324746143/250000000$ | $11268495/1048576$ |
| $402$ | $8260793179/200000000$ | $2801669/262144$ | $403$ | $20654467421/500000000$ | $5473981/524288$ |
| $404$ | $20656945737/500000000$ | $11297691/1048576$ | $405$ | $10329708963/250000000$ | $5547059/524288$ |
| $406$ | $41323768037/1000000000$ | $10982295/1048576$ | $407$ | $41328688089/1000000000$ | $11076595/1048576$ |
| $408$ | $20666798033/500000000$ | $11177421/1048576$ | $409$ | $4133849203/100000000$ | $2776725/262144$ |
| $410$ | $41343376037/1000000000$ | $5472215/524288$ | $411$ | $41348248147/1000000000$ | $11253813/1048576$ |
| $412$ | $646142319/15625000$ | $11002227/1048576$ | $413$ | $5169744613/125000000$ | $11160565/1048576$ |
| $414$ | $8272558733/200000000$ | $10867125/1048576$ | $415$ | $20683809379/500000000$ | $2752997/262144$ |
| $416$ | $20686216119/500000000$ | $10880613/1048576$ | $417$ | $41377234161/1000000000$ | $5551135/524288$ |
| $418$ | $41382024583/1000000000$ | $11210355/1048576$ | $419$ | $41386803557/1000000000$ | $10877071/1048576$ |
| $420$ | $2069578557/50000000$ | $5490919/524288$ | $421$ | $8279265477/200000000$ | $172769/16384$ |
| $422$ | $20700536173/500000000$ | $11224139/1048576$ | $423$ | $10351451519/250000000$ | $5474099/524288$ |
| $424$ | $10352632157/250000000$ | $11245169/1048576$ | $425$ | $8283048011/200000000$ | $2737641/262144$ |
| $426$ | $4141994041/100000000$ | $5554561/524288$ | $427$ | $2589039359/62500000$ | $5610589/524288$ |
| $428$ | $41429308109/1000000000$ | $11089103/1048576$ | $429$ | $8286795111/200000000$ | $10944541/1048576$ |
| $430$ | $8287726427/200000000$ | $695217/65536$ | $431$ | $20721638949/500000000$ | $5606593/524288$ |
| $432$ | $20723956447/500000000$ | $2764353/262144$ | $433$ | $20726268587/500000000$ | $5648065/524288$ |
| $434$ | $20728575393/500000000$ | $5504651/524288$ | $435$ | $2073087689/50000000$ | $1432843/131072$ |
| $436$ | $10366586551/250000000$ | $2805361/262144$ | $437$ | $10367732027/250000000$ | $11204945/1048576$ |
| $438$ | $20737749769/500000000$ | $5512119/524288$ | $439$ | $324062973/7812500$ | $5532943/524288$ |
| $440$ | $41484611171/1000000000$ | $5739127/524288$ | $441$ | $41489151469/1000000000$ | $346463/32768$ |
| $442$ | $20746840741/500000000$ | $339827/32768$ | $443$ | $20749100629/500000000$ | $5666799/524288$ |
| $444$ | $20751355421/500000000$ | $2789093/262144$ | $445$ | $20753605141/500000000$ | $11162643/1048576$ |
| $446$ | $20755849811/500000000$ | $11298243/1048576$ | $447$ | $41516178907/1000000000$ | $5499695/524288$ |
| $448$ | $20760324091/500000000$ | $10962501/1048576$ | $449$ | $41525107493/1000000000$ | $5486155/524288$ |
| $450$ | $41529556883/1000000000$ | $11007269/1048576$ | $451$ | $41533996397/1000000000$ | $2768573/262144$ |
| $452$ | $41538426077/1000000000$ | $11443493/1048576$ | $453$ | $41542845969/1000000000$ | $11073459/1048576$ |
| $454$ | $20773628057/500000000$ | $5480019/524288$ | $455$ | $10387914139/250000000$ | $703181/65536$ |
| $456$ | $41556047337/1000000000$ | $699643/65536$ | $457$ | $41560428499/1000000000$ | $10987285/1048576$ |
| $458$ | $20782400043/500000000$ | $5568201/524288$ | $459$ | $20784581069/500000000$ | $2804137/262144$ |
| $460$ | $41573514697/1000000000$ | $10971395/1048576$ | $461$ | $10394464451/250000000$ | $5640893/524288$ |
| $462$ | $83164383/2000000$ | $2706361/262144$ | $463$ | $20793257913/500000000$ | $11390579/1048576$ |
| $464$ | $20795415411/500000000$ | $5475505/524288$ | $465$ | $41595136529/1000000000$ | $11168499/1048576$ |
| $466$ | $20799716493/500000000$ | $11023045/1048576$ | $467$ | $41603720233/1000000000$ | $11004495/1048576$ |
| $468$ | $41607998309/1000000000$ | $11025703/1048576$ | $469$ | $8322453451/200000000$ | $10925261/1048576$ |
| $470$ | $41616527107/1000000000$ | $11068141/1048576$ | $471$ | $20810388953/500000000$ | $5430253/524288$ |
| $472$ | $41625019689/1000000000$ | $10888055/1048576$ | $473$ | $8325850499/200000000$ | $11091599/1048576$ |
| $474$ | $41633476361/1000000000$ | $2784055/262144$ | $475$ | $20818845663/500000000$ | $1419173/131072$ |
| $476$ | $20820948713/500000000$ | $10915347/1048576$ | $477$ | $41646094699/1000000000$ | $5548911/524288$ |
| $478$ | $41650283183/1000000000$ | $5559577/524288$ | $479$ | $650850983/15625000$ | $11108047/1048576$ |
| $480$ | $1666345357/40000000$ | $11013725/1048576$ | $481$ | $20831398129/500000000$ | $11328979/1048576$ |
| $482$ | $20833474973/500000000$ | $717447/65536$ | $483$ | $1666843801/40000000$ | $5568591/524288$ |
| $484$ | $41675231531/1000000000$ | $11182565/1048576$ | $485$ | $41679359499/1000000000$ | $11032185/1048576$ |
| $486$ | $8336695793/200000000$ | $11087183/1048576$ | $487$ | $10421897491/250000000$ | $5490851/524288$ |
| $488$ | $41691692529/1000000000$ | $1396721/131072$ | $489$ | $41695786697/1000000000$ | $11002979/1048576$ |
| $490$ | $16679949/400000$ | $11115701/1048576$ | $491$ | $41703949973/1000000000$ | $11181425/1048576$ |
| $492$ | $41708019151/1000000000$ | $10977501/1048576$ | $493$ | $20856040033/500000000$ | $11094191/1048576$ |
| $494$ | $2607258297/62500000$ | $10979491/1048576$ | $495$ | $41720177243/1000000000$ | $11238799/1048576$ |
| $496$ | $41724213571/1000000000$ | $5448325/524288$ | $497$ | $4172824177/100000000$ | $1394855/131072$ |
| $498$ | $2608266367/62500000$ | $11054259/1048576$ | $499$ | $41736273909/1000000000$ | $11021125/1048576$ |
| $500$ | $20870138957/500000000$ | $5583047/524288$ | $501$ | $16306357/390625$ | $1396589/131072$ |
| $502$ | $41748261957/1000000000$ | $10967029/1048576$ | $503$ | $20876121029/500000000$ | $11073863/1048576$ |
| $504$ | $20878107127/500000000$ | $5480483/524288$ | $505$ | $2610011161/62500000$ | $5460749/524288$ |
| $506$ | $2610258441/62500000$ | $11122655/1048576$ | $507$ | $1670723349/40000000$ | $10874601/1048576$ |
| $508$ | $41772024613/1000000000$ | $5456791/524288$ | $509$ | $41775957751/1000000000$ | $5424591/524288$ |
| $510$ | $41779883169/1000000000$ | $356651/32768$ | $511$ | $20891900449/500000000$ | $5566837/524288$ |
| $512$ | $5223463871/125000000$ | $11109855/1048576$ | $513$ | $1305987919/31250000$ | $5519737/524288$ |
| $514$ | $41795508249/1000000000$ | $2768325/262144$ | $515$ | $41799395519/1000000000$ | $11003793/1048576$ |
| $516$ | $41803275249/1000000000$ | $1402957/131072$ | $517$ | $41807147467/1000000000$ | $10886385/1048576$ |
| $518$ | $20905506101/500000000$ | $11087843/1048576$ | $519$ | $10453717371/250000000$ | $11108951/1048576$ |
| $520$ | $41818719341/1000000000$ | $10876947/1048576$ | $521$ | $41822561801/1000000000$ | $1392067/131072$ |
| $522$ | $41826396893/1000000000$ | $2993611/262144$ | $523$ | $20915112323/500000000$ | $1435021/131072$ |
| $524$ | $20917022543/500000000$ | $11137267/1048576$ | $525$ | $41837858243/1000000000$ | $11264125/1048576$ |
| $526$ | $41841664143/1000000000$ | $5745379/524288$ | $527$ | $8369092563/200000000$ | $687895/65536$ |
| $528$ | $8369850857/200000000$ | $2800295/262144$ | $529$ | $41853038581/1000000000$ | $11389495/1048576$ |
| $530$ | $41856815731/1000000000$ | $5507349/524288$ | $531$ | $261628661/6250000$ | $11066499/1048576$ |
| $532$ | $5233043587/125000000$ | $5553633/524288$ | $533$ | $20934052283/500000000$ | $5590737/524288$ |
| $534$ | $10467963349/250000000$ | $2815387/262144$ | $535$ | $41875595211/1000000000$ | $11018207/1048576$ |
| $536$ | $1046983251/25000000$ | $10883331/1048576$ | $537$ | $41883057907/1000000000$ | $5513737/524288$ |
| $538$ | $20943389419/500000000$ | $5523907/524288$ | $539$ | $41890492859/1000000000$ | $5501631/524288$ |
| $540$ | $41894199997/1000000000$ | $11280247/1048576$ | $541$ | $1675916011/40000000$ | $699187/65536$ |
| $542$ | $41901593721/1000000000$ | $5701661/524288$ | $543$ | $41905280357/1000000000$ | $10929917/1048576$ |
| $544$ | $41908960211/1000000000$ | $11102759/1048576$ | $545$ | $41912633307/1000000000$ | $11020029/1048576$ |
| $546$ | $41916299669/1000000000$ | $11729999/1048576$ | $547$ | $20959979661/500000000$ | $11289381/1048576$ |
| $548$ | $10480903073/250000000$ | $2745401/262144$ | $549$ | $41927258601/1000000000$ | $11113309/1048576$ |
| $550$ | $20965449137/500000000$ | $11391495/1048576$ | $551$ | $5241816417/125000000$ | $2721213/262144$ |
| $552$ | $4193815781/100000000$ | $1369045/131072$ | $553$ | $41941777721/1000000000$ | $11090045/1048576$ |
| $554$ | $41945391091/1000000000$ | $10975561/1048576$ | $555$ | $8389799589/200000000$ | $1403561/131072$ |
| $556$ | $20976299153/500000000$ | $5557759/524288$ | $557$ | $41956192197/1000000000$ | $2783385/262144$ |
| $558$ | $20979889821/500000000$ | $5547609/524288$ | $559$ | $5245420083/125000000$ | $2774767/262144$ |
| $560$ | $8393387057/200000000$ | $5440849/524288$ | $561$ | $41970503529/1000000000$ | $5619635/524288$ |
| $562$ | $41974065417/1000000000$ | $5572913/524288$ | $563$ | $20988810487/500000000$ | $5903543/524288$ |
| $564$ | $41981170221/1000000000$ | $5531631/524288$ | $565$ | $2099235659/50000000$ | $11132943/1048576$ |
| $566$ | $20994124937/500000000$ | $11132419/1048576$ | $567$ | $1679671213/40000000$ | $11091317/1048576$ |
| $568$ | $8399060911/200000000$ | $5509873/524288$ | $569$ | $20999411293/500000000$ | $10924305/1048576$ |
| $570$ | $42002334439/1000000000$ | $11363939/1048576$ | $571$ | $42005840137/1000000000$ | $11260897/1048576$ |
| $572$ | $420093397/10000000$ | $708133/65536$ | $573$ | $42012833151/1000000000$ | $10854783/1048576$ |
| $574$ | $4201632051/100000000$ | $5521457/524288$ | $575$ | $42019801799/1000000000$ | $5512193/524288$ |
| $576$ | $42023277039/1000000000$ | $10920939/1048576$ | $577$ | $42026746251/1000000000$ | $11028261/1048576$ |
| $578$ | $8406041891/200000000$ | $5590391/524288$ | $579$ | $42033666673/1000000000$ | $11184081/1048576$ |
| $580$ | $1681484717/40000000$ | $11317253/1048576$ | $581$ | $42040563231/1000000000$ | $5594387/524288$ |
| $582$ | $42044002613/1000000000$ | $10913793/1048576$ | $583$ | $4204743609/100000000$ | $11196941/1048576$ |
| $584$ | $42050863683/1000000000$ | $11154183/1048576$ | $585$ | $10513571353/250000000$ | $5726733/524288$ |
| $586$ | $42057701297/1000000000$ | $2730359/262144$ | $587$ | $42061111357/1000000000$ | $1397161/131072$ |
| $588$ | $42064515613/1000000000$ | $1410393/131072$ | $589$ | $8413582817/200000000$ | $10913483/1048576$ |
| $590$ | $42071306791/1000000000$ | $11169349/1048576$ | $591$ | $5259336719/125000000$ | $5496605/524288$ |
| $592$ | $42078074987/1000000000$ | $2802265/262144$ | $593$ | $10520362629/250000000$ | $11023525/1048576$ |
| $594$ | $10521205089/250000000$ | $44955/4096$ | $595$ | $42088184529/1000000000$ | $1366691/131072$ |
| $596$ | $10522885763/250000000$ | $5551691/524288$ | $597$ | $5261861993/125000000$ | $5599167/524288$ |
| $598$ | $21049121613/500000000$ | $10950093/1048576$ | $599$ | $21050792457/500000000$ | $10905573/1048576$ |
| $600$ | $10526230257/250000000$ | $1364493/131072$ | $601$ | $42108251587/1000000000$ | $699961/65536$ |
| $602$ | $1315986769/31250000$ | $11355475/1048576$ | $603$ | $42114896111/1000000000$ | $5457481/524288$ |
| $604$ | $42118210113/1000000000$ | $692353/65536$ | $605$ | $21060759317/500000000$ | $11123167/1048576$ |
| $606$ | $4212482169/100000000$ | $10891419/1048576$ | $607$ | $421281193/10000000$ | $5581425/524288$ |
| $608$ | $21065705741/500000000$ | $11178659/1048576$ | $609$ | $42134698253/1000000000$ | $10984815/1048576$ |
| $610$ | $2633623727/62500000$ | $10950577/1048576$ | $611$ | $10535313909/250000000$ | $11175759/1048576$ |
| $612$ | $42144526283/1000000000$ | $10905461/1048576$ | $613$ | $42147791589/1000000000$ | $11167053/1048576$ |
| $614$ | $21075525787/500000000$ | $5515219/524288$ | $615$ | $42154306253/1000000000$ | $42997/4096$ |
| $616$ | $8431511129/200000000$ | $679523/65536$ | $617$ | $8432159953/200000000$ | $10933739/1048576$ |
| $618$ | $42164038633/1000000000$ | $11020977/1048576$ | $619$ | $42167272263/1000000000$ | $350063/32768$ |
| $620$ | $21085250337/500000000$ | $11171619/1048576$ | $621$ | $42173723881/1000000000$ | $11217007/1048576$ |
| $622$ | $42176941903/1000000000$ | $5549583/524288$ | $623$ | $8436030951/200000000$ | $2854295/262144$ |
| $624$ | $21091681227/500000000$ | $5570807/524288$ | $625$ | $42186565017/1000000000$ | $2812465/262144$ |
| $626$ | $2109488123/50000000$ | $5653645/524288$ | $627$ | $42192954799/1000000000$ | $1378239/131072$ |
| $628$ | $42196142051/1000000000$ | $1407841/131072$ | $629$ | $42199324231/1000000000$ | $11046193/1048576$ |
| $630$ | $10550625339/250000000$ | $5488491/524288$ | $631$ | $42205673443/1000000000$ | $11151033/1048576$ |
| $632$ | $21104420253/500000000$ | $2799511/262144$ | $633$ | $21106001281/500000000$ | $5634199/524288$ |
| $634$ | $21107579813/500000000$ | $89229/8192$ | $635$ | $8443662343/200000000$ | $683713/65536$ |
| $636$ | $10555364711/250000000$ | $10923311/1048576$ | $637$ | $42224601029/1000000000$ | $11154061/1048576$ |
| $638$ | $10556934571/250000000$ | $2845769/262144$ | $639$ | $21115435313/500000000$ | $11020189/1048576$ |
| $640$ | $4223399807/100000000$ | $5641993/524288$ | $641$ | $42237120631/1000000000$ | $1389911/131072$ |
| $642$ | $1689609533/40000000$ | $700657/65536$ | $643$ | $21121675583/500000000$ | $11047753/1048576$ |
| $644$ | $4224645917/100000000$ | $11102417/1048576$ | $645$ | $42249562351/1000000000$ | $5624719/524288$ |
| $646$ | $1690106429/40000000$ | $1379541/131072$ | $647$ | $42255754307/1000000000$ | $11265521/1048576$ |
| $648$ | $4225884311/100000000$ | $86813/8192$ | $649$ | $42261927151/1000000000$ | $5501021/524288$ |
| $650$ | $42265006443/1000000000$ | $1361091/131072$ | $651$ | $21134040501/500000000$ | $11178089/1048576$ |
| $652$ | $42271150841/1000000000$ | $11081443/1048576$ | $653$ | $5284276997/125000000$ | $11083769/1048576$ |
| $654$ | $42277276421/1000000000$ | $679739/65536$ | $655$ | $42280332189/1000000000$ | $10896811/1048576$ |
| $656$ | $82584733/1953125$ | $11157673/1048576$ | $657$ | $8457285951/200000000$ | $2729393/262144$ |
| $658$ | $2114473579/50000000$ | $1403789/131072$ | $659$ | $42292508787/1000000000$ | $2763939/262144$ |
| $660$ | $10573885347/250000000$ | $2753465/262144$ | $661$ | $42298569397/1000000000$ | $2742119/262144$ |
| $662$ | $42301592829/1000000000$ | $5572797/524288$ | $663$ | $21152305849/500000000$ | $11064783/1048576$ |
| $664$ | $42307626017/1000000000$ | $11088749/1048576$ | $665$ | $42310635799/1000000000$ | $11213319/1048576$ |
| $666$ | $42313641059/1000000000$ | $1350841/131072$ | $667$ | $42316641809/1000000000$ | $5641903/524288$ |
| $668$ | $8463927613/200000000$ | $5472023/524288$ | $669$ | $21161314919/500000000$ | $11786355/1048576$ |
| $670$ | $21162808571/500000000$ | $5536595/524288$ | $671$ | $5291074999/125000000$ | $11059657/1048576$ |
| $672$ | $42331578399/1000000000$ | $2798769/262144$ |  |  |  |
| $673$ | $42334552377/1000000000$ | $2795511/262144$ | $674$ | $42337521939/1000000000$ | $11138899/1048576$ |
| $675$ | $42340487099/1000000000$ | $11356549/1048576$ | $676$ | $4234344787/100000000$ | $11178247/1048576$ |
| $677$ | $42346404263/1000000000$ | $11255139/1048576$ | $678$ | $21174678147/500000000$ | $5637195/524288$ |
| $679$ | $42352303973/1000000000$ | $11169009/1048576$ | $680$ | $21177623657/500000000$ | $84951/8192$ |
| $681$ | $4235818633/100000000$ | $11195633/1048576$ | $682$ | $42361121033/1000000000$ | $11049767/1048576$ |
| $683$ | $42364051437/1000000000$ | $10995727/1048576$ | $684$ | $42366977553/1000000000$ | $351263/32768$ |
| $685$ | $21184949697/500000000$ | $10908297/1048576$ | $686$ | $42372816973/1000000000$ | $5461401/524288$ |
| $687$ | $21187865151/500000000$ | $11039339/1048576$ | $688$ | $42378639393/1000000000$ | $5633513/524288$ |
| $689$ | $2119077213/50000000$ | $11564825/1048576$ | $690$ | $42384444913/1000000000$ | $2762543/262144$ |
| $691$ | $8477468273/200000000$ | $5562425/524288$ | $692$ | $42390233629/1000000000$ | $10917037/1048576$ |
| $693$ | $10598280429/250000000$ | $11236639/1048576$ | $694$ | $42396005639/1000000000$ | $2714833/262144$ |
| $695$ | $42398885409/1000000000$ | $10968699/1048576$ | $696$ | $21200880519/500000000$ | $2730213/262144$ |
| $697$ | $42404632539/1000000000$ | $5635607/524288$ | $698$ | $42407499923/1000000000$ | $170861/16384$ |
| $699$ | $21205181601/500000000$ | $11001807/1048576$ | $700$ | $10603305597/250000000$ | $11432147/1048576$ |
| $701$ | $10604019373/250000000$ | $1366629/131072$ | $702$ | $21209464263/500000000$ | $2814827/262144$ |
| $703$ | $42421775501/1000000000$ | $11161963/1048576$ | $704$ | $4242461843/100000000$ | $5636209/524288$ |
| $705$ | $42427457323/1000000000$ | $5451281/524288$ | $706$ | $42430292193/1000000000$ | $5573631/524288$ |
| $707$ | $42433123049/1000000000$ | $2758581/262144$ | $708$ | $8487189981/200000000$ | $341563/32768$ |
| $709$ | $42438772771/1000000000$ | $1376771/131072$ | $710$ | $21220795829/500000000$ | $11033611/1048576$ |
| $711$ | $42444406577/1000000000$ | $691099/65536$ | $712$ | $2122360877/50000000$ | $2711473/262144$ |
| $713$ | $21225012279/500000000$ | $11363461/1048576$ | $714$ | $21226413821/500000000$ | $2730157/262144$ |
| $715$ | $42455626803/1000000000$ | $11531715/1048576$ | $716$ | $10614605513/250000000$ | $2775937/262144$ |
| $717$ | $42461213399/1000000000$ | $11162741/1048576$ | $718$ | $5308000107/125000000$ | $1407841/131072$ |
| $719$ | $42466784433/1000000000$ | $1430293/131072$ | $720$ | $21234782071/500000000$ | $5476583/524288$ |
| $721$ | $5309042499/125000000$ | $11233089/1048576$ | $722$ | $8495022399/200000000$ | $1384161/131072$ |
| $723$ | $21238940081/500000000$ | $11043885/1048576$ | $724$ | $21240322251/500000000$ | $5466429/524288$ |
| $725$ | $42483405027/1000000000$ | $10904715/1048576$ | $726$ | $42486161747/1000000000$ | $11101317/1048576$ |
| $727$ | $42488914673/1000000000$ | $5514469/524288$ | $728$ | $21245831907/500000000$ | $5564467/524288$ |
| $729$ | $21247204591/500000000$ | $11202343/1048576$ | $730$ | $21248575393/500000000$ | $698057/65536$ |
| $731$ | $42499888637/1000000000$ | $10875425/1048576$ | $732$ | $21251311373/500000000$ | $10919523/1048576$ |
| $733$ | $42505353121/1000000000$ | $2753231/262144$ | $734$ | $1700323191/40000000$ | $11075003/1048576$ |
| $735$ | $10627700679/250000000$ | $5709433/524288$ | $736$ | $8502704391/200000000$ | $344359/32768$ |
| $737$ | $21258118751/500000000$ | $5481479/524288$ | $738$ | $42518949367/1000000000$ | $11129567/1048576$ |
| $739$ | $1063041439/25000000$ | $5492043/524288$ | $740$ | $4252436209/100000000$ | $11297487/1048576$ |
| $741$ | $5315882871/125000000$ | $5639865/524288$ | $742$ | $10632440051/250000000$ | $2781441/262144$ |
| $743$ | $42532453807/1000000000$ | $11351545/1048576$ | $744$ | $42535143787/1000000000$ | $5583217/524288$ |
| $745$ | $21268915077/500000000$ | $11090657/1048576$ | $746$ | $21270256459/500000000$ | $5530595/524288$ |
| $747$ | $5317899011/125000000$ | $11050147/1048576$ | $748$ | $21272933837/500000000$ | $5529669/524288$ |
| $749$ | $8509707937/200000000$ | $2815095/262144$ | $750$ | $42551208131/1000000000$ | $11702553/1048576$ |
| $751$ | $42553873021/1000000000$ | $5729615/524288$ | $752$ | $21278267183/500000000$ | $11504097/1048576$ |
| $753$ | $42559192173/1000000000$ | $11064795/1048576$ | $754$ | $21280923227/500000000$ | $10847869/1048576$ |
| $755$ | $665070269/15625000$ | $11058823/1048576$ | $756$ | $4256714447/100000000$ | $10987099/1048576$ |
| $757$ | $665152941/15625000$ | $2756035/262144$ | $758$ | $42572428489/1000000000$ | $702345/65536$ |
| $759$ | $5321883159/125000000$ | $1356129/131072$ | $760$ | $5322212323/125000000$ | $11100119/1048576$ |
| $761$ | $42580328433/1000000000$ | $5539491/524288$ | $762$ | $42582954829/1000000000$ | $10967685/1048576$ |
| $763$ | $2129278889/50000000$ | $5504343/524288$ | $764$ | $2661762331/62500000$ | $5545047/524288$ |
| $765$ | $8518162677/200000000$ | $5529473/524288$ | $766$ | $42593426057/1000000000$ | $5594381/524288$ |
| $767$ | $1064900883/25000000$ | $5508679/524288$ | $768$ | $1331207537/31250000$ | $11119227/1048576$ |
| $769$ | $42601243657/1000000000$ | $5502907/524288$ | $770$ | $42603842747/1000000000$ | $5456797/524288$ |
| $771$ | $8521287693/200000000$ | $11309293/1048576$ | $772$ | $21304515409/500000000$ | $343655/32768$ |
| $773$ | $8522323963/200000000$ | $11270119/1048576$ | $774$ | $8522841093/200000000$ | $10887457/1048576$ |
| $775$ | $665887309/15625000$ | $1378525/131072$ | $776$ | $21309683379/500000000$ | $11115091/1048576$ |
| $777$ | $21310971209/500000000$ | $5416869/524288$ | $778$ | $21312257383/500000000$ | $2791569/262144$ |
| $779$ | $42627083809/1000000000$ | $676819/65536$ | $780$ | $42629649557/1000000000$ | $5570521/524288$ |
| $781$ | $42632212017/1000000000$ | $5497697/524288$ | $782$ | $42634771199/1000000000$ | $11125337/1048576$ |
| $783$ | $4263732711/100000000$ | $5518293/524288$ | $784$ | $21319939879/500000000$ | $85465/8192$ |
| $785$ | $42642429153/1000000000$ | $356021/32768$ | $786$ | $21322487651/500000000$ | $10924949/1048576$ |
| $787$ | $21323759107/500000000$ | $10868097/1048576$ | $788$ | $42650057897/1000000000$ | $681983/65536$ |
| $789$ | $42652594359/1000000000$ | $11201033/1048576$ | $790$ | $42655127609/1000000000$ | $11074645/1048576$ |
| $791$ | $42657657653/1000000000$ | $11089505/1048576$ | $792$ | $42660184501/1000000000$ | $2738777/262144$ |
| $793$ | $42662708161/1000000000$ | $11048979/1048576$ | $794$ | $266657679/6250000$ | $10942407/1048576$ |
| $795$ | $42667745947/1000000000$ | $11223303/1048576$ | $796$ | $42670260089/1000000000$ | $10985739/1048576$ |
| $797$ | $1706910843/40000000$ | $10971319/1048576$ | $798$ | $42675278913/1000000000$ | $10944663/1048576$ |
| $799$ | $42677783609/1000000000$ | $5402415/524288$ | $800$ | $42680285173/1000000000$ | $5569217/524288$ |
| $801$ | $10670695903/250000000$ | $10992455/1048576$ | $802$ | $42685278933/1000000000$ | $11654711/1048576$ |
| $803$ | $21343885573/500000000$ | $5349263/524288$ | $804$ | $1334070633/31250000$ | $11453133/1048576$ |
| $805$ | $1334148321/31250000$ | $2777573/262144$ | $806$ | $42695229203/1000000000$ | $10982911/1048576$ |
| $807$ | $21348854527/500000000$ | $10954315/1048576$ | $808$ | $8540037167/200000000$ | $10747727/1048576$ |
| $809$ | $1334458111/31250000$ | $5544153/524288$ | $810$ | $42705130213/1000000000$ | $10956767/1048576$ |
| $811$ | $21353798913/500000000$ | $11070051/1048576$ | $812$ | $21355031199/500000000$ | $5519091/524288$ |
| $813$ | $42712523937/1000000000$ | $11182115/1048576$ | $814$ | $854299649/20000000$ | $10955863/1048576$ |
| $815$ | $5339679743/125000000$ | $1358303/131072$ | $816$ | $10679972607/250000000$ | $2775625/262144$ |
| $817$ | $42722339907/1000000000$ | $1370399/131072$ | $818$ | $42724786391/1000000000$ | $5573569/524288$ |
| $819$ | $8545445977/200000000$ | $11185765/1048576$ | $820$ | $21364835199/500000000$ | $11217815/1048576$ |
| $821$ | $42732107937/1000000000$ | $11084305/1048576$ | $822$ | $10683635627/250000000$ | $707609/65536$ |
| $823$ | $42736974119/1000000000$ | $1382279/131072$ | $824$ | $42739402777/1000000000$ | $11136425/1048576$ |
| $825$ | $4274182849/100000000$ | $11090985/1048576$ | $826$ | $8548850253/200000000$ | $5628189/524288$ |
| $827$ | $10686667777/250000000$ | $5539631/524288$ | $828$ | $21374544013/500000000$ | $5458611/524288$ |
| $829$ | $10687875507/250000000$ | $5592531/524288$ | $830$ | $42753913119/1000000000$ | $694465/65536$ |
| $831$ | $42756321307/1000000000$ | $11096769/1048576$ | $832$ | $42758726599/1000000000$ | $2769283/262144$ |
| $833$ | $21380564501/500000000$ | $2848281/262144$ | $834$ | $21381764261/500000000$ | $5576981/524288$ |
| $835$ | $42765925167/1000000000$ | $11101645/1048576$ | $836$ | $1336509967/31250000$ | $5523507/524288$ |
| $837$ | $42770709859/1000000000$ | $698091/65536$ | $838$ | $42773097919/1000000000$ | $1370153/131072$ |
| $839$ | $42775483131/1000000000$ | $11156127/1048576$ | $840$ | $42777865501/1000000000$ | $2723203/262144$ |
| $841$ | $21390122519/500000000$ | $5816725/524288$ | $842$ | $21391310873/500000000$ | $2815543/262144$ |
| $843$ | $21392497817/500000000$ | $2719127/262144$ | $844$ | $42787366707/1000000000$ | $5607487/524288$ |
| $845$ | $10697433743/250000000$ | $11203999/1048576$ | $846$ | $42792100437/1000000000$ | $11032847/1048576$ |
| $847$ | $42794463107/1000000000$ | $11149657/1048576$ | $848$ | $42796822989/1000000000$ | $2754345/262144$ |
| $849$ | $4279918009/100000000$ | $2820877/262144$ | $850$ | $42801534417/1000000000$ | $11032335/1048576$ |
| $851$ | $1712155439/40000000$ | $2754485/262144$ | $852$ | $42806234771/1000000000$ | $5475675/524288$ |
| $853$ | $42808580813/1000000000$ | $2755243/262144$ | $854$ | $8562184821/200000000$ | $5472251/524288$ |
| $855$ | $8562652931/200000000$ | $10995647/1048576$ | $856$ | $4281560247/100000000$ | $43301/4096$ |
| $857$ | $8563587511/200000000$ | $11105479/1048576$ | $858$ | $42820269917/1000000000$ | $10974933/1048576$ |
| $859$ | $21411299781/500000000$ | $5485611/524288$ | $860$ | $1338278953/31250000$ | $2735219/262144$ |
| $861$ | $21413625363/500000000$ | $11067629/1048576$ | $862$ | $42829572259/1000000000$ | $1374397/131072$ |
| $863$ | $428318911/10000000$ | $11095859/1048576$ | $864$ | $8566841451/200000000$ | $10971035/1048576$ |
| $865$ | $42836520731/1000000000$ | $10881949/1048576$ | $866$ | $8567766307/200000000$ | $2738171/262144$ |
| $867$ | $42841139671/1000000000$ | $11004845/1048576$ | $868$ | $42843445147/1000000000$ | $10866671/1048576$ |
| $869$ | $167366203/3906250$ | $11091143/1048576$ | $870$ | $42848048141/1000000000$ | $11177449/1048576$ |
| $871$ | $42850345671/1000000000$ | $2708739/262144$ | $872$ | $8570528113/200000000$ | $5605487/524288$ |
| $873$ | $42854932829/1000000000$ | $11009127/1048576$ | $874$ | $42857222469/1000000000$ | $5514405/524288$ |
| $875$ | $4285950949/100000000$ | $2774589/262144$ | $876$ | $42861793899/1000000000$ | $2758381/262144$ |
| $877$ | $21432037851/500000000$ | $5599017/524288$ | $878$ | $8573270981/200000000$ | $10935205/1048576$ |
| $879$ | $42868631513/1000000000$ | $11074619/1048576$ | $880$ | $42870905533/1000000000$ | $5491629/524288$ |
| $881$ | $42873176969/1000000000$ | $11121413/1048576$ | $882$ | $4287544583/100000000$ | $11071361/1048576$ |
| $883$ | $42877712119/1000000000$ | $1375745/131072$ | $884$ | $42879975843/1000000000$ | $2719697/262144$ |
| $885$ | $2680139813/62500000$ | $5428879/524288$ | $886$ | $42884495619/1000000000$ | $5490351/524288$ |
| $887$ | $21443375841/500000000$ | $11019667/1048576$ | $888$ | $10722251301/250000000$ | $10863799/1048576$ |
| $889$ | $42891256189/1000000000$ | $5730463/524288$ | $890$ | $42893504643/1000000000$ | $11107593/1048576$ |
| $891$ | $42895750573/1000000000$ | $10906265/1048576$ | $892$ | $42897993983/1000000000$ | $11141085/1048576$ |
| $893$ | $42900234879/1000000000$ | $10960297/1048576$ | $894$ | $10725618317/250000000$ | $5593533/524288$ |
| $895$ | $21452354577/500000000$ | $5397063/524288$ | $896$ | $2681683909/62500000$ | $5598937/524288$ |
| $897$ | $21454586721/500000000$ | $5593981/524288$ | $898$ | $21455700927/500000000$ | $5476651/524288$ |
| $899$ | $42913627787/1000000000$ | $10775393/1048576$ | $900$ | $10728962811/250000000$ | $2712149/262144$ |
| $901$ | $42918072233/1000000000$ | $2774555/262144$ | $902$ | $21460145379/500000000$ | $5463653/524288$ |
| $903$ | $5365313353/125000000$ | $2720819/262144$ | $904$ | $21462360219/500000000$ | $5412557/524288$ |
| $905$ | $8585386321/200000000$ | $5386895/524288$ | $906$ | $4292914033/100000000$ | $5498469/524288$ |
| $907$ | $21465673309/500000000$ | $10848921/1048576$ | $908$ | $1717342019/40000000$ | $5572039/524288$ |
| $909$ | $21467875953/500000000$ | $1350295/131072$ | $910$ | $42937950917/1000000000$ | $2806535/262144$ |
| $911$ | $5367518439/125000000$ | $11117975/1048576$ | $912$ | $21471170849/500000000$ | $5550377/524288$ |
| $913$ | $42944533479/1000000000$ | $10747705/1048576$ | $914$ | $42946722861/1000000000$ | $5337009/524288$ |
| $915$ | $5368613731/125000000$ | $5193713/524288$ | $916$ | $42951094447/1000000000$ | $1291075/131072$ |
| $917$ | $21476638331/500000000$ | $5162133/524288$ | $918$ | $42955456499/1000000000$ | $637999/65536$ |
| $919$ | $21478816981/500000000$ | $5217049/524288$ | $920$ | $21479904529/500000000$ | $5113847/524288$ |
| $921$ | $4296198179/100000000$ | $1289405/131072$ | $922$ | $8592830433/200000000$ | $10361717/1048576$ |
| $923$ | $42966320187/1000000000$ | $10444373/1048576$ | $924$ | $42968485861/1000000000$ | $10499705/1048576$ |
| $925$ | $42970649193/1000000000$ | $10329189/1048576$ | $926$ | $42972810187/1000000000$ | $10266751/1048576$ |
| $927$ | $42974968849/1000000000$ | $10335227/1048576$ | $928$ | $42977125183/1000000000$ | $10692919/1048576$ |
| $929$ | $8595855839/200000000$ | $9852085/1048576$ | $930$ | $4298143089/100000000$ | $4872539/524288$ |
| $931$ | $2686473767/62500000$ | $625457/65536$ | $932$ | $42985727347/1000000000$ | $5123575/524288$ |
| $933$ | $42987872119/1000000000$ | $2491187/262144$ | $934$ | $21495007297/500000000$ | $5004047/524288$ |
| $935$ | $5374019347/125000000$ | $4971119/524288$ | $936$ | $42994292671/1000000000$ | $9864045/1048576$ |
| $937$ | $21498214141/500000000$ | $9877419/1048576$ | $938$ | $2687410101/62500000$ | $9752465/1048576$ |
| $939$ | $10750173169/250000000$ | $10113577/1048576$ | $940$ | $10750705367/250000000$ | $311935/32768$ |
| $941$ | $43004947997/1000000000$ | $2506571/262144$ | $942$ | $43007072267/1000000000$ | $4867763/524288$ |
| $943$ | $43009194283/1000000000$ | $5010713/524288$ | $944$ | $860226281/20000000$ | $2469669/262144$ |
| $945$ | $43013431573/1000000000$ | $4895037/524288$ | $946$ | $5376943357/125000000$ | $9695871/1048576$ |
| $947$ | $84018867/1953125$ | $9848279/1048576$ | $948$ | $21509885361/500000000$ | $4875083/524288$ |
| $949$ | $8604375863/200000000$ | $9782785/1048576$ | $950$ | $43023985687/1000000000$ | $4887263/524288$ |
| $951$ | $43026089843/1000000000$ | $9635619/1048576$ | $952$ | $43028191787/1000000000$ | $77281/8192$ |
| $953$ | $1721211661/40000000$ | $9878917/1048576$ | $954$ | $43032389061/1000000000$ | $4945189/524288$ |
| $955$ | $43034484399/1000000000$ | $9696763/1048576$ | $956$ | $5379572193/125000000$ | $2432603/262144$ |
| $957$ | $43038668501/1000000000$ | $9778977/1048576$ | $958$ | $21520378637/500000000$ | $9703939/1048576$ |
| $959$ | $43042843867/1000000000$ | $4884101/524288$ | $960$ | $43044928287/1000000000$ | $2410093/262144$ |
| $961$ | $5380876317/125000000$ | $2806681/262144$ | $962$ | $43049090619/1000000000$ | $2753775/262144$ |
| $963$ | $43051168541/1000000000$ | $10824315/1048576$ | $964$ | $43053244307/1000000000$ | $2795765/262144$ |
| $965$ | $269095737/6250000$ | $11033709/1048576$ | $966$ | $21528694693/500000000$ | $11019801/1048576$ |
| $967$ | $43059458709/1000000000$ | $2798263/262144$ | $968$ | $10765381473/250000000$ | $10870491/1048576$ |
| $969$ | $43063590941/1000000000$ | $696723/65536$ | $970$ | $43065653861/1000000000$ | $10879005/1048576$ |
| $971$ | $21533857327/500000000$ | $10771965/1048576$ | $972$ | $43069773327/1000000000$ | $11171793/1048576$ |
| $973$ | $21535914941/500000000$ | $10991803/1048576$ | $974$ | $1722955373/40000000$ | $5497121/524288$ |
| $975$ | $2153796833/50000000$ | $11151409/1048576$ | $976$ | $4307798689/100000000$ | $5505231/524288$ |
| $977$ | $21540017511/500000000$ | $11103275/1048576$ | $978$ | $21541040529/500000000$ | $10857659/1048576$ |
| $979$ | $43084125003/1000000000$ | $10880939/1048576$ | $980$ | $43086166861/1000000000$ | $1385129/131072$ |
| $981$ | $43088206637/1000000000$ | $2796357/262144$ | $982$ | $21545122167/500000000$ | $2762721/262144$ |
| $983$ | $21546139979/500000000$ | $11175017/1048576$ | $984$ | $5386789189/125000000$ | $5701277/524288$ |
| $985$ | $8619269/200000$ | $5475287/524288$ | $986$ | $43098374427/1000000000$ | $10986933/1048576$ |
| $987$ | $10775100449/250000000$ | $11147213/1048576$ | $988$ | $43102427113/1000000000$ | $10785083/1048576$ |
| $989$ | $43104450381/1000000000$ | $10909557/1048576$ | $990$ | $10776617901/250000000$ | $11269727/1048576$ |
| $991$ | $21554245393/500000000$ | $5557119/524288$ | $992$ | $10777626983/250000000$ | $2855249/262144$ |
| $993$ | $21556261523/500000000$ | $10800635/1048576$ | $994$ | $43114536131/1000000000$ | $11086307/1048576$ |
| $995$ | $5389568399/125000000$ | $11310245/1048576$ | $996$ | $43118556233/1000000000$ | $10858253/1048576$ |
| $997$ | $21560281629/500000000$ | $11083145/1048576$ | $998$ | $4312256827/100000000$ | $10979681/1048576$ |
| $999$ | $1724982851/40000000$ | $2742867/262144$ | $1000$ | $10781643069/250000000$ | $10929675/1048576$ |
| $1001$ | $10782142819/250000000$ | $10879913/1048576$ | $1002$ | $43130568281/1000000000$ | $11116511/1048576$ |
| $1003$ | $21566281647/500000000$ | $5464265/524288$ | $1004$ | $21567278159/500000000$ | $5466925/524288$ |
| $1005$ | $43136547359/1000000000$ | $1374491/131072$ | $1006$ | $43138536419/1000000000$ | $10878713/1048576$ |
| $1007$ | $43140523503/1000000000$ | $171455/16384$ | $1008$ | $8628501723/200000000$ | $5416777/524288$ |
| $1009$ | $21572245879/500000000$ | $10914797/1048576$ | $1010$ | $43146472937/1000000000$ | $10809523/1048576$ |
| $1011$ | $10787113039/250000000$ | $1372347/131072$ | $1012$ | $43150429417/1000000000$ | $5702507/524288$ |
| $1013$ | $21576202363/500000000$ | $5566851/524288$ | $1014$ | $21577189043/500000000$ | $10972245/1048576$ |
| $1015$ | $43156349501/1000000000$ | $11095399/1048576$ | $1016$ | $21579159487/500000000$ | $11745849/1048576$ |
| $1017$ | $4316028651/100000000$ | $11136449/1048576$ | $1018$ | $2697640757/62500000$ | $1420959/131072$ |
| $1019$ | $5395526973/125000000$ | $11143063/1048576$ | $1020$ | $4316617753/100000000$ | $5583361/524288$ |
| $1021$ | $21584068677/500000000$ | $10886649/1048576$ | $1022$ | $43170095259/1000000000$ | $2704339/262144$ |
| $1023$ | $34537641/800000$ | $338897/32768$ | $1024$ | $43174005329/1000000000$ | $10961549/1048576$ |
| $1025$ | $43175957501/1000000000$ | $2745955/262144$ | $1026$ | $43177907769/1000000000$ | $10983373/1048576$ |
| $1027$ | $43179856137/1000000000$ | $5613599/524288$ | $1028$ | $4318180261/100000000$ | $10971643/1048576$ |
| $1029$ | $43183747189/1000000000$ | $11259513/1048576$ | $1030$ | $1079642247/25000000$ | $2694395/262144$ |
| $1031$ | $21593815343/500000000$ | $10979047/1048576$ | $1032$ | $4318956961/100000000$ | $11114743/1048576$ |
| $1033$ | $1349734583/31250000$ | $5394263/524288$ | $1034$ | $10798360457/250000000$ | $11015123/1048576$ |
| $1035$ | $43195375129/1000000000$ | $5509353/524288$ | $1036$ | $43197306563/1000000000$ | $5461359/524288$ |
| $1037$ | $21599618067/500000000$ | $11064857/1048576$ | $1038$ | $8640232769/200000000$ | $11034573/1048576$ |
| $1039$ | $432030897/10000000$ | $11332567/1048576$ | $1040$ | $21602506851/500000000$ | $10795029/1048576$ |
| $1041$ | $8641387171/200000000$ | $355661/32768$ | $1042$ | $21604428081/500000000$ | $10973985/1048576$ |
| $1043$ | $10802693657/250000000$ | $177501/16384$ | $1044$ | $8642538251/200000000$ | $5553799/524288$ |
| $1045$ | $21607303023/500000000$ | $5654987/524288$ | $1046$ | $43216519007/1000000000$ | $5517539/524288$ |
| $1047$ | $43218430139/1000000000$ | $10796435/1048576$ | $1048$ | $43220339447/1000000000$ | $5486127/524288$ |
| $1049$ | $21611123467/500000000$ | $11130781/1048576$ | $1050$ | $10806038151/250000000$ | $10895813/1048576$ |
| $1051$ | $43226056459/1000000000$ | $5471931/524288$ | $1052$ | $5403494813/125000000$ | $2718579/262144$ |
| $1053$ | $21614929371/500000000$ | $5419631/524288$ | $1054$ | $5403969647/125000000$ | $2766763/262144$ |
| $1055$ | $43233653809/1000000000$ | $2772361/262144$ | $1056$ | $21617774323/500000000$ | $2736987/262144$ |
| $1057$ | $43237441689/1000000000$ | $10944305/1048576$ | $1058$ | $21619666471/500000000$ | $5472527/524288$ |
| $1059$ | $43241222409/1000000000$ | $678297/65536$ | $1060$ | $10810777523/250000000$ | $11385605/1048576$ |
| $1061$ | $8648999199/200000000$ | $2816533/262144$ | $1062$ | $43246880121/1000000000$ | $1360497/131072$ |
| $1063$ | $21624381237/500000000$ | $5491691/524288$ | $1064$ | $43250643057/1000000000$ | $10950687/1048576$ |
| $1065$ | $21626260937/500000000$ | $5497107/524288$ | $1066$ | $43254398927/1000000000$ | $5548771/524288$ |
| $1067$ | $2162813711/50000000$ | $10770513/1048576$ | $1068$ | $43258147757/1000000000$ | $11037667/1048576$ |
| $1069$ | $2163000977/50000000$ | $11108223/1048576$ | $1070$ | $43261889573/1000000000$ | $11244835/1048576$ |
| $1071$ | $43263757859/1000000000$ | $10928545/1048576$ | $1072$ | $43265624401/1000000000$ | $11034431/1048576$ |
| $1073$ | $43267489203/1000000000$ | $5403953/524288$ | $1074$ | $10817338067/250000000$ | $2773687/262144$ |
| $1075$ | $43271213599/1000000000$ | $2751703/262144$ | $1076$ | $43273073199/1000000000$ | $10715151/1048576$ |
| $1077$ | $338085399/7812500$ | $10877831/1048576$ | $1078$ | $43276787221/1000000000$ | $10939215/1048576$ |
| $1079$ | $2704915103/62500000$ | $2698007/262144$ | $1080$ | $21640247179/500000000$ | $11421287/1048576$ |
| $1081$ | $43282345353/1000000000$ | $2676239/262144$ | $1082$ | $10821048659/250000000$ | $5528425/524288$ |
| $1083$ | $10821510553/250000000$ | $5498531/524288$ | $1084$ | $21643944041/500000000$ | $10888899/1048576$ |
| $1085$ | $173158929/4000000$ | $10976921/1048576$ | $1086$ | $43291574719/1000000000$ | $2760873/262144$ |
| $1087$ | $10823353873/250000000$ | $11283295/1048576$ | $1088$ | $10823813643/250000000$ | $10872607/1048576$ |
| $1089$ | $43297091963/1000000000$ | $11010481/1048576$ | $1090$ | $10824731917/250000000$ | $5565003/524288$ |
| $1091$ | $43300761689/1000000000$ | $10800203/1048576$ | $1092$ | $4330259403/100000000$ | $10946271/1048576$ |
| $1093$ | $21652212347/500000000$ | $5618469/524288$ | $1094$ | $10826563421/250000000$ | $5516723/524288$ |
| $1095$ | $21654040501/500000000$ | $5505973/524288$ | $1096$ | $43309906653/1000000000$ | $1373493/131072$ |
| $1097$ | $21655865319/500000000$ | $11230657/1048576$ | $1098$ | $21656776481/500000000$ | $11061381/1048576$ |
| $1099$ | $21657686813/500000000$ | $2788089/262144$ | $1100$ | $8663438527/200000000$ | $2707239/262144$ |
| $1101$ | $43319009991/1000000000$ | $10754441/1048576$ | $1102$ | $43320825697/1000000000$ | $5621771/524288$ |
| $1103$ | $10830659939/250000000$ | $10862469/1048576$ | $1104$ | $43324452171/1000000000$ | $5463279/524288$ |

To use this table, first form the matching difference $L_p/2-C_p$ at the same carrier, take its minimum over the selected carriers, and then subtract the complete crossing loss $1435648021/344064000$ once. The minimum on $913\le|p|\le928$ is at boundary carrier $p=913$ and gives $303199407416791/43008000000000>7$ after that debit. The minimum on $897\le|p|\le912$ occurs at interior carrier $p=910$; the minimum on $881\le|p|\le896$ occurs at interior carrier $p=889$; the minimum on $865\le|p|\le880$ occurs at interior carrier $p=872$; the minimum on $849\le|p|\le864$ occurs at boundary carrier $p=849$; the minimum on $833\le|p|\le848$ occurs at interior carrier $p=841$; the minimum on $817\le|p|\le832$ occurs at interior carrier $p=822$; the minimum on $801\le|p|\le816$ occurs at interior carrier $p=802$; the minimum on $785\le|p|\le800$ occurs at boundary carrier $p=785$; the minimum on $769\le|p|\le784$ occurs at interior carrier $p=771$; the minimum on $753\le|p|\le768$ occurs at interior carrier $p=758$; the minimum for $737\le|p|\le752$ occurs at interior carrier $p=750$; the minimum for $721\le|p|\le736$ remains at $p=735$, while $705\le|p|\le720$ retains its minimum at $p=715$, and the preceding band $689\le|p|\le704$ retains its minimum at $p=689$; the two preceding bands $673\le|p|\le688$, $657\le|p|\le672$ retain their minima at $p=675$, $p=669$, respectively, and the cumulative prefix still has its minimum at $p=3$. On $945\le|p|\le960$, the minimum is at $p=952$ and gives $42512122945331/5376000000000>79/10$ after one debit; the preceding $p=932$ floor $>15/2$ on $929\le|p|\le944$ is unchanged. On $961\le|p|\le976$, the minimum is at $p=961$ and gives $71438952594661/10752000000000>33/5$ after one debit; the stronger preceding floor $>79/10$ on $945\le|p|\le960$ is unchanged. The table does not replace the analytic Gamma, compression and crossing-operator suppliers.

For $993\le p\le1008$, the original unweighted gate passes in all $90112$ scalar rows without refining weights. At $p=995$, $B_0=427612779442$, $H_p=2337734471518$, the least root is $k_p=11193359$ and $K=17221900$. The minimum matching endpoint is $22061022058983/2048000000000$; one complete crossing debit gives $283825460613643/43008000000000>659/100$. Production retains all $253800448$ upper-triangle entries; separate arbitrary-precision checks cover $9680$ first-square and $80$ fourth-power entries. These samples are not an independent complete replay. The full Gamma head and tail, independent logarithm enclosure, $322$ signed terms, primitive corrections, ordered products, finite endpoints and integer guards remain intact. This is a manual certificate (`ARGUED`), without new Lean verification.

For $1009\le p\le1024$, the weakest matching endpoint is at interior carrier $p=1016$, namely $21253007301251/2048000000000$. One complete crossing debit gives $266857150701271/43008000000000>31/5$, with strict margin $207550701271/43008000000000$. The original parameters are $B_0=498871557048$, $H_p=2333183013223$, $k_p=11628963$ and $K=17243801$. The original unweighted fourth-power test passes all $90112$ rows; complete production retains $253800448$ upper-triangle entries, with separate arbitrary-precision samples of $9680$ first-square and $80$ fourth-power entries. These samples are not an independent complete numerical replay. The complete Gamma head and logarithmic tail, independent enclosures with explicit remainders, all $322$ signed terms, primitive corrections, both finite endpoints, ordered products and integer guards remain intact. See the [original sources, complete row receipts and rational target proof](https://github.com/the-omega-institute/trureturing-experiments/tree/ce0ab94084f1522993e0ec0d7a92591fef265265/experiments/cm-eleven-sector/p1009-1024). This is a manual certificate (`ARGUED`), without Lean verification.
