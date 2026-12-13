# Sharp setting-leakage allowance for an upstream classical record

For Book #8453, an upstream classical record with access to a classical message about the later setting pair has the sharp matched bound
\[
\mathbb E[C-rA\mid H,M=1]\le (1-r)g(H),\qquad r=1/\sqrt 2.
\]
Here \(g(H)\) is the optimal probability of guessing the **full pair** given the message and the completed-attempt history \(H\). For a predictable cap \(\gamma(H)\ge g(H)\), the additive allowance over the independent-settings baseline \(b=(1-r)/4\) is \((1-r)(\gamma(H)-1/4)\). This is the result of R505 seat8, `retention-conditional-null-calibration`, identified through its batch report.

## Conditional source model

Use the sixteen private preparations from Experiments #3760. In the signed encoder coordinates let \(a_Z=-Z,\ a_X=X,\ b_Z=Z,\ b_X=-X\), with \(Z=\operatorname{diag}(1,-1)\) and \(X=\bigl(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\bigr)\). At every history \(H=h\), the referee draws the label \(U=(c,s,t)\) uniformly and emits precisely
\[
\Pi_c^{st}=\frac{I_2+s a_x}{2}\otimes\frac{I_2+t b_y}{2},\qquad c=(x,y)\in\{Z,X\}^2,\quad s,t\in\{-1,1\}.
\]
The label satisfies \(U\perp (L,T)\mid H\), where \(L\) is a finite classical upstream message and \(T\) is the official terminal pair. The source fixes a joint kernel \(K_h(\ell,c)=\Pr(L=\ell,T=c\mid H=h)\) with \(\sum_\ell K_h(\ell,c)=1/4\) for every \(c\). The device receives \(L\) before its measurement and learns \(T\) at the terminal response stage. Any residual premeasurement device state or private randomization is independent of \((U,T)\) conditional on \((H,L)\). The upstream device may choose any joint POVM based on \((H,L)\). It retains a classical record, and the terminal decision may use this record and both settings. [Experiments #3760, pinned model](https://github.com/the-omega-institute/trureturing-experiments/blob/5b437c99433d7606b6a9eed2059d50a9da30e7b7/experiments/ch39-omega-research/replay/ch39-pell-upstream-retention.md)

For each message with positive mass \(p_h(\ell)=\sum_c K_h(\ell,c)\), use the posterior of this fixed full joint law,
\[
\pi_{h,\ell}(c)=\frac{K_h(\ell,c)}{p_h(\ell)},\qquad
g(h)=\sum_{\ell:p_h(\ell)>0} p_h(\ell)\max_c\pi_{h,\ell}(c)
    =\sum_\ell\max_c K_h(\ell,c).
\]
The maximization chooses a single pair for each message. Use the scheduled-attempt record of #3762. Set \(M=1\) when the prepared axes equal \(T\), let \(A\) indicate acceptance, and set \(C=1\) only for a matched accepted trial returning both prepared signs. An accepted erasure contributes to \(A\) and counts as a miss for \(C\). [Experiments #3762, pinned contrast](https://github.com/the-omega-institute/trureturing-experiments/blob/6598da7c2cf6917c68eaa352294bd4ddc01106ab/experiments/ch39-omega-research/replay/ch39-pell-retention-sequential-test.md)

## Bound and attainment

At fixed \((h,\ell)\), write \(\pi_c=\pi_{h,\ell}(c)\) and \(m=\max_c\pi_c\). The private label makes the match probability \(1/4\) at every supported \((h,\ell,c)\). Thus conditioning on a match preserves the message weights and the full setting posterior, and the matched signs are uniform. Define \(u_c\) as the mean of \(C-rA\) on the four matched sign inputs when the fixed device strategy receives context \(c\).

Use the same device strategy in an auxiliary experiment with a uniform pair independent of the upstream record. In context \(c\), keep each acceptance with an independent coin of probability \(\pi_c/m\). Replacing a dropped acceptance by a reject scales both \(A\) and \(C\) by that probability in expectation. The auxiliary matched contrast is \(\sum_c\pi_c u_c/(4m)\), so the #3760 supporting line bounds it by \(b\). The actual matched contrast at \((h,\ell)\) is \(\sum_c\pi_c u_c\le (1-r)m\). Averaging over the matched message law gives the claimed bound.

To attain equality, select a most probable pair \(c_*\) from each posterior, measure its two sharp axes upstream, and keep the signed pair only when the announced axes both agree with \(c_*\). Each wing can check its own setting for the conjunction. On matched trials every acceptance is correct and both the acceptance and win probabilities are \(m\) at the given message. Hence \(\mathbb E[A\mid H,M=1]=\mathbb E[C\mid H,M=1]=g(H)\) for every admissible kernel.

## Calibrations and the XOR example

When an independent coin reveals the full pair with probability \(\varepsilon\) and sends a blank otherwise, \(g=(1+3\varepsilon)/4\) and the exact additive allowance is \(3b\varepsilon\). The replay also uses a four-message channel whose posteriors are bitwise translations of \((1/2,1/4,1/8,1/8)\) in the order \(ZZ,ZX,XZ,XX\). Its official pair is uniform and its sharp matched contrast is \((1-r)/2\).

For independent fair bits \(x,y\), encode \(Z=0\), \(X=1\), and send \(L=x\oplus y\). Each bit conditional on either message is still fair. The full posterior has two equiprobable pairs, yielding \(g=1/2\). Uniform tie-breaking between those pairs makes the sharp control's acceptance effect \(I_4/2\) and its accepted pair effects \(\Pi_c^{st}/2\) in every context. Its matched yield is \(1/2\), its accepted paired-sign score is one, and its matched contrast is \(2b\).

The same message reproduces R504 seat8's half-yield parity law using local responses. Set \(D_0=a_Z\otimes b_Z\) and \(D_1=a_X\otimes b_Z\). Measure \(D_L\) upstream for an eigenvalue \(v\). Share a fair acceptance coin and an independent fair sign \(R_0\). Both wings follow the common acceptance coin and report \((R_0,R_0v)\) on acceptance. The accepted effect for output pair \((a,b)\) is \((I_4+abD_{x\oplus y})/8\), with reject effect \(I_4/2\). The law has fair accepted signs and perfect parity on the selected \(ZZ\) preparation rows for even settings and \(XZ\) rows for odd settings.

## Sequential use

Choose the bet and any history-level cap before observing the current leakage message. A bet chosen after that message uses the bound for its actual posterior, with the same penalty for the chosen bet.

For a predictable cap \(\gamma_j\ge g(H_{j-1})\) at each history and a predictable bet \(\lambda_j\ge 0\), replace \(b\) by \(B_j=(1-r)\gamma_j\) in the #3762 process,
\[
E_n=\exp\left(\sum_{j=1}^n M_j\left[\lambda_j(C_j-rA_j-B_j)-\frac{\lambda_j^2}{8}\right]\right).
\]
On a match the contrast lies in \([-r,1-r]\) and has conditional mean at most \(B_j\). The width-one conditional Hoeffding bound gives an expected multiplier at most one on a match, and the multiplier is one on other trials. The process is a nonnegative supermartingale starting at one, so crossing \(1/\alpha\) has probability at most \(\alpha\) under the stated null. For #3762's hypothetical 4,000 matches, 2,000 acceptances and 1,901 wins with \(\lambda=4/25\), the log evidence exceeds 18 at cap \(1/4\) and equals \(-716/25\) at cap \(1/2\).

The bound uses exact trusted probes, classical setting-only leakage and a cap on the full pair given the upstream information at each history. Using it on a physical source requires establishing these premises for that source.

## Exact replay

Run the standard-library replay from the repository root.

```sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-pell-setting-leakage.py
```

The replay loads the existing Pell panel, probe matrices and Schur-complement test from [the retention frontier](ch39-pell-upstream-retention.md). For a deterministic policy let \(K\) be its accepted contexts, \(J\subseteq K\) the contexts that return a sign pair, and \(v_c\) the returned pair. The replay tests the slack
\[
\left((1-r)m+r\sum_{c\in K}\pi_c\right)I_4-\sum_{c\in J}\pi_c\Pi_c^{v_c}\succeq 0
\]
by exact Schur complements over \(\mathbb Q(\sqrt 2)\). The five channels supply eleven distinct posteriors, each checked over the \(6^4\) policies that select rejection, erasure or a sign pair in each context. The replay checks 14,256 slacks, the match-conditioned posteriors, exact sharp-control yields and wins, the 64 cells of the XOR parity law, and the two sequential log-evidence values. The analytic reduction above establishes the bound for arbitrary finite message kernels.
