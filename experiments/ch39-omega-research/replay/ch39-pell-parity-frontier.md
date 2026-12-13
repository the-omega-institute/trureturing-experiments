# Sharp parity frontiers on the two-region Pell panel

At matched yield \(h=1/2\), a communicating classical record can achieve parity score \(1\). Separate local responses with conjunctive acceptance have sharp score \((2+1/\sqrt{2})/3\). All three positive-yield parity controls have success effect \(hI\) in every context and fair accepted signs on each wing for every probe. The original paired-sign score has the same frontier and the same optimal accepted-pair and global-reject laws in the two classes. [Book #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453) · [Experiments #3760](https://github.com/the-omega-institute/trureturing-experiments/pull/3760)

## Preparation, settings and counts

Use the four-dimensional complex code in the signed \(U\) coordinates, with \(a_0=-Z,\ a_1=X,\ b_0=Z,\ b_1=-X\). The referee draws one of the sixteen trusted preparations
\[
\Pi_{ij}^{s,t}=\frac{I_2+s a_i}{2}\otimes \frac{I_2+t b_j}{2},
\qquad i,j\in\{0,1\},\quad s,t\in\{-1,1\},
\]
uniformly and keeps its labels private. The device may measure the entire code with one upstream POVM and share its classical record. After that measurement, fresh independent uniform settings \(x,y\in\{0,1\}\) go to the terminals. The record is their sole preparation-dependent information. For the local class, each wing uses only its own setting, the record and presampled randomness to return a sign and an acceptance flag. The referee accepts when both flags allow it. For the communicating class, both settings and the record can control retention and both outputs. [Panel and signed coordinates](ch39-pell-two-region-compatibility.md) · [Original matched-score model](ch39-pell-upstream-retention.md)

Put \(c=(x,y)\), \(e=x\oplus y\), and \(D_e=a_e\otimes b_0\). Let \(M_*=1\) when \((i,j)=(e,0)\). A parity win \(C_*=1\) requires acceptance \(A=1\) and two reported signs \(\alpha,\beta\) satisfying \(\alpha\beta=st\). Accepted erasures count in \(A\) and count as misses. The score uses
\[
h=\Pr(A=1\mid M_*=1),\qquad
w=\Pr(C_*=1\mid M_*=1),\qquad
S_*=\frac{w}{h}\quad(h>0).
\]
Each context selects four probes summing to \(I\), and \(\Pr(M_*=1)=1/4\). The original match rule \((i,j)=c\) has the same averages. If \(H_c\) is the acceptance effect of context \(c\), the common matched yield is \(\sum_c\operatorname{tr}(H_c)/16\), even for unequal \(H_c\).

## Sharp upper bounds

Refine the upstream POVM by sampling deterministic response tables conditional on its record. In the local class, sample the two local tables jointly before settings so the distribution preserves any shared randomness. Integrating over the record gives effects \(T_\omega\succeq0\) with \(\sum_\omega T_\omega=I\). For the upper bound, fill accepted erasures with fixed signs at the reporting wing. This leaves the acceptance flags intact and can increase the win count. Let \(k_\omega\) count accepted contexts and \(p_c\) be the reported parity there. The win operator for a table is
\[
L_\omega=\sum_{c\ {\rm accepted}} P_{x\oplus y}^{p_c},
\qquad P_e^p=\frac{I+pD_e}{2}=\sum_{st=p}\Pi_{e,0}^{s,t}.
\]
The refined weights give \(h=\sum_\omega k_\omega\operatorname{tr}(T_\omega)/16\) and \(w\le\sum_\omega\operatorname{tr}(T_\omega L_\omega)/16\).

The Hermitian involutions \(D_0,D_1\) anticommute. The pair of projectors \(P_0^p+P_1^q=I+(pD_0+qD_1)/2\) thus has operator norm \(1+r\), where \(r=1/\sqrt 2\). The local kept set is a product of two subsets of \(\{0,1\}\). A product of size two is an edge with one projector of each parity class. At size four the contexts split into two such edges. Any three communicating contexts contain an edge and one more projector. These facts give the following bounds on the largest eigenvalue. Size two in the communicating class can use two projectors from the same parity class.

| Accepted contexts \(k_\omega\) | 0 | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Local | 0 | 1 | \(1+r\) | | \(2+2r\) |
| Communicating | 0 | 1 | 2 | \(2+r\) | \(2+2r\) |

In the local row every entry lies below or on both \(k_\omega\) and \(1+(k_\omega-1)d\), with \(d=(1+2r)/3\). In the communicating row the two supports are \(k_\omega\) and \(2+(k_\omega-2)r\). Averaging each affine bound with the trace weights \(\operatorname{tr}(T_\omega)/4\) yields the frontiers
\[
\begin{aligned}
4w_{\rm local}(h)&=\min\{k,\ 1+(k-1)d\},\\
4w_{\rm communicating}(h)&=\min\{k,\ 2+(k-2)r\},
\qquad k=4h .
\end{aligned}
\]
The controls below attain all knots. The curves coincide for \(0\le h\le1/4\) and at \(h=1\), and separate strictly for \(1/4<h<1\). At \(h=1/2\) the local win-weight ceiling is \((2+r)/6\), giving a gap of \((1-r)/6\).

## Parity controls and laws

Reject every attempt at \(h=0\). In each positive control, sample and share an independent fair sign \(R\) before settings.

- **Local at \(h=1/4\).** Draw a uniform target context \((x_0,y_0)\) upstream. Measure the product axes that realize \(D_{x_0\oplus y_0}\) and store the product \(p\). Each wing flags its own match to the target and reports its component of \((R,Rp)\).
- **Communicating at \(h=1/2\).** Draw a uniform \(i\in\{0,1\}\) upstream, measure \(D_i\) sharply and store its parity \(p\). Accept when \(i=x\oplus y\) and report \((R,Rp)\).
- **Local at \(h=1\).** Measure the two-axis parent for Alice and sharp \(b_0\) for Bob. Multiply each Alice parent bit by Bob's bit to obtain \(u,v\in\{-1,1\}\). The resulting upstream effects are \(J_{uv}=[I+r(uD_0+vD_1)]/4\). Their positivity follows from \((uD_0+vD_1)^2=2I\), and their sum is \(I\). Alice reports \(Ru\) for \(x=0\) and \(Rv\) for \(x=1\). Bob reports \(R\) for \(y=0\) and \(Ruv\) for \(y=1\). Both flags always allow acceptance. The product is \(u\) on even contexts and \(v\) on odd contexts. [Two-axis parent](ch39-pell-upstream-retention.md#attaining-the-curve)

For the three positive controls in order, let \((h,\nu)\) be \((1/4,1),(1/2,1),(1,r)\). The accepted-pair effect is \(F_{\alpha\beta|c}=h(I+\nu\alpha\beta D_e)/4\), so the complete accepted law on any trusted probe \(\rho\) is
\[
\Pr(A=1,\alpha,\beta\mid\rho,c)=\frac h4\left(1+\nu\alpha\beta\,\operatorname{tr}(\rho D_e)\right).
\]
The global reject effect is \((1-h)I\). Summing over the opposite report gives \(hI/2\) for each individual accepted sign and hence probability \(1/2\) conditional on acceptance for every probe. On the selected rows \(\operatorname{tr}(\Pi_{e,0}^{s,t}D_e)=st\), so \(w=h(1+\nu)/2\). Preset mixtures of adjacent controls for each class interpolate linearly in \((h,w)\) and preserve the scalar success effect and the fair signs.

## Equality for the original paired-sign score

For the original match rule and score, #3760 gives \(4w_{\rm pair}\le g(4h)\) in the communicating class, where \(g\) is the polygon through \((0,0),(1,1),(2,1+r),(4,(1+r)^2)\). At \(h>0\) the score is \(w_{\rm pair}/h\). Its three positive-yield controls already factor into local flags and reports, so both classes attain every point of this frontier. [Original frontier and controls](ch39-pell-upstream-retention.md)

Fix a communicating procedure that attains this frontier exactly. For each refined table \(\omega\), write \(L_\omega^{\rm pair}\) for the sum of rank-one projectors corresponding to its accepted binary reports. If some accepted contexts have erasures, let \(m_\omega\) be the number with binary reports and \(k_\omega\) the total accepted count. Replacing the erasures by rejection in this table gives \(L_\omega^{\rm pair}\preceq g(m_\omega)I\). If \(m_\omega<k_\omega\), strict increase of \(g\) makes \(g(k_\omega)I-L_\omega^{\rm pair}\) positive definite. Equality in the frontier requires
\(\operatorname{tr}[T_\omega(g(k_\omega)I-L_\omega^{\rm pair})]=0\) for every table, because these terms and the concavity gap are all nonnegative. Hence a table with positive trace cannot accept an erasure, and every positive-trace binary table must have a singular slack.

- With zero or one accepted context, the policy already has a local realization.
- At two contexts, the top Gram eigenvalue is \(1\) plus the absolute overlap. Opposite contexts have overlap \(1/2<r\). On an edge the overlap reaches \(r\) exactly when the reports agree on the common wing and setting. The kept edge is a rectangle and those reports are local.
- At three contexts, the absolute Gram comparison in #3760 bounds the largest eigenvalue by \((5+\sqrt{17})/4<g(3)\).
- At four contexts, bound the Gram form on \(z\) by the form on \(|z|\) of the nonnegative matrix \(B\) with diagonal \(1\), edge entries \(r\) and opposite entries \(1/2\). Its constant row sum is \(g(4)\). The matrix \(g(4)I-B\) is the Laplacian of a connected positive-weight graph, so the top eigenspace of \(B\) is spanned by the constant vector. Equality requires every entry of \(|z|\) to be equal and positive, and every edge overlap to have magnitude \(r\). Each edge then agrees on the report for its shared wing setting. These agreements give two local report tables.

For every upstream effect of positive trace, choose local flags and reports with the very same accepted pairs and kept set. Using the same refined POVM preserves every accepted-pair effect and the effect of global rejection, for every input and context. The equality statement covers the observed pair and global rejection. The individual flags on rejected attempts can retain additional information.

## Experimental readout and a joint-gate control

Record the preparation labels at the referee, settings, reports, individual flags and global acceptance for every scheduled attempt. Predeclare \(M_*\) and count every selected attempt in the denominator. The half-yield target gives population \((h,w)=(1/2,1/2)\). The local contrast satisfies \(\mathbb E[C_*-dA\mid M_*=1]\le(1-d)/4\). Calibration and sequential inference for the original paired-sign score are described separately. [Experiments #3762](https://github.com/the-omega-institute/trureturing-experiments/pull/3762)

A central gate with access to both settings can implement the half-yield law by checking \(i=x\oplus y\) while the signs \((R,Rp)\) are issued locally. The reject-all, half-yield and unit-yield controls all permit local signs when the joint gate decides acceptance. Mixtures of those controls attain the communicating score frontier at every yield. To test local signs in a model with arbitrary joint gating, select \(ZZ\) for all four contexts and require \(\alpha\beta=st(-1)^{xy}\). For any fixed preparation and upstream record, the product of the four local reported parities is \(+1\), whereas the product of the four required parities is \(-1\). Complete any erased local report arbitrarily for this bound. Across the four uniform settings at most three can win, and gating can only drop wins from the unconditional win weight on the selected rows. Thus the win weight is at most \(3/4\), even with joint gating. A communicating control measures \(D_0\) upstream, always accepts and reports \((R,Rp(-1)^{xy})\). It attains unit yield and score one with fair individual signs. These are predictions for the trusted finite models. A physical test needs independent evidence for the preparations, timing and routes.

## Pinned inputs and exact replay

The four sibling inputs are carried byte-for-byte from the Experiments #3760 merge commit `5b437c99433d7606b6a9eed2059d50a9da30e7b7`, tree `4f0106e2a697b4baa0cf585579eaa39a23bcce79`. Paths below are relative to `experiments/ch39-omega-research/replay/`.

| Input | Git blob |
| --- | --- |
| [Original proof](ch39-pell-upstream-retention.md) | `0141af78be55ea0af4383bfcc8f70bf704e5db85` |
| [Original replay](ch39-pell-upstream-retention.py) | `d295bf0b328412da53b0e7acbcaa8f565dcdc590` |
| [Two-region proof](ch39-pell-two-region-compatibility.md) | `d68b271997f3d56af6ccf2fcdd20b384faa0887a` |
| [Two-region replay](ch39-pell-two-region-compatibility.py) | `d436caabe941068e788e8b9971f336603ac1532a` |

From the repository or scratch root, run

```sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-pell-parity-frontier.py
```

The replay checks the two executable input digests, then works in \(\mathbb Q(\sqrt 2)\) using only the Python standard library. It checks 162 affine operator slacks for each class and all 64 probe/context cells for each control, including the reject-all and joint-sign controls. Each cell checks all four accepted-pair probabilities, global rejection and both marginals. The replay also checks the auxiliary bound over 16 local binary sign tables and both prepared parities. For the 625 original binary policies it checks positive semidefiniteness and singularity of each \(g(k_\omega)I-L_\omega^{\rm pair}\), and verifies that precisely the singular policies reconstruct as local tables. [Replay source](ch39-pell-parity-frontier.py)

| Kept contexts | 0 | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Singular and locally factorizable | 1 | 16 | 32 | 0 | 16 |
| Strictly positive slack | 0 | 0 | 64 | 256 | 240 |
