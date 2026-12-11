# Partial-history coupling with a conditional two-shot count subtree

Use the pinned R131 anchor at raw radius \(s=52363/10^9\), whose uniform-prior 279-shot error floor is
\[
L=\frac{900720068887219}{18014398509481984}.
\]
The fixture \(f=(x,y,c,z)\in\{\pm1\}^4\) persists across fresh unfiltered copies and has class \(xycz\). A controller sees the 25-way fine reports, may use an independent private tape, and may stop early. Freeze the decision after stopping and pad to 279 legal ignored queries. The admissible target model has conditional joint half-\(\ell^1\) TV at most \(r\), given fixture, visible history and actual setting. Uniform fixture averaging lower-bounds the worst-fixture error.

For each private history and action, write \(p\) for the grouped Born row and \(q_s\) for the anchor row. Put
\[
d=(p-q_s)_+/s,\qquad u=(q_s-p)_+/s,\qquad m=\sum d=\sum u.
\]
For source donor mass \(D=A=14/125\) on the first 277 shots and \(D=B=6/125\) on the final two, the checked donor and recipient floors make
\[
C=\frac{p-Dd-Bu}{1-(D+B)m}
\]
a probability row. The ternary decoder with conditional rows \(d+(1-m)C\), \(u+(1-m)C\), \(C\) transports source rows \((D-t,B+t,1-D-B)\) to \(p+(t/s)(q_s-p)\) for \(t=s,r\), while retaining the anchor private successor and the uniform fine split. Mixing compatible private histories and controller tapes preserves the conditional TV bound. The source law at the anchor is \(P\), the target source law is \(R\), and the common decoder makes the uniform-fixture error a function \(g\) of the ordered source word with \(0\le g\le1\), \(\mathbb E_Pg\ge L\).

## Common prefix and the new cut

Pair \(f\) with \(f^*=(x,y,c,-z)\) and use the same tape. At every common visible prefix the actions agree. Write \(a=A-r,\ b=B+r,\ n=1-A-B\). At the z-sensitive prefix setting an active report is R in one arm and D in the other, and neutral is N in both. Form a common reference tree whose special-setting branches have unit kernels for RD, DR, NN. Within a branch draw the common report uniformly over its fine group and draw each private successor from its full conditional law. The two arms weight these kernels by \((b,a,n)\) and \((a,b,n)\), respectively.

On equal-Born prefix settings both weighted trees use the same subkernel. The R131 live menu has full transport with donor support on Born groups of mass \(A\) and recipient support on groups of mass \(B\). The two shared routing choices scale the groups \((A-s/2,B+s/2)\) by \(1\pm v\), where \(v=\lfloor2^{48}s/(2A-s)\rfloor/2^{48}\). The high group cannot increase and the low group cannot decrease. Singleton and full allocation choices share this support. For each high group, match like letters first between capacities \(a d_i,A(1-d_i)\) in the two arms and then match residual donor against residual neutral. For each low group, do the same with recipient and neutral capacities \(b u_i,B(1-u_i)\). Other live-setting groups carry neutral alone. For the idle row couple identical marks with masses \(a,b,n\). The high/low construction has joint mark row, in order DD, RR, NN, DN, RN, ND, NR,
\[
(a(1-\delta_d),b(1-\delta_u),n-A\delta_d-B\delta_u,a\delta_d,B\delta_u,a\delta_d,B\delta_u),
\]
where \(\delta_d,\delta_u\in[0,1]\) are the half-\(\ell^1\) distances of the two donor and recipient proportion rows. Each projected subrow is dominated by the corresponding full target row at every pair of private states.

The individually weighted reference measures project to dominated prefix measures in their respective arms. For each arm this follows inductively on its full history cylinders because, at every paired state, the projected update is dominated by that arm's true row, which depends only on its own full history and tape. Take the minimum of their two leaf weights relative to the same reference tree. The resulting joint submeasure is dominated by both weighted measures and has common reports. If a path has \(i_+,i_-\) occurrences of RD, DR at the special setting, its active weight factor is \(\min(b^{i_+}a^{i_-},a^{i_+}b^{i_-})=b^{\max(i_+,i_-)}a^{\min(i_+,i_-)}\). Thus the signed imbalance \(k=i_+-i_-\) suffices to factor that minimum along the path. A move toward zero in \(|k|\) has weight \(a\) and a move away has weight \(b\). Other settings leave \(k\) unchanged. The inward weight spends budget accumulated earlier in the prefix. A one-step causal coupling would have capacity at most \(b\) in either active direction. Domination here holds on full prefix projections through the leafwise minimum.

The cut is after 277 common reports. Rather than replacing the remaining tree by a recipient flag, retain its six exact two-shot count strata. Let \(z_0=(B-s)/(B-r)\) and \(y_0=(B+s)/(B+r)\). For counts \(d,u\ge0\) with \(d+u\le2\), the target suffix capacity and likelihood factor are
\[
\pi_{du}=\frac{2!}{d!\,u!\,(2-d-u)!}(B-r)^d(B+r)^u(1-2B)^{2-d-u},
\qquad
\ell_{du}=z_0^d y_0^u.
\]
At each of the final two steps retain a fine-report diagonal subkernel of mass at least \(\beta\), attaching each arm's conditional source letter and private successor. The two-step common submeasure has mass at least \(\beta^2\), with \(\beta=1-8/125-2r\) from the maximum paired Born TV and the two target-row TV budgets. For a pair of prefix likelihood upper bounds \(\ell_1,\ell_2\), the mass in which both completed likelihoods are at most \(t\) is at least
\[
\left[\beta^2-\sum_{\ell_1\ell_{du}>t}\pi_{du}
              -\sum_{\ell_2\ell_{du}>t}\pi_{du}\right]_+.
\]
This is a union bound on the two projected suffix count capacities. It does not condition the physical row on a future count. Integrating that expression from \(0\) to
\[
\theta=x_0^{27}y_0^{19},
\qquad x_0=\frac{A-s}{A-r},
\]
gives an exact lower bound on the common terminal contribution
\[
(\theta-\max(\lambda_1,\lambda_2))_+.
\]
The integral has at most twelve rational breakpoints. The suffix projections are dominated by their respective physical continuation laws conditional on each fixed joint prefix. Hence extending the common prefix measure with this suffix subkernel gives full trajectory projections dominated by the physical marginals. The same visible reports and tape force identical final decisions for opposite labels.

## Backward recurrence and exact probes

Use \(h=1+10^{-40}\lceil 10^{40}(y_0-1)/7\rceil\). The endpoint checks verify \(x_0h^3\le1\) and \(h^7\ge y_0\). A surviving prefix with score \(i\) has likelihood at most \(h^i\), with donor, recipient and neutral increments \(-3,+7,0\). Scores below \(-42\) are clamped upward, and scores above 70 are discarded. Both operations lower the common charge. Discard paths with \(|k|>10\). Initialize the two-score payoff for each imbalance with the two-shot count integral, floored on the \(10^{-30}\) grid. Apply 277 backward prefix updates taking the minimum of the imbalance-dependent special row and the four equal-Born affine corners. The recurrence floors row coefficients on the \(10^{-12}\) grid and floors each resulting value. These operations preserve the lower bound by nonnegativity. Each scaled row sums to at most \(10^{12}\), and each payoff integer is at most \(10^{26}\). The resulting bound on intermediate products and sums is \(10^{38}<2^{128}\).

On a matched full path the two error indicators sum to one. Thus the two negative-region slack contributions sum to at least the payoff \((\theta-\max(\lambda_1,\lambda_2))_+\). Averaging over the eight pairs and integrating over the tape contributes at least half the root payoff \(H\). With \(\lambda=P/R\), the positive-region slack can be dropped, giving
\[
 \mathbb E_P g-\theta\mathbb E_R g\le P(T)-\theta R(T)-H/2,\quad
 \mathbb E_R g\ge (L-P(T)+\theta R(T)+H/2)/\theta.
\]
The pinned R157 exact tail supplies the positive-part term for
\(T=\{w:P(w)>\theta R(w)\}\). It has 153923 strict cells and tie cells
\((27,17,0,2),(27,18,0,1),(27,19,0,0)\). Combining that tail with the new charge gives these exact enclosures:
\[
\begin{array}{c|c|c}
r\text{ in ppm}&
10^{30}\bigl(\text{risk lower bound}-1/20\bigr)&
\text{certificate}\\
52.36218270036&
[72744285567340,72744285567341]&\text{strict}\\
52.36218270035&
[-24662178885005,-24662178885004]&\text{fails}.
\end{array}
\]
The certified endpoint is
\[
52.36218270036\ {\rm ppm}
=\frac{1309054567509}{25000000000}\ {\rm ppm}.
\]
It is below the R159 endpoint \(52.36218270265455\) by
\[
\frac{45891}{2\cdot10^{13}}\ {\rm ppm}
=0.00000000229455\ {\rm ppm}.
\]
The inherited 280-shot policy through 104.49 ppm therefore gives minimum paid cap 280 on the closed interval from the new endpoint to 104.49 ppm. The lower 279-shot interval through 49.23797569 ppm is inherited. The intervening interval remains open.

The endpoint certifies a lower bound with this cut and score range. The exact optimal controller threshold remains open.

## Replay

In a scratch checkout of the experiment tree, run the three commands from
the directory containing this note. The C++17 build only produces the
replay executable. The audit checks the prefix weights and terminal count
cells on exact small instances. The endpoint replay then emits two JSON
records at adjacent probes.

```sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror flat-product-phase-pathwise-capacity.cpp -o flat-product-phase-pathwise-capacity
python3 -IB flat-product-phase-pathwise-capacity-audit.py
python3 -IB flat-product-phase-pathwise-capacity.py 10 52.36218270036 52.36218270035
```

The replay reads the neighboring common-word implementation and verifies its
hash before reusing the count-tail helper and its geometry check.
