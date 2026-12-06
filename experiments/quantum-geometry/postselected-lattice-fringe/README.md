# How many resolved labels can amplify a postselected phase fringe?

Divide $m+n$ individually resolved labels into arms of sizes $m,n\ge1$. Take any joint density matrix of the labels and an auxiliary system. Apply $W_s(\rho)=s\rho+(1-s)\sum_j\Pi_j\rho\Pi_j$ with $0\le s\le1$, where $\Pi_j$ selects one label and acts as the identity on the auxiliary system. Change the relative phase of the arms by $\delta$ between settings. One common instrument reports bright, dark or rejected. Write $p_\pm$ for the probability of bright **among the accepted events**, assuming both settings have nonzero acceptance. For $h=\delta/2$,
$$
|p_+-p_-|\le \beta =
\frac{\gamma|\sin h|}{\sqrt{1-\gamma^2\cos^2 h}},\qquad
\gamma=\frac{s\sqrt{mn}}{\sqrt{[1+(m-1)s][1+(n-1)s]}}.
$$
Coincident phases give zero. At full coherence, distinct phases allow unit conditional difference. At opposite phases the bound is $\gamma$. For eight labels its maximum is $4s/(1+3s)$ at $m=n=4$, since $(s+(1-s)/m)(s+(1-s)/n)$ decreases with $mn$ at fixed $m+n$ for $s<1$. Two individual paths have $\gamma=s$. The two-port asymmetry is $2p-1$, so half of its peak-to-trough change gives this probability difference. Dividing the conditional bright probabilities by their sum again defines another observable.

## Proof and an attaining instrument

Write $A,D,C$ for the left, right and cross blocks after pinching. Applying Cauchy–Schwarz to the sum of the $m$ label components gives $\rho_{LL}\le m\sum_{j\in L}\Pi_j\rho\Pi_j$. Hence $A\ge d_L\rho_{LL}$ where $d_L=s+(1-s)/m$ and $D\ge d_R\rho_{RR}$ where $d_R=s+(1-s)/n$. Positivity of the original state bounds its cross matrix elements by the geometric mean of the two diagonal quadratic forms. Since $C=s\rho_{LR}$, every vector $(u,v)$ satisfies
$$
2|u^\dagger C v|\le \gamma(u^\dagger A u+v^\dagger D v).
$$
Summing this inequality over a positive effect gives its raw probabilities at the settings $\pm h$ as $t[1+\operatorname{Re}(e^{\pm ih}z)]$ for some $t\ge0$, $|z|\le\gamma$. Maximizing their absolute difference divided by their sum sets $\operatorname{Re}z=-\gamma^2\cos h$ and $|z|=\gamma$, giving $\beta$. The likelihood ratio of each accepted effect therefore lies between $1/K$ and $K$, where $K=(1+\beta)/(1-\beta)$. The conditional bright-to-dark odds at the two settings differ by a factor of at most $K^2$. Maximizing the difference of two probabilities under this odds bound gives $(K-1)/(K+1)=\beta$. Zero-probability and unit-contrast cases follow by continuity where the accepted probabilities are defined. Any common quantum preprocessing and ancillary readout can be folded into these effects.

For equality take a pure superposition of normalized uniform arm vectors $|L\rangle,|R\rangle$ with left weight $d_R/(d_L+d_R)$. The two diagonal entries in their span after pinching are equal and their cross visibility is $\gamma$. Take $\cos\theta=-\gamma\cos h$ and two vectors $(|L\rangle+e^{\pm i\theta}|R\rangle)/\sqrt2$. Scale each projector by $1/(1+|\cos\theta|)$ to form the accepted effects. Their sum is at most the identity and the remainder is the rejected effect. The two raw rates interchange across settings, the acceptance agrees and the conditional probability difference is $\beta$.

## What an independent acceptance measurement adds

For opposite phases suppose each setting accepts at least a fraction $p>0$ of *all prepared trials*. The unconditional states have trace distance at most $s$, since the pinched part is phase invariant. A physical measurement cannot increase this distance. If the conditional bright fraction is larger at the first setting, the raw bright-event excess is at least $p|p_+-p_-|$ when the first acceptance is larger. When the second acceptance is larger, the raw dark-event excess gives the same lower bound. Thus $|p_+-p_-|\le\min(\gamma,s/p)$.

Both branches of this bound are attainable for $m=n=k$. Use the equally weighted uniform seed and the symmetric and antisymmetric ports of the two uniform arm vectors. Their two-dimensional span has probability $b=[1+(k-1)s]/k$ in either setting. The bright and dark probabilities differ by $s$ before conditioning. If $p\le b$, keep each event in that span with probability $p/b$. If $p>b$, keep the entire span and accept a fraction $(p-b)/(1-b)$ of the orthogonal population, assigning those extra events to each port with probability one half. This gives exactly $p$ acceptance and differences $\gamma$ and $s/p$, respectively. For $k=1$ the span already accepts every event. The replay builds the density matrices and both positive effects and evaluates their traces. At $k=4,s=3/8$, acceptance $17/32,3/4,1$ gives differences $12/17,1/2,3/8$.

## Long-hold lattice fringes

Panda et al. varied the **lattice hold time** $\tau$ across each narrow fringe around 30, 60 or 70 seconds. They fitted the two-port asymmetry to $C\sin(\omega_{\rm prop}\tau+\phi)+d$ with fitted amplitude, phase and offset. The table reproduces the raw contrast estimates and fit standard errors. The last two columns insert the point estimate into the inverse opposite-phase inequalities for a balanced eight-label model and a two-path model, respectively. [Published experiment](https://doi.org/10.1038/s41567-024-02518-9) · [Author manuscript, Fig. 2 and Extended Data Table 1](https://arxiv.org/pdf/2210.07289#page=19)

| Hold time | Detected atoms per shot | Fitted $C$ ± standard error | $C/(4-3C)$ | $C$ |
|---|---:|---:|---:|---:|
| 30 s | 900 | 0.0436 ± 0.0146 | 0.01126848 | 0.0436 |
| 60 s | 750 | 0.0421 ± 0.0158 | 0.01086816 | 0.0421 |
| 70 s | 980 | 0.0286 ± 0.0100 | 0.00730673 | 0.0286 |

Treating each fitted $C$ as the conditional peak-to-trough probability difference requires a common preparation, selection response and dephasing envelope across that local phase scan. A time-dependent loss imbalance can produce a port change even at $s=0$. The paper reports changes in contrast and loss with hold time, and a source upgrade before the 70 s data. The detected-atom counts give the numerator of an acceptance measurement. Using the $s/p$ bound also requires a calibrated number of prepared trials at each setting. The model substitutions carry no inferred confidence coverage or identification of the number of physical labels. A confidence limit on $s$ would require a contrast confidence procedure and experimental control of these assumptions.

Run `python3 experiments/quantum-geometry/postselected-lattice-fringe/replay.py`. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1147)
