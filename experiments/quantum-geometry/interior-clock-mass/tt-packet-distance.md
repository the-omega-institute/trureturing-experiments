# How many matched radiative packets would an ideal receiver need?

For a pure-loss receiver with known squared mode overlap $0<s\le1/2$, the worst-case number of independent packets required to distinguish one quantum from a positive mixture of coherent waves scales as $s^{-2}$ at fixed error probability. The bound still holds when the classical preparation must match both the incident mean energy and the first optical world matrix exactly. The receiver used for the upper bound can count zero, one and two or more quanta of the *same* accessible mode. This is a conditional receiver model. [Calibrated first record and loss model](tt-calibrated-harmonics.md) · [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1354)

## A classical input with the same energy and first optical reading

Take the coupling $r$ from $(1-sr^2)e^{-r^2/2}=1/2$ and set $t=sr^2<1/2$. Take the incoming coherent amplitudes $1,-1,i,-i$ of the same packet, all with mean occupation one. Give the imaginary pair total probability $w=t/[2\sin^2(\sqrt t)]$ and split each pair equally. At real optical displacement $r$ the real pair contributes unity to the vacuum-normalized fringe. The imaginary pair contributes $\cos(2\sqrt t)$. The weighted average is $1-t$, exactly the single-quantum value. Both first reduced optical world matrices therefore have diagonals $1/2$ and off-diagonals $1/4$. The inequality $t-t^2/3\le\sin^2(\sqrt t)\le t$ gives $0<w<1$ and $|1-2w|\le 2t/5$.

After loss the accessible quantum state is $\rho=(1-s)|0\rangle\langle0|+s|1\rangle\langle1|$. The comparison $\sigma$ has the same four phases with amplitudes of modulus $\sqrt{s}$. We bound their trace distance $D=\|\rho-\sigma\|_1/2$, the largest difference in probabilities of any one measurement outcome. Discarding all off-diagonal entries gives the lower bound $s(1-e^{-s})$ by counting exactly one. For an upper bound add the distance between the comparison and its diagonal. With number gap $k>0$, the comparison has matrix elements

$$\sigma_{n,n+k}=e^{-s}\frac{s^{n+k/2}}{\sqrt{n!(n+k)!}}b_k,$$

where $b_k=0$ for odd $k$, $1-2w$ for $k=2\bmod4$, and $1$ for $k=0\bmod4$. Summing the entries on each off-diagonal gives at most $|b_k|s^{k/2}/\sqrt{k!}$ since $(n+k)!\ge n!k!$. The conjugate off-diagonal is included by the factor $1/2$ in trace distance. For $k=2j\ge4$, successive upper bounds have ratio at most $s/\sqrt{30}$. Consequently

$$s(1-e^{-s})\le D\le s(1-e^{-s})+
 |1-2w|s/\sqrt{2}+
 \frac{s^2}{\sqrt{24}(1-s/\sqrt{30})}<1.62s^2 .$$

The last estimate uses $r^2<2\log2$. For $N$ independent copies, the telescoping expansion of the tensor product and multiplicativity of trace norm on products give $D_N\le ND$. Any decision with both input error probabilities at most $\delta$ needs $D_N\ge1-2\delta$. This lower bound includes collective quantum measurements on all accessible packets, with no access to the loss ports, source labels or retained preparation flags. [Operational interpretation of trace distance](https://cs.uwaterloo.ca/~watrous/TQI/TQI.double.pdf#page=68)

## An ideal receiver attaining the scaling

Let $p_j$ denote the measured occupation-number probabilities. For any positive coherent mixture the conditional counts are Poisson with random mean $I\ge0$. Cauchy–Schwarz gives $p_1^2\le2p_0p_2$ by integrating $e^{-I/2}$ and $I e^{-I/2}$. Retain every trial. Accept the single-quantum input if there were no counts of two or more and at least $3Ns/4$ counts of exactly one.

Under the specified quantum input the one-count indicator is Bernoulli with mean $s$ and a double count has probability zero. The probability of rejecting it is at most $e^{-Ns^2/8}$ by the one-sided Hoeffding bound. For each classical competitor with $p_1<s/2$ the one-count threshold gives the same error bound. If $p_1\ge s/2$, then $p_{\ge2}\ge s^2/8$ and the probability of seeing no double count is at most $e^{-Ns^2/8}$. Thus $N\ge8\log(1/\delta)/s^2$ suffices uniformly, even over classical mixtures with fluctuating intensity. The lower-bound competitor belongs to the energy- and first-record-matched class, so the exponent is sharp for that class too. This statement assumes identically and independently prepared packets under each hypothesis, a calibrated pure-loss model, and ideal number readout without dark counts.

For the specified four-phase competitor alone the simpler rule of accepting the quantum input whenever there is no double count has error $(e^{-s}(1+s))^N$ on the competitor and zero on the quantum input. The following values use $\delta=0.05$.

| Squared overlap | One-packet trace distance | Necessary for any receiver, analytic bound | Sufficient for this competitor, ideal number readout | Sufficient uniformly, ideal number readout |
|---:|---:|---:|---:|---:|
| 0.5 | 0.20441109 | 4 | 32 | 96 |
| 0.1 | 0.01028425 | 63 | 639 | 2,397 |
| 0.01 | 0.00010914 | 5,919 | 60,314 | 239,659 |
| 0.000167 | 0.000000030647 | 21,082,296 | 214,856,452 | 859,330,137 |

For numerical replay the four phases split the number basis into two parity blocks. Within each block the classical state is supported on two vectors, with number indices $p$ and $p+2$ modulo four. Its matrix in their normalized basis has diagonal entries $A,B$ equal to their Poisson masses and off-diagonal $(1-2w)\sqrt{AB}$. The single-quantum model in this block is $q|p\rangle\langle p|$ with $q=1-s$ or $s$. There is at most one positive eigenvalue of the difference; its value solves $q\langle p|(\lambda+\sigma)^{-1}|p\rangle=1$. The sum of the positive roots gives the trace distance of the normalized states. The replay compares cutoffs 20 and 32. The analytic bounds include the entire number basis.

A linear optical phase measurement can sample harmonic fringes of a metric perturbation. Occupation-number discrimination requires its own physical coupling and background assessment. For example, a static magnetic conversion region maps gravitational radiation to electromagnetic radiation of the same frequency. At 18.74 kHz a counting scheme must handle the radio-frequency output or supply an additional frequency converter. Its total calibrated efficiency and spatial acceptance determine its own value of $s$. Shared detector dead time, signal-dependent efficiency, dark counts and correlations between preparations can all change the count distribution. The mathematical receiver bound provides a target for that calibration. [Carney, Domcke and Rodd](https://doi.org/10.1103/PhysRevD.109.044009) · [Independent readout analysis](https://github.com/the-omega-institute/trureturing-experiments/issues/1354#issuecomment-7461065169)

Run `python3 experiments/quantum-geometry/interior-clock-mass/tt_packet_distance.py` from the repository root to reproduce the matched first record, distance bounds and packet counts.
