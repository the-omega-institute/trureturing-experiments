# Replay of the unit-support Burnol packet budgets

This note supports the numerical parts of the remark on the joint budget of unit-support Burnol packets in Appendix N of *Geometric Intuition for Quantum Computing*: the single-channel infima in item 1, the counts and tails in items 2 and 3, and Tables 1 and 2 of item 4. The derivations are those of the remark. The targets are hypothetical off-line orbits added to the actual zeros with multiplicity one, as the remark explains. By the frozen classical Riemann hypothesis the actual off-line orbit frame is empty.

## What the replay computes

[burnol-packet-replay.py](burnol-packet-replay.py) needs python-flint 0.9.0 and reads the working precision from `BURNOL_BITS` (default $256$). It runs in a few seconds and prints one line per quantity, with Arb balls and exact integers.

* `peak`: for each of the nine benchmark targets, the $L^1$ norms $J_0^{\mathrm{peak}}$, $J_2^{\mathrm{peak}}$ of the interpolated peak and its second derivative, computed by isolating all real roots of the rational midpoint polynomials and integrating on intervals of fixed sign, with Cauchy derivative bounds added for the coefficient balls and flat endpoints; and the certified radius $R_E$, rounded up to a multiple of $1/1024$.
* `benchmark`: $2N_+$ from FLINT's zero isolation (`acb.zeta_zeros`, `arb.zeta_nzeros`), $\Theta_{\mathrm{BPT}}(R_E)$, $\log_{10}C_{\mathrm{ub}}$, the binary exponent $K$ and the depth $N_{\mathrm{UB}}$.
* `channel`: for each killer channel, the Jensen lower bound for $\log_{10}\lVert k_i\rVert_{L^1}$, the upper bound for $\log_{10}(J_0+J_2)$ and the jet depth $N^{\mathrm{jet}}_{\mathrm{LB}}$.
* `window` and `window Jensen`: for $R_{\mathrm{win}}\in\{50,100,200,403,500,1000\}$, $2N_+$, $\Theta_{\mathrm{BPT}}$, the actual fourth-moment tail, the optimal Jensen bound and the critical bandwidth, the latter certified by bisection on each active interval.

In the Jensen integral of `density_jensen` the logarithm of an exponential is written as its argument, and the remaining logarithm receives Arb's `analytic` flag, so that the integrator rejects any ball that meets the branch cut. The script also prints the full-spectrum diagnostic `log_plain_aug`, in which the fourth moment includes the hypothetical targets.

## What the program checks

[burnol-packet-tables.py](burnol-packet-tables.py) needs python-flint 0.9.0. It runs the replay at $256$ and $320$ bits and checks that the exact records ($R_E$, $2N_+$, $K$, $N_{\mathrm{UB}}$, $N^{\mathrm{jet}}_{\mathrm{LB}}$ and the other integers) agree. For both runs it checks every entry of Tables 1 and 2 of the remark: exact entries are equal, each printed upper bound lies above the upper end of the replayed ball, each printed lower bound lies below its lower end, and the rounded entries of Table 2 agree in every printed digit. It also recomputes the exact $L^2$ infima of item 1, namely $(A_P-J^2/A_Q)^{-1/2}$ for the peak and $\bigl(v_2^\top(G_1-\frac12v_0v_0^\top)^{-1}v_2\bigr)^{1/2}$ for its second derivative together with the two-moment bound $(v_2^\top G_1^{-1}v_2)^{1/2}$, and compares them with the printed values. The checks are interval computations of the stated quantities; the analytic derivations remain written proofs in the book, not Lean verifications.

## Agreement with the later Paley–Wiener replay

The script [verify_cycle10.py](../archives/paley-wiener-gram-certificates/verify_cycle10.py) of the Paley–Wiener Gram certificates reads this replay's $256$-bit output from the fixed path `/tmp/burnol-cycle8/replay.log` and asserts in its section D1 that the depths $N_{\mathrm{UB}}$ and $N^{\mathrm{jet}}_{\mathrm{LB}}$ it recomputes for the nine targets equal the values of the replay. With the output of `BURNOL_BITS=256 python -B burnol-packet-replay.py` at that path, `python -B verify_cycle10.py --prec 256 --gram-prec 256 --output d1.json --sections D1` completes without a failed assertion.
