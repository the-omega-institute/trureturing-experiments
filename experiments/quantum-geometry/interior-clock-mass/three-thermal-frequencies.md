# Can a single oscillator drive reproduce three measured jump frequencies?

A thermal mechanical mode can supply an unobserved record for a clock. An experiment seeking a single unitary drive for that mode can also measure its number before and after a pulse, on independent preparations. Let $p_n=(1-q)q^n$, $0<q<1$, be the initial Gibbs populations. Write $X,Y,Z$ for the unconditional probabilities of number jumps $0,+1,-2$. A classical choice among pulses can produce three frequencies excluded for every single unitary on the oscillator. Uncontrolled auxiliaries, initial correlations, temperature error, detector response and a drive that changes between trials matter to this interpretation. [Clock echo and energy](parity-echo.md) · [Two-measurement work protocol](https://doi.org/10.1103/PhysRevE.75.050102)

## A test using all three bins

For one unitary $U$ put $B_{nm}=|\langle m|U|n\rangle|^2$. Define the forward and reverse missing probabilities
$$
 L=1-X-Y-Z,\qquad R=1-X-qY-Z/q^2 .
$$
The first weights a transition $n\to m$ by $p_n$, the second by $p_m$. Row and column normalization give totals one in the two conventions. Because $p_m/p_n=q^{m-n}$, both missing probabilities can be computed from the same three forward bins. With $[t]_+=\max(0,t)$, one necessary condition for a single unitary is
$$
 q^2[X-q^3-qL-q^2R]_+[1-q-R-X]_+\ \le\ (1-q^3)(1+q^2)L .
$$

For a derivation set $a=B_{00}$ and $c=B_{20}$. The allowed transitions of rows 0 and 2 share only output 0. Split the orthogonality sum of the two rows into column 0, column 1, and all other columns. Its triangle inequality and Cauchy–Schwarz imply $\sqrt{ac}\le\sqrt{B_{21}}+\sqrt{1-B_{00}-B_{01}}$. The two squared terms draw on disjoint forward leakage from inputs 2 and 0. Weighted Cauchy–Schwarz gives $(1-q)q^2ac\le(1+q^2)L$. The ground-state contribution requires $(1-q)a\le X$, and column 0 gives $(1-q)(1-a-c)\le R$. Column 1 gives $B_{11}\le 1-B_{01}\le a+L/(1-q)$ and row 2 gives $B_{22}\le 1-c\le a+R/(1-q)$. Bounding the diagonal contribution from levels $n\ge3$ by $q^3$ yields $X\le q^3+(1-q^3)a+qL+q^2R$. Multiply the resulting lower bounds on $a,c$ to obtain the displayed test. It gives no sufficiency claim. [Formalization registration](https://github.com/the-omega-institute/trureturing/issues/40766)

## An attainable violation with finite precision

Take $q=1/2$. On each three-level block the rotation $3j\mapsto3j+1\mapsto3j+2\mapsto3j$ produces +1 on the first two levels and −2 on the third. Use this unitary with probability 3/4 and the identity otherwise. Summing the Gibbs weights of the three residue classes gives $(X,Y,Z)=(1/4,9/14,3/28)$. This ensemble satisfies all linear inequalities valid for individual pulses. The nonlinear condition above excludes it at zero leakage.

This test tolerates a measured box. If the three true probabilities each differ from this target by at most 0.001 and $q$ lies anywhere in $[0.49,0.51]$, the left side minus the right side is greater than **0.0020965**. The code uses exact rational arithmetic. It takes the largest possible $L,R$ in the loss terms and the smallest factors in each positive part. With a temperature known exactly at $q=1/2$, the analogous margin exceeds 0.0040922.

For independent repeat preparations the union of three two-sided Hoeffding bounds supplies a simultaneous interval for the probabilities. A halfwidth of 0.001 at 95% coverage requires 2,393,746 trials by this conservative prescription. The measured intervals, including their displacement from the target, must lie inside the rejection region. The thermal calibration and number-detector systematics require their own coverage or error budget. The numerical replay uses ideal projective measurements. [Hoeffding's bounded-variable inequality](https://doi.org/10.1080/01621459.1963.10500830)

## Why two aggregate readings can mislead

For integer $N\ge4$, map input zero to $(|0\rangle+|1\rangle)/\sqrt2$, map $1,\ldots,N-1$ up one level, and map $N$ to $(|0\rangle-|1\rangle)/\sqrt2$. Fix all higher levels. This is a single unitary. At $q=1/2$ the total forward leakage is $2^{-N-1}$ and the activity $Y+Z$ tends to $3/4$, agreeing with the two aggregate targets in the limit. The reverse-weighted missing probability stays $3/8$. The full triplet keeps this family distinguishable.

Run *python3 experiments/quantum-geometry/interior-clock-mass/three_thermal_frequencies.py*. Besides the analytic constructions, the replay exercises the necessary condition on 240 seeded finite complex unitary blocks, extended by the identity and evaluated at three temperatures. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1167)
