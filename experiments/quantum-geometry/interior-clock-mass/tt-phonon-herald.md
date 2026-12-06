# Testing the radiation after a mechanical single-phonon herald

A mechanical quadrupole with one phonon can emit one radiative quantum when it relaxes. A material decay leaves the same mechanical ground state. If the material monitor misses a fraction $\epsilon$ of its losses, the accepted TT probability after a ground-state readout is $B/[B+\epsilon(1-B)]$, where $B=\Gamma_g/(\Gamma_g+\Gamma_m)$. In the rare radiative branch, raising the herald fidelity above one half requires the missed fraction to fall below $B/(1-B)$. Independent radiative trials must also cover the initial preparations discarded by the herald. The acoustic single-graviton transition is established in the literature. The calculation below concerns that herald and its downstream statistical cost. [Tobar et al., detecting single gravitons with quantum sensing](https://doi.org/10.1038/s41467-024-51420-8)

## Finite holding time and the registered flag

Prepare the mechanical one-phonon Fock state with probability $f$, otherwise vacuum. Assume independent vacuum Markov radiation and material reservoirs, a fixed transition and no repumping. Let $\Gamma=\Gamma_g+\Gamma_m$, $R=1-e^{-\Gamma T}$. At the end of a holding window the mutually exclusive probabilities for residual excitation, TT emission, material loss and initial vacuum are

$$\pi=(f e^{-\Gamma T},\ fBR,\ f(1-B)R,\ 1-f).$$

These follow from the survival law and the two jump rates. Conditional on emission inside the window, the TT quantum occupies the radiative mode of the transition with exponential temporal envelope restricted to the window. Efficiency $\eta$ below includes the overlap with this actual mode, discarded angular directions, propagation and receiver loss. Use a common exterior timing reference, independently registered blank and independent repetitions. Thermal excitation, nonexponential decay, multimode emission or unknown additional loss routes require a new channel calibration. A strictly spherical breathing mode has no radiative TT quadrupole.

Let $A$ be the accepted flag: source read as ground and no material signal registered. The ground-state classifier reports ground with probability $u$ for a true ground and $v$ for residual excitation. Let $d$ be the probability of an independent spurious material veto. The conditional acceptance probabilities in the four columns above are

$$a=(1-d)(v,\ u,\ u\epsilon,\ u).$$

Thus $H=\sum_i\pi_i a_i$ is the observed acceptance, $g_A=\pi_g a_g$ the joint probability of acceptance and TT emission, and $1-g_A/H$ the false fraction of accepted flags. A true Fock preparation, ideal ground classifier and independent perfect absence of spurious veto give $H=R[B+\epsilon(1-B)]$. Choosing a shorter window reduces the number of accepted flags; this simple common-rate model gives the same conditional fidelity. Spurious initial vacuum contributes a false herald even with a perfect material monitor. The timing and archived flag must ensure that its choice is independent of the distant radiation readout. Mechanical ground plus absence of a material mark can equally be reported by an unobserved material loss. Evidence about the field needs a field measurement.

## Cost in initial preparations

For each publicly available binary flag $j$, let $H_j$ be its probability and $g_j$ its joint probability with an emitted TT quantum. The distant vacuum-loss receiver has conditional state $(1-s_j)|0\rangle\langle0|+s_j|1\rangle\langle1|$, with $s_j=\eta g_j/H_j$ when $H_j>0$. Compare against arbitrary classical positive coherent mixtures **conditional on the same classical flag**, with no access to the suppressed loss records, and grant arbitrary joint measurements of all available flags and collected field modes.

For $s_j\le1/2$, use the four-phase comparison for each flag. Choose the comparator amplitudes entering the receiver to have modulus $\sqrt{s_j}$, with weights chosen to match the first half-fringe exactly for that flag. A positive upstream preparation can realize these amplitudes through the same pure loss and match the conditional mean emitted occupation $g_j/H_j$. Give its flags the same probabilities. The trace distance of the total classical-flag/quantum-field state is the **sum** of the flag-weighted conditional distances, because the flag blocks are orthogonal. It is at most $1.62\sum_j H_js_j^2$. Telescoping over independent trials gives the following necessary number of initial preparations for two errors at most $\delta<1/2$:

$$N\ge\frac{1-2\delta}{1.62\sum_j H_j s_j^2}.$$

This lower bound uses a preparation with the same observable herald statistics. Permitting inspection of the source preparation or trusted microscopic loss records would change the decision problem. [Four-phase comparison and joint receiver bound](tt-packet-distance.md)

For a constructive upper bound use just the accepted flag, of probability $H>0$ and conditional occupancy $s_A>0$. With $m=\lceil8\log(2/\delta)/s_A^2\rceil$ accepted trials, the ideal receiver counting zero, one and at least two quanta has both conditional errors at most $\delta/2$ against every positive coherent mixture. With $N\ge\max(2m/H,8\log(2/\delta)/H)$ the binomial lower tail for obtaining fewer than $m$ acceptances is at most $\delta/2$. Stop analyzing after the first $m$ flags, with a fixed decision on shortage. If an alternative may change the flag frequencies, the same number test still bounds the probability of wrongly accepting the quantum hypothesis when shortage is assigned to the classical alternative.

With perfect source preparation and ground classification and no spurious material veto, every rejected field is vacuum. At fixed error the matched lower and upper scales reduce to

$$ N=\Theta\!\left(\frac{B+\epsilon(1-B)}{\eta^2 B^2R}\right).$$

Thus a detector that misses an order-$B$ fraction of material decays can attain order $1/B$ initial cost at fixed $\eta$ and $R$. A fixed nonzero missed fraction makes the cost grow as $1/B^2$. Errors that discard genuine radiative events can put a signal in the rejected block too. The sum in the lower bound retains this information. The upper construction uses a calibrated zero-background number receiver; genuine thermal occupation or false receiver clicks alters the field test. [Nonzero thermal background](tt-thermal-packet.md)

## Model replay

Take $B=0.001$, $\Gamma T=8$, $f=u=1$, $v=d=0$ and $\eta=0.1$. These illustrative parameters specify no measured gravitational or material rate.

| Material missed fraction | Flag probability | TT given flag | Necessary initial trials (5% errors) | Sufficient initial trials |
|---:|---:|---:|---:|---:|
| 1 | 0.999665 | 0.001000 | 55,574,199 | 5,904,187,763 |
| 0.01 | 0.010986 | 0.090992 | 610,761 | 64,887,100 |
| 0.001 | 0.001998 | 0.500250 | 111,093 | 11,802,859 |
| 0 | 0.001000 | 1 | 55,575 | 5,905,982 |

The [replay](tt_phonon_herald.py) independently evolves the competing jumps with a rate equation and checks the joint flag table. With the same branching and collection, $\Gamma T=1$, $f=0.999,u=0.98,v=0.01,d=0.02,\epsilon=0.001$, the fraction of false flags is 0.89497. The residual excited phonon misclassified as ground dominates this example. The flag counts can calibrate that explanation; establishing radiation statistics still requires the independently collected mode.
