# Two positive crossing fits from a charge-selective mass at the native unit

Use the fourteen cut-9 spectra with original unit $\kappa=\bar M_P/724^2$, sixteen heavy scalar levels, the odd fermion tower and finite-momentum one-loop subtraction at $M_Z$. Set the neutral-vector, charge-four and charge-six mass multipliers to $100$. Give the sixteen heavy charge-two Dirac levels a common positive multiplier $M_2$. For each spectrum and each point of the input box $127.90\le e\le127.96$, $0.23125\le s\le0.23133$, $0.117\le\alpha_s(M_Z)\le0.119$, there is a simultaneous crossing in each of the following open boxes. The fitted $M_2$ may depend on the spectrum, inputs and scale range.

| $L=\log(Q/M_Z)$ | $M_2$ | Common inverse coupling $A_1=A_2=A_3$ |
| --- | --- | --- |
| $(30.192,30.249)$ | $(0.1,8)$ | $(36.7,37.2)$ |
| $(33.186,33.209)$ | $(0.0005,0.007)$ | $(23.5,23.9)$ |

To find the scales, take $F=A_1-A_2$, $G=A_3-A_2$ and $J=G-5F/2$. A charge-two Dirac level has coefficients $(4/15,0,2/3)$, so it contributes zero to both $J$ and $A_2$ for every mass. The input $J(0)=1/\alpha_s+3e(s-1/2)$ decreases in $e$ and $\alpha_s$ and increases in $s$ throughout the box. Evaluate the sign of $J$ on both faces of each scale interval with outward rounding over both extreme inputs. On all fourteen spectra the signs are positive then negative in the lower-scale interval and negative then positive in the upper interval. Continuity gives at least one zero in each. [Spectrum, rational coefficients and angular kernels](ch39-native-center-parity-crossing.py)

At any such zero, $F$ increases strictly with $M_2$ since the positive charge-two weight multiplies the negative of a strictly decreasing, reference-subtracted Dirac kernel. Its initial value is $e(3-8s)/5$. Over the whole closed scale interval and the full input box, evaluating $F$ gives negative sign at the smaller $M_2$ and positive sign at the larger $M_2$ in each row. Thus at any chosen zero of $J$, a unique $M_2$ inside the indicated mass interval gives $F=0$, and hence $G=0$. Direct interval evaluation of $A_2$ gives the positive enclosures in the table. Each evaluation retains the $M_Z$ subtraction and its outward error. [All 28 sign and coupling certificates](ch39-gauge-charge-selective-crossings.py)

The two scale ranges use different charge-two masses. Allowing this particular charge hierarchy restores a conditional finite-momentum crossing at fixed native unit. The common multiplier $100$ and the freedom to fit a charge-specific mass are additional model inputs. A microscopic rule selecting the mass and scale remains open. [Obstruction for a common even-fermion multiplier](ch39-gauge-split-center-obstruction.md)
