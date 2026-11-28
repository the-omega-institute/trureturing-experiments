# Strong-coupling calibration at the late electroweak zero

Use the [two-root certificate](ch39-gauge-pairwise-crossings.md) with its fourteen fixed spectra, thresholds and low-energy inputs. For each spectrum, let $v=1/\alpha_s(M_Z)$ vary over $[1/0.119,1/0.117]$. Write $\ell(v)$ for the late root of $F=A_1-A_2$, $R(v)=(A_3-A_2)(\ell(v),v)$ for the signed discrepancy there and $T(v)=A_3(\ell(v),v)$ for the inverse strong coupling there. The following derivative bounds hold uniformly, with one-sided derivatives at the parameter endpoints.

| Quantity | Lower bound | Upper bound |
| --- | ---: | ---: |
| $\ell'(v)$ | $0.00046$ | $0.00133$ |
| $R'(v)$ | $0.9625$ | $0.9707$ |
| $T'(v)$ | $0.9734$ | $0.9782$ |

All six running variables satisfy smooth equations on each fixed mass interval. The switching scales and matching by continuity are independent of $v$. Composing their finite sequence of flows preserves differentiability in $v$. Each late root avoids the thresholds and has $F_L>0$. The implicit function theorem then supplies a local smooth root, and uniqueness identifies these local roots on overlapping input intervals. If $S_i=\partial_v A_i$ and $U_i=\partial_L A_i$, the required derivatives at the root are

$$
\ell'=-\frac{S_1-S_2}{U_1-U_2},\qquad R'=S_3-S_2+(U_3-U_2)\ell',\qquad T'=S_3+U_3\ell'.
$$

The replay evolves the existing [six-component variational equation](ch39-gauge-seed-uniqueness.py) over the full input box. On every time step overlapping the late window whose electroweak difference enclosure includes zero, it bounds these three expressions with the whole-step state and sensitivity enclosures.

Let $v_*$ be the unique input giving the three-way crossing on this spectrum. For $v\ne v_*$ the mean value theorem gives

$$
0.9625<\frac{R(v)}{v-v_*}<0.9707,\qquad
\frac{|R(v)|}{0.9707}<|v-v_*|<\frac{|R(v)|}{0.9625}.
$$

A positive discrepancy therefore locates $v$ above $v_*$, or equivalently the initial strong coupling below its three-way value. At $v=v_*$ both errors vanish. These inequalities use the inverse couplings at the same moving electroweak root. A discrepancy evaluated at a fixed scale need not have the same derivative.

Run `python3 ch39-gauge-crossing-response.py` with Python 3.12 and python-flint 0.9.0. [Interval replay](ch39-gauge-crossing-response.py)
