# Moving the common weak mixing input

Keep the same fourteen spectra, sharp thresholds, masses and Yukawa inputs as in the [late-root calibration](ch39-gauge-crossing-response.md). Fix the inverse electromagnetic coupling $e=127.930$ and vary $s=\sin^2\theta_W(M_Z)$ throughout $[0.23125,0.23133]$. The two initial inverse electroweak couplings are $3e(1-s)/5$ and $es$. Every $s$ gives exactly one three-way crossing in the rectangle $28.940\le L\le29.140$, $0.117\le\alpha_s(M_Z)\le0.119$, on each spectrum. Write its coordinates as $L_*(s)$ and $v_*(s)=1/\alpha_{s,*}(M_Z)$. The following enclosures hold along the resulting curve.

| Derivative | Lower bound | Upper bound |
| --- | ---: | ---: |
| $dL_*/ds$ | $48.27$ | $48.40$ |
| $dv_*/ds$ | $-75.24$ | $-74.07$ |
| $d\alpha_{s,*}/ds$ | $1.034$ | $1.059$ |

Across the stated width $0.00008$, increasing $s$ therefore increases the inferred strong coupling by an amount strictly between $0.00008272$ and $0.00008472$. The choice of width defines a model sensitivity test.

The interval image sends the original seed box strictly into itself for the entire electroweak input enclosure. At each fixed $s$, continuity gives a fixed point. On the wider rectangle the [crossing-map Lipschitz certificate](ch39-gauge-seed-uniqueness.py) bounds its weighted norm below $0.42$ for each such $s$, supplying uniqueness. Two more interval-image intersections localize the possible crossing steps. The calculated inverses are continuous across the fixed thresholds, and all steps which can contain an actual crossing are disjoint from the thresholds. The two-by-two implicit Jacobian at every such step is nonsingular. The implicit function theorem and uniqueness then give the differentiable crossing curve, using one-sided derivatives at the endpoints.

For the derivative calculation use $u=e(s-0.23129)$, $V_i=\partial_v A_i$, $W_i=\partial_u A_i$ and $U_i=\partial_L A_i$. The two sensitivity columns of the six-variable flow start with gauge components $(0,0,1)$ and $(-3/5,1,0)$ and with zero Yukawa components. The same variational equation propagates both columns on the same running state enclosure. At a crossing the two equations for $i=1,3$ are

$$
(U_i-U_2)\,\frac{dL_*}{du}+(V_i-V_2)\,\frac{dv_*}{du}=W_2-W_i.
$$

Converting from $u$ to $s$ multiplies each derivative by $e$. The strong-coupling derivative follows from $d\alpha_{s,*}/ds=-v_*^{-2}\,dv_*/ds$. The conclusions concern the stated scale rectangle and the prescribed common electroweak input variation. Run `python3 ch39-gauge-weak-mixing.py` with Python 3.12 and python-flint 0.9.0. [Interval replay](ch39-gauge-weak-mixing.py)
