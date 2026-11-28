# The reference strong coupling under a joint electroweak input variation

For each of the fourteen fixed spectra and throughout the rectangle $127.90\le e=1/\alpha_{\rm em}(M_Z)\le127.96$, $0.23125\le s=\sin^2\theta_W(M_Z)\le0.23133$, the two-loop model requires

$$
0.11804<\alpha_{s,*}(M_Z)<0.11876
$$

at its unique three-way crossing in the scale and strong-coupling rectangle $28.940\le\log(\mu/M_Z)\le29.140$, $0.117\le\alpha_s(M_Z)\le0.119$. Thus the prescribed joint electroweak variation leaves a positive gap greater than $0.00004$ above the reference value $0.1180$. The model retains the same fixed masses, sharp thresholds, sixteen heavy scalars and fixed Yukawa inputs as in the [one-input sensitivity calculation](ch39-gauge-weak-mixing.md). The two electroweak ranges also occur in the [local Weyl stress test](ch39-local-weyl-coordination.py). They define a parameter box here. An experimental confidence region would require a joint error model.

The inverse input pair is $(3e(1-s)/5,es)$ for the same $e,s$ on every trajectory. Split the two ranges into six and four equal closed intervals, respectively. The Cartesian product of the two interval-valued gauge inputs for a cell is an outer bound on its correlated input pairs. On each of the 336 spectrum/cell combinations, a midpoint iteration supplies a candidate seed for the log scale and the initial inverse strong coupling. At all true inputs in the cell, the enclosed crossing map sends that seed strictly into itself. Its continuity then supplies a fixed point, and repeated intersection with the range keeps every such point. The final inverse interval puts the strong coupling strictly between the displayed bounds. On the wider scale and strong-coupling rectangle the [variational estimate](ch39-gauge-seed-uniqueness.py) keeps the fixed-input crossing map Lipschitz with weighted constant below $0.42$ for the whole electroweak box. Each enclosed crossing is therefore the only one in that rectangle for its input. The upper and lower limits are enclosures and need not be attained.

Run `python3 ch39-gauge-ew-box.py` with Python 3.12 and python-flint 0.9.0 for all fourteen spectra. To reproduce individual spectra, pass their indices as arguments. [Joint input interval replay](ch39-gauge-ew-box.py)
