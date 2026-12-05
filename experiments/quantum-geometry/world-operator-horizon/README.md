# World-operator horizon phase recovery

Run from the repository root with Python 3.10 or later. The replay uses the standard library and exact rational arithmetic.

```bash
python3 experiments/quantum-geometry/replay/world_operator_horizon.py
```

The inputs are the eight orthogonal Walsh sign states entering the §39.13 world operator directly in a fixed computational pointer basis. Each output for pinching strength $\eta$ is $(1-\eta)W_a+\eta I_8/8$, where $W_a$ is the input projector. The replay computes the complete output matrix in the Walsh basis and verifies that the outputs commute. For equal priors, the optimum over all single-copy measurements is obtained by choosing the most likely input for each Walsh outcome. It is $1-7\eta/8$, including $1/2$ at $\eta=4/7$ and $1/8$ at $\eta=1$. At the latter endpoint all eight outputs equal $I_8/8$, with purity $1/8$.

The independent matrix check averages the eight diagonal sign-flip branches and reverses each branch using its label. This realizes an exact recovery for the finite channel when the label travels with the output. Whether a physical horizon supplies such joint access is the dynamical question. [Research issue #913](https://github.com/the-omega-institute/trureturing-experiments/issues/913)
