# A positive clock selected from the spin marginal

For a positive definite two-component spin marginal, equivariance uniquely forces the determinant-one clock to be the determinant-normalized inverse of that marginal. This rule gives probability $1/2$ to every rank-one spin projector in the selected metric. A nonidentity unipotent fixing a pure spin ray prevents an equivariant positive clock from extending to rank one. [Experiment #1024](https://github.com/the-omega-institute/trureturing-experiments/issues/1024)

Run the exact replay from the repository root with Python 3 and its standard library.

```sh
python3 experiments/quantum-geometry/state-selected-spin-clock/ch39-state-selected-spin-clock.py
```

The replay uses the Gaussian-rational arithmetic from the [null holonomy clock experiment](../null-holonomy-clock/README.md).

## The unique full-rank prescription

Write $R$ for a trace-one positive semidefinite matrix on $\mathbb C^2\otimes\mathbb C^4$, and write $\sigma=\operatorname{tr}_{\mathrm{sp}}R$ for its reduced spin density. A spin transformation $M\in\mathrm{SL}(2,\mathbb C)$ acts on $R$ by normalized congruence with $M\otimes I_4$. Partial trace gives the corresponding action $\sigma'=M\sigma M^\dagger/s$, where $s=\operatorname{tr}(M\sigma M^\dagger)>0$. The local-filtering literature identifies normalized congruence with Lorentz transformations followed by rescaling. The positive inner product from a specified timelike observer is prior work. Here the extra condition is to derive the form from the spin marginal alone. [Verstraete, Dehaene and De Moor](https://arxiv.org/abs/quant-ph/0011111) · [Palmer, Takahashi and Westman, §5.3.1](https://arxiv.org/abs/1108.3896) · [Transported observer #990](https://github.com/the-omega-institute/trureturing-experiments/pull/990)

Require a positive Hermitian $h(\sigma)$ with determinant one and
$$
h(\sigma')=M^{-\dagger}h(\sigma)M^{-1}.
$$
Every $U\in\mathrm{SU}(2)$ fixes $I_2/2$. Its equivariance forces $h(I_2/2)$ to commute with that group. In particular, the matrices $i\sigma_z$ and $i\sigma_x$ force $h(I_2/2)$ to be diagonal with equal diagonal entries. Positivity and determinant one set it equal to $I_2$.

For any $\sigma>0$, the matrix $M_\sigma=(\det\sigma)^{-1/4}\sigma^{1/2}$ has determinant one and maps $I_2/2$ to $\sigma$ under normalized congruence. The rule must therefore be
$$
h(\sigma)=\sqrt{\det\sigma}\,\sigma^{-1}.
$$
This form is positive with determinant one. Since $\det\sigma'=\det\sigma/s^2$, direct substitution gives the required covariance for every $M$. The equation $\sigma h(\sigma)=\sqrt{\det\sigma}\,I_2$ also identifies the weighted spin state.

## Spin probabilities and mixing

Use the total metric $H=h(\sigma)\otimes I_4$. For an $h$-orthogonal spin projector $P$, one has $P^2=P$ and $P^\dagger h=hP$. The probability of $P\otimes I_4$ is
$$
\frac{\operatorname{tr}(hP\sigma P^\dagger)}{\operatorname{tr}(h\sigma)}
=\frac{\operatorname{tr}(\sigma hP)}{\operatorname{tr}(h\sigma)}
=\frac{\operatorname{rank}P}{2}.
$$
In particular both outcomes of any binary rank-one detector have probability $1/2$. As in #990, an observer metric leaves the spin axis to be supplied. The stabilizer at $I_2/2$ moves every line, so even an equivariant rank-one detector line cannot be chosen there using the marginal alone.

Under a spin frame change, $P'=MPM^{-1}$ remains orthogonal in $h(\sigma')$. Both the weighted trace of the normalized state and the unnormalized outcome weight acquire the same factor $1/s$, so the probability remains invariant. The replay uses a complex unipotent with off-diagonal entry $(3+4i)/5$. It transports three different detector lines and gives the same outcome probabilities even though the weighted traces change from $4/5$ to $2/3$.

When $H$ is selected from each state's marginal, a joint probability can be non-affine in $R$. In the replay, state A assigns masses $4/5$ and $1/5$ to $(0,0)$ and $(1,1)$, with coordinates listed as (spin, spectator). State B assigns masses $1/5$ and $4/5$ to $(0,1)$ and $(1,0)$. After spin balancing each gives spectator outcome zero probability $1/2$. The equal mixture has spin marginal $I_2/2$, so that outcome has probability $4/5$.

## Rank-one obstruction and singular limit

At $\sigma=|0\rangle\langle0|$, the unipotent $N=\left(\begin{smallmatrix}1&z\\0&1\end{smallmatrix}\right)$ with $z\ne0$ fixes $\sigma$. Equivariance would require $N^\dagger h N=h$. But the $(0,1)$ entry of $N^\dagger hN$ is $h_{01}+h_{00}z$. The equality would force $h_{00}=0$, contradicting positivity. Every rank-one marginal is a rotation of this case. The same stabilizer fixes every full product state $|0\rangle\langle0|\otimes\tau$, where $\tau$ is any spectator density. This rules out a globally defined positive equivariant clock even if it takes the full state as its input. The uniqueness proof above concerns rules whose input is the marginal.

For rational $t\ge1$, take $\sigma_t=\operatorname{diag}(t^2,1)/(1+t^2)$. As $t$ increases without bound, $\sigma_t$ tends to $|0\rangle\langle0|$ and the selected form is $h_t=\operatorname{diag}(1/t,t)$. Its eigenvalues tend to zero and infinity, with condition number $t^2$. Its weighted trace against $\sigma_t$ is $2t/(1+t^2)$ and tends to zero. The probabilities remain balanced at every finite $t$, and the ratio formula needs a positive form at the boundary. The proof here concerns a finite spin and spectator model with a supplied spin action.
