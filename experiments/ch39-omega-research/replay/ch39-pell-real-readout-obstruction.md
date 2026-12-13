# What the real Pell gates can reproduce of a spatial readout

For each of the four Pell terminal settings, a four-outcome measurement with real effects on the complex encoded sheet has worst-case total-variation error at least $\tfrac12$ relative to the two spinor readouts of Appendix J.5.12. The native parity followed by a fair sign attains $\tfrac12$. On real density matrices it reproduces the complete joint law. The fixed real Pell source therefore permits outcome agreement even when the two spinor measurements disagree on the full complex code.
[Fixed Pell preparation and terminal settings](ch39-folded-pell-positive-pinching.md#terminal-plus-probabilities-and-score) · [Appendix J.5.12 spinor factors](https://github.com/the-omega-institute/trureturing-books/blob/b87e2bec101dacf9fe3484b310f8dedc68ce8dcb/books/quantum-geometry/en/appendix-j-s05-s12-klein64-two-spinors.md#L19-L44)

## Operators on the occupied sheet

Use the quaternion order $1,i,j,k$ on the occupied complex sheet. Write $\mathrm i$ for the complex scalar and $L_u,R_u$ for real left and right multiplication by a quaternion unit $u$. The left and right spinor observables in the four settings are
$$
A_Z=-\mathrm iL_k,\qquad A_X=\mathrm iL_j,
\qquad B_Z=-\mathrm iR_k,\qquad B_X=\mathrm iR_i.
$$
They are imaginary Hermitian involutions. Each pair within one wing anticommutes, and the two wings commute. The slot context labels use the right wing first and the left wing second.

| Slot context | Product in spinor coordinates | Pullback |
| --- | --- | --- |
| $ZZ$ | $A_ZB_Z$ | $-L_kR_k$ |
| $ZX$ | $A_XB_Z$ | $L_jR_k$ |
| $XZ$ | $A_ZB_X$ | $L_kR_i$ |
| $XX$ | $A_XB_X$ | $-L_jR_i$ |

For a fixed context $(x,y)$ and left and right outcomes $(a,b)\in\{-1,1\}^2$, the sharp product effect is
$$
P_{ab}=\frac{(I+aA_y)(I+bB_x)}4.
$$
The factors commute, so $P_{ab}$ is a projection. The two observables and their product are traceless, giving $\operatorname{tr}P_{ab}=1$. Complex conjugation in the quaternion basis exchanges $P_{ab}$ and $P_{-a,-b}$. The two projections are orthogonal.

Every native gate has a real matrix. The sign readout of terminal slot projectors is a classical coarse-graining of real effects. Compositions of the gates and classical mixing or relabeling keep the effects real. Here the input to the measurement is the normalized accepted sheet state. A regional qualification on the full complex code would have to reproduce the operators $P_{ab}$ by a single setting-independent encoding and transport, with commuting local effects on the two readout regions. The preparation history and success record are fixed before the settings.

## Sharp error of real readout

Let $E=(E_{ab})$ be any real POVM on the occupied sheet. For the two conjugate input states $\rho=P_{ab}$ and $\bar\rho=P_{-a,-b}$ it gives the same distribution $q$, since $\operatorname{tr}(E_{cd}\bar\rho)=\operatorname{tr}(E_{cd}\rho)$. The target distributions on those inputs are two distinct point masses. Their total-variation distance is one, so at least one of the two distances to $q$ is at least $\tfrac12$.

The real POVM
$$
E^{\rm sym}_{ab}=\frac{P_{ab}+P_{-a,-b}}2
                 =\frac{I+abA_yB_x}4
$$
attains this bound. Read the native product parity $p\in\{-1,1\}$, draw a fair left sign $a$, and assign $b=ap$. On an arbitrary complex input $\rho$, its joint law is the mean of the two ideal laws on $\rho$ and $\bar\rho$. The distance to the ideal law on $\rho$ is half the distance between these two ideal laws, at most $\tfrac12$. The paired projector inputs give equality. If $\rho$ is real, the two laws coincide, yielding exact agreement. This rule is a joint analyzer and the full-code bound uses complex probe states.

## Exact replay

From the experiment repository root run

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-pell-real-readout-obstruction.py
~~~

The replay builds the spinor operators from quaternion multiplication and checks their exact products against the four native parities. It checks the conjugate projections and both distributions for all 16 projector inputs. This finite model calculation specifies what a complex-capable regional readout must reproduce. The transport to separate regions and its physical implementation remain open.
