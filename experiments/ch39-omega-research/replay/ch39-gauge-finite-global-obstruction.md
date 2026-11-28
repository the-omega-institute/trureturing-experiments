# An all-scale obstruction for the native mass unit and a free center-even multiplier

In the finite-momentum one-loop model, let $A_i$ denote the inverse gauge couplings. Take the fourteen fixed cut-9 spectra, the native unit $\kappa=\bar M_P/724^2$, sixteen heavy scalars, conjugate-paired heavy Dirac modes and the neutral vector tower. Allow every positive common multiplier $M$ of the center-even heavy masses, $e\in[127.90,127.96]$, $s\in[0.23125,0.23133]$, and $\alpha_s(M_Z)\in[0.117,0.119]$. For every $Q\ge M_Z$ the spread $\max_i A_i(Q)-\min_i A_i(Q)$ exceeds $0.24$ in the given running formula. This includes its perturbative domain. Varying the scale and multiplier together therefore cannot produce a three-way crossing in this model.

Put $F=A_1-A_2$, $G=A_3-A_2$, $H=G+F/2$ and write a subscript $\infty$ for complete center-even decoupling at the same low-energy inputs. Every even coefficient $b_1-b_2$ is positive. For $H$ the neutral vector coefficient vanishes, and every even Dirac coefficient is nonnegative. Positive subtracted kernels therefore give $F\le F_\infty$ and $H\le H_\infty$. The surviving odd fermion and scalar doublets have negative beta coefficients in both linear combinations. The associated positive logarithms make $F_\infty,H_\infty$ convex functions of $L=\log(Q/M_Z)$ by the [angular integral](ch39-gauge-smooth-crossing-box.md).

For the reverse bound $G\ge G_\infty$, the color singlet at charge six has zero coefficient. Each colored even Dirac mode at charge two or four contributes $-(2/3)\Phi_F/(2\pi)$ to $G$, whereas a neutral vector contributes $+(7/2)\Phi_V/(2\pi)$. Here $\Phi$ is the positive kernel after subtracting at $M_Z$. Sort the eighteen neutral heights $v_j$ and the sixteen heavy Dirac heights $h_{qj}$ for each colored charge. Their actual interval spectra satisfy $v_j/h_{qj}<0.99984$ for $j=1,\ldots,16$ on all fourteen candidates. Pair each of the first sixteen vectors with one fermion from each colored charge. The subtracted logarithm decreases in mass and the angular weights satisfy $K_V(u)\ge(16/21)K_F(u)$ for all $u\in[0,1]$. Thus the vector coefficient dominates both fermions in each pair since $(7/2)(16/21)=8/3>4/3$. The last two vectors contribute nonnegatively. This comparison holds at every common $M$. Moreover $G_\infty(L)$ increases strictly, since $b_3^{\rm SM}-b_2^{\rm SM}<0$ and each surviving weak doublet has $b_3-b_2<0$.

The extremal initial gaps for $H$ (upper), $F$ (upper) and $G$ (lower) follow from $A_1=3e(1-s)/5$, $A_2=es$, $A_3=1/\alpha_s$. For the respective extremizing inputs the following strict inequalities hold on every spectrum.

| Log-scale range | Certified inequality | Endpoint argument |
| --- | --- | --- |
| $0\le L\le28.940$ | $H<-0.36$ | Convexity of $H_\infty$ and its values at both endpoints |
| $28.940\le L\le29.900$ | $F<-0.24$ | Convexity of $F_\infty$ and its values at both endpoints |
| $29.900\le L$ | $G>0.24$ | Increasing $G_\infty$ above its lower bound at $29.900$ |

The spread bounds $|F|$, $|G|$ and $2|H|/3$, proving the stated uniform result. The proof uses fixed masses for the odd towers and a common positive multiplier for the even vectors and fermions. Independent vector and fermion mass multipliers change the pairing argument. [Fourteen spectra, height comparisons and endpoint enclosures](ch39-gauge-finite-global-obstruction.py)
