# Candidate thirteenth-order coefficient in the fixed Pell laboratory

Keep the fixed seed $(2,1,1,-2)^{\mathsf T}$ with state $ww^{\mathsf T}/10$, reader $B=E_{02}+E_{21}+E_{20}-E_{12}$, the 64 chronological native gates pinned at $\texttt{33b070763fe518b562f133e8d4abe9b2ea54f734}$, and one shared retention $c=1-\eta$ at every step. For each of the signed and absolute normalized losses, the proposed infimum over finite words is
\[
 P_{12}(\eta)+\frac{173804898101}{34359738368}\eta^{13}+O(\eta^{40/3}).
\]
Here $P_{12}=P_{11}+(50102424777/17179869184)\eta^{12}$, with the polynomial $P_{11}$ of R595. The lower bound has a uniform $O(\eta^{14})$ remainder, and the upper bound uses a positive-reader finite word of length $O(\eta^{-1})$. This derivation uses the R595 near-minimal localization and finite phase estimates and the independent two-group phase refinement. The global fixed-retention crossing and finite attainment remain open. [Exact twelfth-order inputs and sources](source-inputs.json) · [Two-group proof](../8453-two-scale-phase.Oc4t5w6o/PROOF.md)

## Uniform bound

Write $y_*(\eta)=(3/16)\eta^3+(15/64)\eta^4+(301/2048)\eta^5$, $H=(y-y_*)/\eta^6$, and $H_*=253/2048$. The window $D\le P_{12}+(1+173804898101/34359738368)\eta^{13}$ is inside the R595 window for small $\eta$ because the twelfth coefficient is strictly below 3. R595 gives $H=O(1)$ and one of four minimizing eleven-row endings. The word length is $\Omega(\eta^{-1})$ there, so a twelfth ending row exists. The R595 matched-inlet argument applies to this fixed additional row with the same coordinate box. Starting with $O(\eta^2)$ mass difference and equal terminal phase, contraction by $O(\eta)$ per row yields $O(\eta^{14})$ terminal loss discrepancy. The constants are uniform over the twelve possible suffixes and bounded $H$.

Two rational recurrences give the same expansion for all twelve suffixes:
\[
 D_{\sigma}=P_{12}+\tfrac18(H-H_*)^2\eta^{12}
              +B_{\sigma}(H)\eta^{13}+O(\eta^{14}).
\]
The second recurrence normalizes and matches atanh phase in the smaller-eigenvalue variables. The first recurrence is homogeneous and matches the exponential angle before forming the trace-normalized score. The first formal substitution is truncated after changing from $y_*+d\eta^5$ to $y_*+H\eta^6$. The check verifies equality for general $H$ through degree 13, including the quadratic term, then gives
\[
  \min_{\sigma} B_{\sigma}(H_*)=173804898101/34359738368.
\]
The four minima are `001010101021`, `010101010120`, `101010101021`, `110101010120`. All $B_\sigma$ are polynomials and share a Lipschitz bound $L$ over the fixed compact range of $H$. With $x=H-H_*$, completing the square gives $x^2\eta^{12}/8-L|x|\eta^{13}\ge -2L^2\eta^{14}$. The mass and Taylor remainders therefore give the uniform lower estimate. Losses outside the window already exceed the claimed truncated budget. [Two exact coefficient tables and native check](truncated.stdout)

## Positive finite attachment

The chronological addresses `(0,0,0,8,8,8,8,8,8,8,8,1,37)` produce rows `0001010101021` from the identity prefix and pull the terminal reader back to $+B$. The last twelve rows are a minimizing suffix. This tail has one center, twelve sides, and nearest-neighbor contribution $-5$ including the edge from the incoming side 0. The R595 tail had one fewer side and contribution $-4$.

Keep the single-retention count rule $n=Q-4+3m$, with the unique $m\in\{\lfloor X\rfloor,\lfloor X\rfloor+1\}$ satisfying $m+Q$ odd. The nominal phase remains $\Delta(m-X)$ and $|m-X|\le1$ at switches and resets. Keep $m-7$ centers in one or two odd clusters. The free-pair count is $2h=n-m-26-p_{\rm cl}-8N-136K$, with the R595 definitions for $p_{\rm cl},N,K$. Since $n$ is odd and $p_{\rm cl}\equiv m-7\pmod2$, this count is even, and the unchanged leading term is positive. The new coarse signed count is $2h-4j+g+3+8K$. The mesh still changes by one between consecutive coarse choices. The fixed count changes preserve the R595 uniform corrections of order $O(\eta)$ in the scaled coarse endpoint margins and the $O(\eta^4)$ mesh error. The medium selections and fine blocks use the same identities and strict bracket. All these blocks have identity native product and the short tail gives the required reader. Positivity and compact phase bounds follow from the same row laws.

Apply the independently reviewed two-group refinement to target $y_*+H_*\eta^6$. The word has $H-H_*=O(\eta^{2/3})$. The twelve-row matched-inlet formula applies at its bounded terminal phase. Its quadratic contribution is $O(\eta^{40/3})$ and the thirteenth-order change is $O(\eta^{41/3})$. This gives the proposed upper remainder. The construction is uniform for all sufficiently small real $\eta>0$, including count equality and reset points.

The first test used the host Python without the pinned SymPy search path and exited 1. With the R595 environment, the next run exposed an untruncated formal substitution, whose terms above degree 13 were retained by the polynomial implementation. Truncating after substitution gives byte agreement of the homogeneous and normalized expansions through degree 13. [Original failure](run.stderr) · [Substitution diagnostic](retry.stderr) · [Corrected execution](truncated.argv) · [Exit](truncated.exit)
