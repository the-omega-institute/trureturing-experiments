# An invariant-measure criterion for a bounded volume-clock lapse

Consider the volume-clock adjoint \(L^*N=aN-\operatorname{div}(bN)=f\) on a compact spatial torus, with \(a,b\in C^1\), \(a\ge a_0>0\), and \(0<f_0\le f\le f_1<\infty\) almost everywhere. There is a unique nonnegative integrable lapse by the discounted-flow resolvent. Write \(c=a-\operatorname{div}b\), and let \(\Phi_s\) be the flow of \(b\). The following conditions are equivalent.

- The lapse has an essentially bounded density.
- There are constants \(C_0<\infty,\ \epsilon>0\) for which \(\int_0^s c(\Phi_r x)\,dr\ge\epsilon s-C_0\) for every \(x,s\ge0\).
- The minimum of \(\int c\,d\nu\) over all \(\Phi_s\)-invariant probability measures is strictly positive.

Thus the complete boundedness criterion is a uniform orbital damping condition. Instantaneous positivity of \(c\) is sufficient but unnecessary. This is a statement about the adjoint lapse equation on a fixed smooth-drift slice. [Discounted weak lapse](https://github.com/the-omega-institute/trureturing-experiments/pull/2415)

## Bounded density implies uniform decay

Define
\[
 F_s(x)=\exp\left[-\int_0^s c(\Phi_r x)\,dr\right],
 \qquad I(x)=\int_0^\infty F_s(x)\,ds.
\]
The exact density formula is \(N(x)=\int_0^\infty F_s(x)f(\Phi_s x)\,ds\) almost everywhere. Thus \(N\ge f_0 I\) and \(N\le f_1 I\) almost everywhere, with the usual interpretation for nonnegative measurable integrals.

Suppose \(N\in L^\infty\), and set \(M=\|N\|_\infty/f_0\). For each finite \(T\), the truncated integral \(I_T=\int_0^T F_s\,ds\) is continuous and bounded above by \(M\) almost everywhere. The spatial reference measure has full support, so \(I_T\le M\) everywhere. Monotone convergence gives \(I\le M\) at every point. There is also a uniform strictly positive lower bound
\[
                         I\ge m=\int_0^1 e^{-\|c\|_\infty s}\,ds.
\]
Use the scalar cocycle identity to express the tail:
\[
 J_s(x)=F_s(x) I(\Phi_s x)
            =I(x)-\int_0^s F_r(x)\,dr .
\]
The expression on the right is differentiable in \(s\), irrespective of regularity of \(I\) in space. Since \(J_s\le M F_s\), we have
\[
                  \partial_s J_s=-F_s\le-J_s/M .
\]
Integrating gives \(J_s\le M e^{-s/M}\), and \(I(\Phi_s x)\ge m\) implies
\[
                            F_s(x)\le(M/m)e^{-s/M}.
\]
This proves the required uniform damping estimate. The argument is a scalar cocycle form of the integral-to-exponential stability principle. [Datko's uniform stability theorem](https://doi.org/10.1137/0503042)

Conversely, a uniform bound \(F_s(x)\le Ce^{-\epsilon s}\) gives \(I\le C/\epsilon\) and \(N\le f_1 C/\epsilon\). Thus the first two conditions are equivalent.

## The invariant-measure characterization

Let \(\nu\) be any invariant probability. If \(F_s\le C e^{-\epsilon s}\), taking logarithms and integrating against \(\nu\) gives
\[
        s\int c\,d\nu
        =\int\left(\int_0^s c(\Phi_r x)\,dr\right)d\nu(x)
        \ge \epsilon s-\log C.
\]
Dividing by \(s\) and taking the limit yields \(\int c\,d\nu\ge\epsilon\). In particular the preceding necessity proof gives the quantitative lower bound
\[
     \inf_{\nu\ {\rm invariant}}\int c\,d\nu
                          \ge f_0/\|N\|_\infty.
\]

For the reverse implication, the invariant probabilities form a nonempty weakly compact set. Nonemptiness follows by taking a weak limit of the empirical time averages of an orbit. Assume \(m_c=\min_\nu\int c\,d\nu>0\). If there were arbitrarily long intervals over which some orbit's mean damping was less than \(m_c/2\), the empirical probabilities of those intervals would have a weakly convergent subsequence. The limit is invariant: translating a time interval of length \(T\) by a fixed flow time changes its average against a bounded continuous test by at most \(2|s|\|\phi\|_\infty/T\). Continuity of \(c\) would force the limiting average to be at most \(m_c/2\), a contradiction. Hence all sufficiently long forward orbits have time-averaged damping at least \(m_c/2\), uniformly over initial points. The boundedness of \(c\) controls the remaining short intervals, giving the uniform damping condition. [Semi-uniform ergodic estimates](https://doi.org/10.1088/0951-7715/13/1/306)

At any equilibrium of \(b\), the point mass is invariant. Therefore \(c(x_*)\le0\) at even one equilibrium rules out a bounded lapse. More quantitatively, if boundedness holds, it forces \(c(x_*)\ge f_0/\|N\|_\infty>0\). This condition detects isolated equilibria as well as regions of positive spatial measure. It follows from continuity of the truncated orbit integrals used in the necessity proof.

## Two smooth circle drifts

For \(b(\theta)=2+\sin\theta\), \(a=1/2\), and \(f=1\), the instantaneous adjoint damping \(c=1/2-\cos\theta\) changes sign. All orbits go around the circle with the same period \(P=\int_0^{2\pi}(2+\sin\theta)^{-1}d\theta=2\pi/\sqrt3\). The unique invariant probability has density proportional to \(1/b\); one-period averaging of every continuous test has exactly this dependence. Its damping mean is \(1/2\), because \(\int_0^{2\pi}b'/b=0\). Therefore a bounded lapse exists. Directly,
\[
    F_s(\theta)=e^{-s/2}\frac{b(\Phi_s\theta)}{b(\theta)},\qquad
                         \frac23\le N(\theta)\le6.
\]
For replay one may sum the periods to give
\[
 N(\theta)=\frac{1}{b(\theta)(1-e^{-P/2})}
       \int_0^{2\pi}\exp\left[-\frac12
            \int_0^u\frac{dv}{b(\theta+v)}\right]\,du .
\]

For the contrasting contracting case \(b=-\sin\theta\), \(a=1/2\), the equilibrium at \(\pi\) has \(c=-1/2\). Hence there is no bounded lapse. Its unique integrable density grows as a constant times \((\pi-\theta)^{-1/2}\), as derived using the integrating factor for the sine drift. The criterion therefore resolves both drifts, despite the same positive algebraic damping and the same minimum instantaneous adjoint damping.

## Replay

    python3 -B ch39-clock-lapse-invariant.py

The NumPy/SciPy script evaluates the one-period formula and the invariant measure mean for the rotating drift, checks the mass balance, and compares its bounded lapse with the explicit contracting sine drift. On 128 angular samples, the rotating lapse ranges approximately from \(1.182875982\) to \(3.400103879\), with normalized mass balance one. The contracting lapse at distance \(10^{-4}\) from its equilibrium is approximately \(312.159266\). The analytic criterion and exact flow ratio establish boundedness or failure for the full continuous equations.
