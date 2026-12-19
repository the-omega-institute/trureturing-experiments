# The linear symplectic form on the null-foot area clock

The initial-null-foot area clock admits a linear comparison with the known marked radiation sound oscillator around a homogeneous expanding solution. The full induced metric and momentum perturbations preserve the reduced symplectic form. The shape perturbation stays the same. The trace-free shape momentum alone has a different Poisson bracket with it, including an unbounded cubic high-frequency term on arbitrarily short fixed reading intervals. The initial-slice term of the area clock is essential for this bracket.

[Initial-null-foot area clock](https://github.com/the-omega-institute/trureturing-experiments/blob/e5754f30059f5f01f373cbf103d6d7986f9b1b5d/experiments/quantum-geometry/radiation-null-foot-area-clock/README.md) · [Marked scalar sound](https://github.com/the-omega-institute/trureturing-experiments/blob/44093a62cceaf24e8ebd44ffbaecc9572c2656b3/experiments/quantum-geometry/volume-scalar-sound/README.md)

## Embedding the new reading

Work to first order around a spatially flat expanding radiation reference with scale \(a(\eta)\), conformal Hubble rate \(\mathcal H=a'/a\), and initial reading \(\eta_0>0\). Fix the background and the initial surface in the material spatial gauge. Use each nonzero real longitudinal Fourier mode on a coordinate circle of period \(2\pi\), with spatial functions orthonormal for the coordinate integral. Let \(k>0\) be its wave number. The previous volume clock has shape perturbation \(u\) and trace-free shape momentum \(p\), with reduced canonical form \(dp\wedge du\). We use \(d\) below as a coefficient and \(\delta\) for differentials on the linear solution space. The scalar perturbation of the log-volume coordinate \(Q=(2/3)\log(V_\gamma/V_*)\) is zero in that clock. Its trace perturbation is
\[
        T_1=-d k^2u,\qquad d=\frac{M^2a^2}{2\mathcal H}.
\]
Here \(M\) is the Planck parameter of the marked ADM model. The initial shape amplitude \(u_0\) can vary with the solution.

The orbit area in these coordinates is \(a^2(1-u)\) through first order. The background null feet on the original initial surface are at \(x\pm(\eta-\eta_0)\). In the area clock, their perturbations multiply the spatial derivative of the homogeneous initial area, which is zero. Hence the perturbation of the average of the two initial areas is \(-a_0^2\cos(k(\eta-\eta_0))u_0\) on this real Fourier mode. This applies to both cosine and sine modes. The perturbation of the null-foot clock on the old slice is
\[
    -a^2 u+a_0^2\cos(k(\eta-\eta_0))u_0.
\]
The background clock is \(a^2-a_0^2\), with derivative \(2\mathcal H a^2\). Its fixed-reading slice in the perturbed spacetime has embedding \(\eta+f\) in the old coordinates, where the time displacement and new log-volume perturbation obey
\[
        q_1=2\mathcal H f=u-A_k u_0,\qquad
        A_k=\frac{a_0^2}{a^2}\cos(k(\eta-\eta_0)).
\]
The material spatial labels remain fixed. The first-order induced spatial metric gains the isotropic term \(2\mathcal H f\,\gamma_{\rm bg}\), with no change to the shape \(u\); terms involving the old perturbed shift and the graph slope are quadratic.

## Canonical momentum on the new leaf

Use \(K=+\mathcal L_N\gamma/2\) and \(\pi^i{}_j=(M^2/2)\sqrt{\det\gamma}(K^i{}_j-K^a{}_a\delta^i{}_j)\), with the future unit normal. The spatial component of the normal of \(\eta+f\) relative to the previous normal is \(a^{-1}\partial_i f\) to first order in coordinate components. The mixed curvature therefore gains \(a^{-1}\partial^i\partial_j f\). The background terms evaluated at the new embedding contribute the background derivatives times \(f\). In the anisotropic combination \(p=2\pi^x{}_x-\pi^y{}_y-\pi^z{}_z\) the isotropic contributions cancel. For \(T=\operatorname{tr}\pi\) the Hessian term has the opposite sign. Thus, on a longitudinal mode,
\[
 \begin{split}
        p_{\rm a}&=p+M^2a^2 f_{xx}=p-d k^2q_1,\\
        T_{\rm a,1}&=T_1+T_{\rm bg}'f-M^2a^2 f_{xx}
           =-dk^2 u+
                 \left(dk^2+\frac{T_{\rm bg}'}{2\mathcal H}\right)q_1 .
 \end{split}
\]
These statements are first-order variations in the full ADM phase data.

The exact material spatial canonical one-form splits into \(T\,\delta Q+p\,\delta u\) in the scalar sector. The initial-surface perturbation affects \(q_1\), and \(Q\) now has a nonzero variation even when the area reading is fixed. On the linear solution space the new form is therefore
\[
 \begin{split}
 \delta p_{\rm a}\wedge\delta u+\delta T_{\rm a,1}\wedge\delta q_1
   &=\delta p\wedge\delta u-dk^2\delta q_1\wedge\delta u
                     -dk^2\delta u\wedge\delta q_1\\
   &=\delta p\wedge\delta u .
 \end{split}
\]
The terms proportional to \(\delta q_1\wedge\delta q_1\) vanish. The equality holds for variations of the initial amplitude \(u_0\) as well as the current amplitude. The repaired canonical momentum in the material area chart is \(p_{\rm a}+dk^2q_1=p\). Equivalently the added trace-volume term can be retained in the symplectic form. [Material canonical split](https://github.com/the-omega-institute/trureturing-experiments/blob/6d720514e0f52f34198b4125dd5cf05a3826d0a6/experiments/quantum-geometry/canonical-trace-graph/README.md)

## Bracket of the shape momentum without the volume contribution

For radiation, use the comoving canonical oscillator \((x_c,P_c)\) with \(\{x_c,P_c\}=1\), frequency \(\omega=k/\sqrt3\), and the real symplectic map from the marked acoustic chart. Inverting that map gives
\[
 u=\frac{P_c-2\mathcal H x_c}{C_*},\qquad
 C_*=\sqrt3 M a\mathcal H.
\]
On the radiation reference \(a\mathcal H\) is constant, so \(C_*\) is the same at \(\eta\) and \(\eta_0\). The canonical oscillator transfer is the rotation corresponding to \(x_c''+\omega^2 x_c=0\). With \(\Delta=\eta-\eta_0\), \(c=\cos(\omega\Delta)\), \(r=\sin(\omega\Delta)\), its backward transfer gives
\[
 x_{c,0}=c x_c-rP_c/\omega,\qquad
 P_{c,0}=\omega r x_c+cP_c.
\]
Consequently
\[
 u_0=C_*^{-1}\big[(\omega r-2\mathcal H_0 c)x_c+
                           (c+2\mathcal H_0 r/\omega)P_c\big],
\]
where \(\mathcal H_0=\mathcal H(\eta_0)\). Taking the determinant of the two coefficient rows yields
\[
 \{u,u_0\}=\frac{2(\mathcal H_0-\mathcal H)c-
                           (\omega+4\mathcal H\mathcal H_0/\omega)r}{C_*^2}.
\]
Since \(\{u,p\}=1\), the unrepaired shape momentum on the area leaf satisfies
\[
              \{u,p_{\rm a}\}=1+dk^2 A_k\{u,u_0\}.
\]
All brackets here are at a fixed background reading and vary the solutions, including their initial scalar data. [Comoving oscillator and canonical map](https://github.com/the-omega-institute/trureturing-experiments/blob/8b7bc9d001e54088eab2a65103986be46106c8c8/experiments/quantum-geometry/comoving-curvature/README.md)

At \(\Delta=0\) the bracket is one, as expected for the original marked slice. At any of the fixed intervals \(\Delta=\pi/m\), with positive integer \(m\), take the longitudinal subsequence \(k=2mj\). Then \(A_k=a_0^2/a^2>0\). The numbers \(j/\sqrt3\) are dense modulo one, so the acoustic sine values \(\sin(2\pi j/\sqrt3)\) attain values above \(1/2\) and below \(-1/2\) on infinite subsequences. On these subsequences \(\{u,p_{\rm a}\}\) grows in magnitude like \(k^3\) with opposite signs. Arbitrarily short positive fixed intervals have this property. The trace-volume term exactly cancels the noncanonical bracket. This shows why a quantization that takes only \(u,p_{\rm a}\) as a pair with canonical commutator would use a different linear symplectic structure.

On the repaired pair \((u,p_{\rm a}+dk^2q_1)\) the linear scalar representation and comoving curvature oscillator are exactly the existing ones. In particular the known square-summable creation part for that comoving map still applies. The nonlinear ADM reduction in the area clock remains open. The comparison does not assign a canonical dynamics to the unrepaired pair.

## Replay

The standard-library script checks the pinned area-clock and acoustic sources, the exact symplectic cancellation, the bracket determinant and a numerical illustration of the opposite high-frequency subsequences. The calculation above establishes unboundedness using irrational rotations.

~~~sh
python3 ch39-radiation-area-clock-linear-symplectic.py
~~~

Use the optional source-directory argument if the pinned experiments are outside the sibling layout.
