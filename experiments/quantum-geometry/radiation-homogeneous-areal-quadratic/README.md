# The homogeneous areal radiation Hamiltonian and its frozen polarization

The instantaneous material areal gauge has a positive frozen quadratic Hamiltonian around the expanding radiation reference. Its time-dependent canonical dynamics agrees with the marked scalar sound oscillator. Its instantaneous positive-frequency choice has a nonvanishing high-frequency creation coefficient relative to that oscillator. This distinguishes the frozen polarization from the choice supplied by the time-dependent sound dynamics.

## The exact areal trace row

Work in the smooth fixed-rest-law radiation model. The material labels are fixed and the transverse metric is isotropic. With the log-volume coordinate \(Q\) and scalar shape \(u\), set \(A=Q-u\) and \(W=T+p\). The material one-form is \(\int(T\,\delta A+W\,\delta u)\). The spatial metric is
\[
 \gamma_{ij}=J_*\operatorname{diag}(e^{A+3u},e^A,e^A),
\]
where \(J_*\) is a fixed positive reference area. Prescribe \(J_*e^A=a(\eta)^2\), a spatially homogeneous area profile, where \(\eta\) is the conformal time of the homogeneous expanding radiation reference. Put \(\mathcal H=a'/a>0\) and \(M>0\) for the ADM mass parameter. The volume is \(V=a^3e^{3u/2}\) and the spatial curvature is zero, since the transverse metric coefficient is constant along each slice. The signed orthonormal momentum density is
\[
 j=a^{-1}e^{-3u/2}\left(-\tfrac23 W_x+Wu_x\right)
\]
from the exact spatial momentum row in the material gauge. The normal material energy has the rest value \(m_0=3M^2 a\mathcal H^2e^{-u/2}\). Its exact positive Legendre branch has \(j=\frac43m_0v(1-v^2)^{-1/3}\) and \(\mathcal E=m_0(1+v^2/3)(1-v^2)^{-1/3}\). Around zero momentum this gives
\[
 \mathcal E=m_0+\frac{3j^2}{8m_0}+O(j^4).
\]
The scalar constraint in this gauge is algebraic in \(T\):
\[
        T_*=\frac W2+\frac{3M^2V}{2W}\mathcal E ,
        \qquad H_\eta=-2\mathcal H\int T_*\,dx
\]
on the branch \(W<0\). The lapse is strictly positive on this branch. [Material areal gauge](https://github.com/the-omega-institute/trureturing-experiments/blob/f75c317fe7d7f61fc1fd7703e87fbfbcee43136e/experiments/quantum-geometry/radiation-material-areal-gauge/README.md) · [Exact radiation pressure expansion](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md)

## The frozen quadratic and the evolution

Work with a nonzero real longitudinal Fourier mode of wave number \(k\), normalized to unit coordinate \(L^2\) norm. Use \(W=W_0+w\), with \(W_0=-3M^2a^2\mathcal H\) and mode amplitude \(w\). The background obeys \(W_0'=\mathcal H W_0\) and \(\mathcal H'=-\mathcal H^2\). Denote \(X=k^2/(6\mathcal H^2)\). The quadratic contribution to the Hamiltonian is
\[
 H_{\eta,2}=-\mathcal H W_0\left[
   (w/W_0)^2-u(w/W_0)+\tfrac12u^2
                     +X(w/W_0-\tfrac32u)^2\right].
\]
Indeed the rest part of \(3M^2 V\mathcal E\) is \(W_0^2 e^u\), and its pressure part at second order is \(W_0^2 X(w/W_0-3u/2)^2\) after integration on the mode. Expanding \(1/W\) gives the formula. The first three terms in brackets equal \((w/W_0-u/2)^2+u^2/4\). Thus the frozen quadratic is strictly positive. Its coefficients in the form \(A_f w^2+B_fwu+C_fu^2\) are
\[
 A_f=-\frac{\mathcal H(1+X)}{W_0},\qquad
 B_f=\mathcal H(1+3X),\qquad
 C_f=-\mathcal H W_0(1/2+9X/4).
\]
The frozen frequency is \(\Omega_f=\mathcal H\sqrt{1+5X}\), from \(4A_f C_f-B_f^2=\Omega_f^2\).

For the time-dependent Hamiltonian, shift to \(Y=w-\tfrac32W_0u\). The term \(\tfrac32W_0 u u'\) in the one-form differs from a total time derivative by \(-\tfrac34W_0' u^2\). The Hamiltonian in \(Y,u\) is consequently
\[
                 H_{\eta,2}^{Y}=A_fY^2-2\mathcal H Yu
                                          -\tfrac12\mathcal H W_0u^2.
\]
In the old uniform-volume gauge the first momentum shift of the marked sound calculation gives \(W_{\rm old}=p-dk^2u\), with \(d=M^2a^2/(2\mathcal H)\). In conformal time the old quadratic is
\[
 H_{\rm old}=A_f W_{\rm old}^2+2\mathcal H XW_{\rm old}u
                                         -\mathcal H W_0 X u^2 .
\]
The time-dependent substitution \(W_{\rm old}=Y+W_0u\) changes its Hamiltonian by \(+\tfrac12W_0'u^2\), and direct expansion gives \(H_{\eta,2}^{Y}\). This agrees with the geometric embedding change to homogeneous area: the old slice is displaced by \(f=u/(2\mathcal H)\), and the new \(W\) perturbation is \(w=W_{\rm old}+\tfrac12W_0u\). Therefore the area and volume calculations lead to the same canonical sound evolution. The homogeneous area choice here describes smooth solutions around the homogeneous reference. It is a different time prescription from the material areal clock with nonconstant initial area on the large-amplitude data. [Marked sound quadratic and shifts](https://github.com/the-omega-institute/trureturing-experiments/blob/44093a62cceaf24e8ebd44ffbaecc9572c2656b3/experiments/quantum-geometry/volume-scalar-sound/README.md)

## Frozen complex structure compared with the sound oscillator

After the usual time-dependent canonical normalization, the radiation curvature variable has \(\{q_c,P_c\}=1\) and \(q_c''+\omega^2q_c=0\), where \(\omega=k/\sqrt3\). Put \(C_*=\sqrt3 Ma\mathcal H\), so that \(C_*^2=-\mathcal H W_0\). The existing symplectic map, inverted for the old shape and its shifted momentum, gives
\[
 u=\frac{P_c-2\mathcal H q_c}{C_*},\qquad
 W_{\rm old}=\frac{W_0(P_c-\mathcal H q_c)}{C_*}.
\]
Using \(w=W_{\rm old}+W_0u/2\), we get \(w=W_0(\tfrac32P_c-2\mathcal H q_c)/C_*\). At a fixed reading, complete the areal square by \(J=w+B_fu/(2A_f)\). Thus
\[
                  J=\frac{W_0}{C_*(1+X)}
                            [P_c+\mathcal H(X-1)q_c].
\]
The area canonical coordinates \(q_f=u/\sqrt{2A_f}\), \(p_f=\sqrt{2A_f}J\) put the frozen Hamiltonian into \((p_f^2+\Omega_f^2q_f^2)/2\). Let \(S_k\) be the matrix from the normalized sound coordinates \((\sqrt{\omega}q_c,P_c/\sqrt{\omega})\) to the normalized frozen coordinates \((\sqrt{\Omega_f}q_f,p_f/\sqrt{\Omega_f})\). This is a real symplectic matrix. Its upper-right entry is positive, with square equal to
\[
                       \frac{\Omega_f\omega}{2\mathcal H^2(1+X)}.
\]
The lower-left entry is negative for sufficiently large \(k\), and both diagonal entries are \(O(k^{-1})\). Since \(\omega^2=2X\mathcal H^2\), the off-diagonal limit and determinant give
\[
                  S_k\longrightarrow
                    \begin{pmatrix}0&(5/2)^{1/4}\\
                              -(2/5)^{1/4}&0\end{pmatrix}.
\]
In the complex coordinates \((Q+iP)/\sqrt2\) built from the normalized real coordinates, the antilinear coefficient of a real symplectic matrix is
\(\tfrac12(S_{11}-S_{22}+i(S_{21}+S_{12}))\). Its limiting modulus here is \(\big((5/2)^{1/4}-(2/5)^{1/4}\big)/2>0\). Hence it is not square summable even over the longitudinal modes of the circle. The instantaneous frozen areal polarization is inequivalent to the sound polarization in the infinite-mode Fock space. The corrected time-dependent canonical transfer above still implements the same radiation sound representation. The result uses the fixed-reference scalar truncation with smooth isentropic dynamics. [Canonical curvature oscillator](https://github.com/the-omega-institute/trureturing-experiments/blob/8b7bc9d001e54088eab2a65103986be46106c8c8/experiments/quantum-geometry/comoving-curvature/README.md)

## Replay

The standard-library companion checks the pinned sources, the frozen quadratic and its two time-dependent shifts with exact rational arithmetic. It evaluates the normalized symplectic matrix at large finite wave numbers. The analytic limit above identifies the large-wave-number creation coefficient.

~~~sh
python3 ch39-radiation-homogeneous-areal-quadratic.py
~~~

Use the optional source-directory argument if the pinned experiments are outside the sibling layout.
