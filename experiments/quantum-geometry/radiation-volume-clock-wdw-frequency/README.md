# Volume-clock frequency mixing in the ordinary Wheeler–DeWitt ordering

The homogeneous charged radiation model gives both a positive square-root reduction in the volume reading and a second-order Wheeler–DeWitt comparison. Their ordinary differential constraints differ for positive radiation density. The second-order model can be solved exactly in Bessel functions, giving a nonzero conversion between the past and future frequency bases. Its conserved-current normalization also identifies the time-dependent generator of a positive-current branch.

## Two quantizations of the homogeneous constraint

Use the exact homogeneous radiation and massless scalar constraint in the canonical volume variables \(Q,u,\varphi\) with corresponding momenta \(T,p,J\), after multiplication by \(3M^2 V>0\). It is
\[
                  -T^2+p^2+C_s J^2+D e^Q=0 ,
\]
where \(V=V_*e^{3Q/2}\), \(C_s>0\), and \(D>0\). Define \(E=(p^2+C_sJ^2)^{1/2}\), \(H_Q=(E^2+D e^Q)^{1/2}\). The previous reduced quantization selects \(T=-H_Q\) and evolves the conserved momentum amplitudes by \(i\hbar\partial_Q\psi=H_Q\psi\). [Exact homogeneous volume-clock quantization](https://github.com/the-omega-institute/trureturing-experiments/blob/ef8b10576db5824b10c855a90082093d27fb1dd7/experiments/quantum-geometry/radiation-charged-volume-clock/README.md)

For the second-order comparison choose the ordinary ordering of the rescaled scalar constraint, \(T=-i\hbar\partial_Q\) and multiplication by \(p,J\). For every fixed \(E>0\), its mode equation is
\[
                        \hbar^2\chi''+H_Q^2\chi=0.                 \tag{1}
\]
Primes refer to \(Q\). Since the reduced equation gives
\[
                 \hbar^2\psi''+H_Q^2\psi=-i\hbar H_Q'\psi ,
\qquad
                 H_Q'=\frac{D e^Q}{2H_Q}>0 ,
\]
its nonzero solutions do not satisfy (1). The factorized constraint
\((i\hbar\partial_Q+H_Q)(i\hbar\partial_Q-H_Q)\psi=0\) would instead give the second-order equation with coefficient \(H_Q^2+i\hbar H_Q'\). The comparison below uses (1), whose real coefficient gives the conserved indefinite current
\[
         j(\chi)=i\hbar(\bar\chi\chi'-\bar\chi'\chi) .
\]
The sign convention gives current \(+1\) to a mode \(e^{-iEQ/\hbar}/\sqrt{2E}\) in the past. No quantization of the mode coefficients as an extra field is required.

## Exact incoming and outgoing bases

Put \(z=2\sqrt D\,e^{Q/2}/\hbar\) and \(\lambda=2E/\hbar>0\). Equation (1) becomes
\[
                   z^2\chi_{zz}+z\chi_z+(z^2+\lambda^2)\chi=0 .
\]
For the past frequency basis choose
\[
 U_E(Q)=N_E J_{-i\lambda}(z),\qquad
        N_E=\frac{\Gamma(1-i\lambda)}{\sqrt{2E}}
                     \left(\frac{\sqrt D}{\hbar}\right)^{i\lambda}.
\]
The Bessel power series gives \(U_E=e^{-iEQ/\hbar}(1+O(e^Q))/\sqrt{2E}\) as \(Q\to-\infty\), with the corresponding differentiated asymptotic. Hence its conserved current is one. The conjugate \(\overline U_E\) has current minus one and the two are linearly independent. The current pairing between the two vanishes by antisymmetry of the Wronskian. [NIST DLMF 10.2 and 10.7](https://dlmf.nist.gov/10.7)

The future positive-current basis is
\[
 V_E(Q)=C_E H^{(2)}_{i\lambda}(z),\qquad
 C_E=\sqrt{\frac{\pi}{2\hbar}}e^{\pi\lambda/2-i\pi/4}.
\]
The large-argument Hankel expansions and their differentiated forms give
\[
                  V_E(Q)=\frac{e^{-iz}}{\sqrt{\hbar z}}
                               (1+O(z^{-1})) .
\]
The same current calculation yields \(j(V_E)=1\). Its phase agrees with the future reduced WKB phase at leading order because \(H_Q/\hbar\sim z/2=dz/dQ\). The asymptotic errors are uniform for \(E\) in any compact subset of \((0,\infty)\) at fixed \(D,\hbar>0\). [NIST DLMF 10.17](https://dlmf.nist.gov/10.17)

The Bessel identities
\(J_{-i\lambda}=(H^{(1)}_{-i\lambda}+H^{(2)}_{-i\lambda})/2\),
\(H^{(1)}_{-i\lambda}=\overline{H^{(2)}_{i\lambda}}\) for \(z>0\) and
\(H^{(2)}_{-i\lambda}=e^{\pi\lambda}H^{(2)}_{i\lambda}\)
give the exact change of basis
\[
              U_E=\alpha_E V_E+\beta_E\overline V_E,\qquad
              \alpha_E=\frac{N_Ee^{\pi\lambda}}{2C_E},\quad
              \beta_E=\frac{N_E}{2\overline C_E}.
\]
Taking the currents and using \(j(U_E)=j(V_E)=1\) yields
\[
 |\alpha_E|^2-|\beta_E|^2=1,\qquad
 \frac{|\beta_E|}{|\alpha_E|}=e^{-\pi\lambda},\qquad
 |\beta_E|^2=\frac1{\exp(4\pi E/\hbar)-1}.                       \tag{2}
\]
Thus past positive frequency gives a strictly nonzero negative-frequency coefficient at future infinity for every finite \(E>0\). [NIST DLMF 10.4](https://dlmf.nist.gov/10.4)

These are coefficients for changes of basis of the classical linear equation (1) with a conserved indefinite current. In particular the positive-current subspace defined by pure past positive frequency differs from the future one. Their common part at a fixed \(E>0\) is zero.

## Current-normalized clock readout

At each \(E>0\), a current-one mode \(U_E\) is nowhere zero, since a zero would force \(j(U_E)=0\) there. Write \(U_E=\rho_E e^{-i\theta_E}\) with continuous phase and \(\rho_E>0\). Direct substitution into the real differential equation and the current gives
\[
        g_E=\hbar\theta_E'=\frac1{2\rho_E^2}>0,\qquad
        \rho_E''+\frac{H_Q^2}{\hbar^2}\rho_E=
                          \frac1{4\hbar^2\rho_E^3}.               \tag{3}
\]
Hence a solution \(\chi_E=A(E)U_E\) in the incoming subspace has a current-normalized equal-reading amplitude
\[
               \psi_E(Q)=\sqrt{2g_E(Q)}\,\chi_E(Q)
                        =A(E)e^{-i\theta_E(Q)} .
\]
For amplitudes on the conserved momentum variables this pointwise map is an isometry from the positive-current solution norm to the \(L^2(dp\,dJ)\) readout norm. It acts fiberwise in a fixed charge representation as well. It gives exact unitary equal-reading evolution by multiplication with the real phase differences, with generator \(g_E\). Measurability follows from the displayed special-function solutions, and continuity in \(Q\) on the whole amplitude space follows by dominated convergence of the unit-modulus phase multipliers. Strong differential evolution holds on vectors with compactly supported conserved-momentum amplitudes away from \(E=0\), where the generator is bounded on compact clock intervals.

If this generator could equal the reduced square-root \(H_Q\) for all readings at a fixed \(E\), (3) would require \(\rho_E=(2H_Q)^{-1/2}\) and \(\rho_E''=0\). Such an affine function of \(Q\) cannot simultaneously converge to \((2E)^{-1/2}>0\) in the past and to zero in the future. Thus the current-normalized ordinary constraint readout and the reduced branch evolution have different phases.

This difference also has a nonvanishing future amplitude. At every fixed \(E>0\), the Hankel asymptotic gives
\[
 \frac{g_E(Q)}{H_Q}
    =\frac{1}{|\alpha_E e^{-iz}+\beta_E e^{iz}|^2}+o(1)
                       \qquad(Q\to\infty).                       \tag{4}
\]
The leading denominator stays strictly positive because
\(|\alpha_E|>|\beta_E|\). Since \(z\) is continuous, strictly increasing and unbounded, the limiting lower and upper values are respectively
\[
       \liminf \frac{g_E}{H_Q}=(|\alpha_E|+|\beta_E|)^{-2},
       \qquad
       \limsup \frac{g_E}{H_Q}=(|\alpha_E|-|\beta_E|)^{-2}.
\]
They are different by (2). For the outgoing positive-current branch the analogous \(g_E/H_Q\) tends to one by its pure future Hankel asymptotic. Both current-normalized phase constructions are unitary, but choose different positive-current sectors of the ordinary constraint.

## Ordinary slice norms and their future oscillation

Another equal-reading probability prescription normalizes the ordinary \(L^2\) slice \(\chi(Q,p,J)\) whenever it is square integrable. For the incoming positive-current mode, set \(\omega=H_Q/\hbar\). The differential equation gives
\[
 \frac{d}{dQ}\left(|U_E|^2+\frac{|U_E'|^2}{\omega^2}\right)
                    =-2\frac{\omega'}{\omega^3}|U_E'|^2\le0 .
\]
The past limit of the expression in parentheses is \(1/E\). Thus \(|U_E|^2\le 1/E\) for all readings. For an incoming amplitude \(f\) satisfying \(\int |f|^2/E<\infty\), dominated convergence yields
\[
 \left\|U_E(Q) f-e^{-iEQ/\hbar}\frac{f}{\sqrt{2E}}\right\|_2
                    \longrightarrow0\quad(Q\to-\infty).
\]
The normalized ordinary past momentum law therefore has density proportional to \(|f|^2/E\). The past area law of the preceding volume-clock experiment carries over to the normalized weighted amplitude \(f/\sqrt{2E}\), by the same norm comparison and bounded characteristic-function tests. In particular the charged area tends to zero in probability. The ordinary slice condition holds automatically in a fixed nonzero-charge fiber. In the real scalar continuum it holds for bounded compactly supported amplitudes. At a finite reading with \(J_0(z)\ne0\), the low-energy asymptotic \(\sqrt{2E}U_E\to J_0(z)\) shows that an amplitude violating the weighted integrability condition has infinite ordinary slice norm. Here \(J_0(z)\) denotes the Bessel function of order zero.

The late-time ordinary slice has a further distinction. For \(f\) supported on a compact energy interval away from zero, the asymptotics in (4) are uniform. With the above phase choices one has \(\alpha_E\overline{\beta_E}=i/(2\sinh(\pi\lambda))\), as follows from the expression for \(C_E\) and the current difference. Consequently,
\[
 \hbar z |U_E(Q)|^2=\coth(\pi\lambda)+
                       \operatorname{csch}(\pi\lambda)\sin(2z)+O(z^{-1}).
\]
For every sequence with \(2z\bmod 2\pi\to\vartheta\), the future normalized ordinary momentum law converges in total variation to the normalized weight
\[
 |f(p,J)|^2\big[\coth(2\pi E/\hbar)+
                       \operatorname{csch}(2\pi E/\hbar)\sin\vartheta\big].
\]
At \(\vartheta=\pi/2\) and \(3\pi/2\), these weights are \(|f|^2\coth(\pi E/\hbar)\) and \(|f|^2\tanh(\pi E/\hbar)\), respectively. They give different normalized laws for amplitudes supported on two separated energy bands of positive probability because their ratio varies strictly with \(E\). Thus even a continuous distribution of conserved charges need not remove the ordinary slice oscillation. The current-normalized readout above instead preserves the momentum distribution at every reading.

The same subsequence limits hold throughout the weighted domain \(\int |f|^2/E<\infty\). For this, set \(y(z)=\sqrt z\,U_E(z)\) and \(K(z)=1+(\lambda^2+1/4)/z^2\). Then \(y_{zz}+Ky=0\), and \((|y_z|^2+K|y|^2)_z=K'|y|^2\le0\). At \(z_0=\max(1,\lambda)\), the preceding monotone-energy estimate gives \(|U_E|^2\le1/E\) and \(|(U_E)_z|^2\le(1+\lambda^2/z_0^2)/E\). Thus \(|y_z|^2+K|y|^2\le 7z_0/E\) at \(z_0\) and all larger \(z\). For \(1\le z\le z_0\), the bound \(z|U_E|^2\le z_0/E\) already holds. Together these estimates yield the uniform bound
\[
                     \hbar z |U_E|^2\le7(2+\hbar/E),\qquad z\ge1.
\]
Dominated convergence now gives total-variation convergence along every phase subsequence for any nonzero \(f\) in the weighted domain. The two extremal normalized weights are distinct whenever the energy law is nonconstant. At an isolated clock reading where \(J_0(z)=0\), analyticity of the Bessel function in its order gives \(U_E=O(\sqrt E)\) as \(E\downarrow0\). The ordinary slice at such a reading exists for every \(L^2\) amplitude. At readings with \(J_0(z)\ne0\) the weighted domain is necessary and sufficient, so this is also the domain on which ordinary slices exist at all readings.

## Charge continuum and small energy

For \(L^2(dp\,dJ)\), the exceptional set \(E=0\) has zero measure. In a fixed-charge \(L^2(dp)\) representation it also has zero measure whenever present. Thus the preceding incoming and outgoing isometries each cover their full corresponding amplitude Hilbert space. The current-normalized incoming readout makes sense for arbitrary square integrable amplitudes, with its weighted current norm, because the phase multiplier has modulus one.

The coefficient \(\beta_E\) in (2) is unbounded as \(E\downarrow0\), with \(|\beta_E|^2\sim\hbar/(4\pi E)\). In every nonzero fixed-charge fiber \(E\ge\sqrt{C_s}|J|\), so the coefficient maps are bounded. In the real scalar continuum, choose a bounded compactly supported amplitude. Its negative-frequency outgoing coefficient norm is finite near \(E=0\), because the change of variables from \(p,J\) to polar coordinates of \(p,\sqrt{C_s}J\) has area measure \(E\,dE\,d\vartheta/\sqrt{C_s}\). Nevertheless the coefficient map is an unbounded multiplier on the entire \(L^2(dp\,dJ)\). For example an amplitude behaving as \(E^{-s}\) near zero is square integrable for \(s<1\), while its negative-frequency coefficient is not square integrable when \(1/2\le s<1\). In the scalar-free fiber \(J=0\) a continuous nonzero amplitude at \(p=0\) already has a logarithmically divergent negative-frequency coefficient norm. The incoming conserved current is still one per normalized coefficient, as the positive and negative components have difference one pointwise.

The ordinary second-order and reduced first-order quantizations thus make distinct measurable clock-evolution predictions under their respective phase and readout prescriptions. Establishing an operational clock conversion that also transforms relational observables remains a further problem.

## Replay

The companion verifies the pinned exact volume-clock reduction, Bessel mode equation and normalized current by convergent series at finite arguments, the frequency coefficient identities, and the contrasting small-energy integrability in one and two dimensions.

~~~sh
python3 -B ch39-radiation-volume-clock-wdw-frequency.py
~~~
