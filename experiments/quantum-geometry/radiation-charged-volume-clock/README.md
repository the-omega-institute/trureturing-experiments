# Exact charged homogeneous volume-clock quantization

The smooth homogeneous Einstein–radiation–scalar model has a second exact deparametrization using the metric volume as clock. Its Hamiltonians are commuting positive square-root operators. They have a complete norm-controlled comparison with free evolution at the zero-volume end, and the same charged and uncharged geometric distinction reappears in the probability laws of relational area measurements.

## Exact classical reduction

Use unit coordinate cell volume and the homogeneous diagonal metric
\[
 \gamma=V_*^{2/3}\operatorname{diag}
       (e^{Q+2u},e^{Q-u},e^{Q-u}),\qquad V=V_*e^{3Q/2},
\]
with positive reference density \(V_*\). The transverse radius is \(a=V_*^{1/3}e^{(Q-u)/2}\), and the longitudinal scale is \(b_x=V_*^{1/3}e^{Q/2+u}\). Write the homogeneous gravitational mixed momentum density as \(T\delta^i_j/3+(p/6)\operatorname{diag}(2,-1,-1)\) and include the homogeneous real scalar pair \((\varphi,J)\). The canonical one-form is
\[
                       T\,dQ+p\,du+J\,d\varphi .
\]
Take a strictly positive radiation coefficient \(m_*\), positive ADM normalization \(M^2\), vanishing homogeneous curvature and material spatial momentum. The scalar constraint is precisely
\[
            \frac{p^2-T^2}{3M^2V}+m_*V^{-1/3}
                              +\frac{J^2}{2V}=0 .
\]
The constant geometric shear and scalar charges are \(S=p/M^2\) and \(J\), with Einstein coupling \(\kappa=1/M^2\). In particular \(T=-M^2\dot V\) on the expanding branch. These identities follow by inserting the diagonal extrinsic curvature into the ADM momentum density \(\pi^i{}_j=(M^2/2)V(K^i{}_j-K\delta^i_j)\). The same constraint in proper time gives the exact volume equation of the scalar-charge instability experiment. [Material area reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/f75c317fe7d7f61fc1fd7703e87fbfbcee43136e/experiments/quantum-geometry/radiation-material-areal-gauge/README.md), [Coupled classical solution](https://github.com/the-omega-institute/trureturing-experiments/blob/966df0b17007b96b8d3c040ae1fb86a083910e43/experiments/quantum-geometry/radiation-stiff-horizon-instability/README.md)

Uniform increasing \(Q\) is an exact clock in this homogeneous expanding solution. Pull back the scalar-constraint graph at the negative trace root, so the Hamiltonian generating evolution in \(Q\) is
\[
 H_Q(p,J)=\sqrt{p^2+C_sJ^2+D e^Q},\qquad
 C_s=3M^2/2,\quad D=3M^2m_* V_*^{2/3}>0 .
 \tag{1}
\]
This is the homogeneous realization of the volume-clock action. [Exact local volume-clock reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/d9d5625ec0a8db2424350613b9aab35727f89d0e/experiments/quantum-geometry/local-volume-clock/README.md)

Both \(p,J\) are conserved. For \(E=(p^2+C_sJ^2)^{1/2}>0\), the two velocity functions are
\[
      \frac{du}{dQ}=\frac{p}{H_Q},\qquad
      \frac{d\varphi}{dQ}=\frac{C_sJ}{H_Q}.
\]
In the past \(Q\to-\infty\) they tend to \(p/E,C_sJ/E\). Hence the geometric radius has leading volume power \(\frac13(1-p/E)\) and the longitudinal scale power \(\frac13(1+2p/E)\). The former recovers the scalar-charge power \(\delta\) of the exact proper-time solution, with \(E=M^2 L\) and \(p=M^2 S\). For \(J=0,p>0\), the transverse radius has a strictly positive limit.

The relation to the material-area Hamiltonian also follows without a separate constraint. Put \(v=\log a\), so \(Q=2v+u-\frac23\log V_*\) and the canonical form becomes \(2T\,dv+(T+p)\,du+J\,d\varphi\). The positive expanding area variable is \(R=-(T+p)\). Substituting \(T=-R-p\) into the constraint gives
\[
 p=\frac{C a^2e^u+C_sJ^2-R^2}{2R},\qquad
 H_v=-2T=R+\frac{C a^2e^u+C_sJ^2}{R},
\]
where \(C=3M^2 m_*\). Thus the area-time lapse is \(d\tau/dv=3M^2V/R\), which also follows by dividing the volume lapse by \(dv/dQ=(1-p/H_Q)/2\). The two classical clocks are exactly compatible while their regular expanding branches hold. The previously constructed logarithmic-chart reciprocal ordering uses this area Hamiltonian.

## Commuting quantum Hamiltonians and the past reference dynamics

In the momentum representation take \(L^2(\mathbb R^2,dp\,dJ)\), with canonical position operators \(i\hbar\partial_p,i\hbar\partial_J\), \(\hbar>0\). Also consider any separate fixed-charge fiber on \(L^2(\mathbb R,dp)\), where \(\varphi\) is absent. For every finite \(Q\), the function in (1) is real, positive and has a self-adjoint multiplication realization. All these operators have the common natural domain of multiplication by \(E\) because
\[
                 0\le H_Q-E\le \sqrt D\, e^{Q/2} .
\]
They commute and generate the exact unitary propagator by multiplication with
\[
 U(Q,Q_0)=\exp\left[-\frac{i}{\hbar}\int_{Q_0}^{Q}H_s\,ds\right].
\]
The domain vectors satisfy the Schrödinger equation strongly, by dominated convergence on compact clock intervals. All vectors have strongly continuous unitary evolution.

Since \(H_Q-E\) has integrable norm bound on \((-\infty,Q_0]\), the phase shift
\[
 \Phi_{Q_0}(E)=\int_{-\infty}^{Q_0}(H_s-E)\,ds
\]
defines a bounded multiplication operator. For \(E>0\), elementary integration gives
\[
 \Phi_{Q_0}(E)
      =2(H_{Q_0}-E)-2E\log\left(\frac{H_{Q_0}+E}{2E}\right).
 \tag{2}
\]
Its value at \(E=0\) is \(2\sqrt D\,e^{Q_0/2}\), the continuous limit. Differentiation in \(Q_0\) and the vanishing limit at \(-\infty\) verify (2).

Define the normalized incoming state \(f=e^{i\Phi_{Q_0}(E)/\hbar}\psi_0\). Then the exact comparison is
\[
 \left\|U(Q,Q_0)\psi_0-e^{-i(Q-Q_0)E/\hbar}f\right\|
        \le\frac{2\sqrt D}{\hbar}e^{Q/2}\|\psi_0\| .
 \tag{3}
\]
It follows from the remaining phase integral below \(Q\). The incoming-state map is unitary, so every incoming state occurs. In particular (3) is a complete operator-norm past comparison with free square-root evolution.

## Relational shape and area laws at zero volume

At each \(Q\), measure \(u\) as canonical position, and \(a(Q)=V_*^{1/3}\exp((Q-u)/2)\) by its spectral calculus. Let \(\mathbb P_Q\) be the measurement law on the exactly evolved state. For \(Q\to-\infty\), the rescaled shape law of \(u/Q\) converges weakly to the law of \(p/E\) under \(|\psi_0(p,J)|^2dp\,dJ\) (or the fixed-fiber law). In the real-scalar representation the joint law of \((u/Q,\varphi/Q)\) converges to that of \((p/E,C_sJ/E)\).

For a proof apply the characteristic function of the commuting position operators to the free comparator in (3). In the momentum representation, the exponent \(e^{i(\alpha u+\beta\varphi)/Q}\) translates \((p,J)\) by \(-\hbar(\alpha,\beta)/Q\). The phase difference of the comparison evolution consequently tends pointwise at \(E>0\) to \(\alpha p/E+\beta C_sJ/E\) in the exponential. Translation of \(f\) converges in norm, by strong continuity of translations on \(L^2\). Dominated convergence for the remaining bounded phases gives the joint characteristic function
\[
 \int |\psi_0(p,J)|^2
            \exp[i(\alpha p+\beta C_sJ)/E]\,dp\,dJ .
\]
Here \(|f|=|\psi_0|\); the exceptional set \(E=0\) has measure zero. The fixed-charge calculation uses only the \(p\)-translation. The exact evolution has the same limit by (3) and the unit norm of each characteristic-function operator. The continuity theorem for characteristic functions gives weak convergence.

For any reference transverse radius \(a_{\rm ref}>0\), this implies the logarithmic measurement scaling
\[
 \frac{\log(a(Q)/a_{\rm ref})}{Q}
            \ \xrightarrow{\ \mathrm{law}\ }\ 
                         \frac12(1-p/E).
 \tag{4}
\]
At fixed nonzero charge the right hand side is strictly positive almost surely. It is also strictly positive for every normalizable vector in the real scalar representation since \(J=0\) has measure zero. For \(\epsilon>0\) and \(\eta>0\), at sufficiently negative \(Q\) the event \(a(Q)\ge\epsilon\) implies that the rescaled logarithm in (4) is at most \(\eta\). The closed-set upper bound for weak convergence and \(\eta\downarrow0\) give
\[
               \lim_{Q\to-\infty}\mathbb P_Q(a(Q)\ge\epsilon)=0 .
 \tag{5}
\]
Thus the transverse radius and transverse area tend to zero in probability in these charged quantum sectors.

For the scalar-free fiber \(J=0\), on the initial positive-shear subspace \(p>0\) the free generator \(E=p\). In the position representation \(e^{-i(Q-Q_0)p/\hbar}\) translates the shape distribution by \(Q-Q_0\). Equation (3) therefore gives convergence of the distribution of \(\log a(Q)\) to that of
\[
            \log V_*^{1/3}+(Q_0-u)/2
\]
measured on the incoming state \(f\). This convergence holds in total variation of the probability laws because the compared normalized wave functions converge in Hilbert norm and share a translated measurement. The limiting radius law is supported on strictly positive radii. On the negative-shear subspace \(p<0\), (5) holds by (4), since \(p/E=-1\). For a general normalized vector in the scalar-free fiber, decompose its incoming comparator into the two shears. For bounded continuous tests of \(a(Q)\) having a continuous value at zero, the cross term tends to zero. Indeed the free positive-shear shifted shape packet and the free negative-shear shifted packet have vanishing overlap of their absolute values as their relative translation diverges. This follows from \(L^2\) approximation by compactly supported position wave functions and Cauchy–Schwarz. Thus the limit, viewed on \([0,\infty)\), is the mixture of the positive-shear radius law and the point mass at zero with weights equal to the two conserved shear probabilities.

## Relational trace and proper-time distance

The positive expanding trace in the material-area chart is \(R=-T-p\). On the volume clock it has the exact momentum operator
\[
 R_Q=H_Q-p>0,\qquad R_{-\infty}=E-p\ge0 .
\]
The difference satisfies \(\|R_Q-R_{-\infty}\|\le\sqrt D e^{Q/2}\) as bounded multiplication. The measured law tends to that of \(E-p\) under the conserved momentum distribution. It has no atom at zero in the nonzero fixed-charge or real-scalar sectors, while the scalar-free positive-shear sector has limiting trace zero. The radius collapse in (5) occurs at the same time as this strictly positive limiting trace law in the charged sectors.

The proper-time lapse for volume time is \(d\tau/dQ=3M^2V/(2H_Q)\), from \(T=-M^2\dot V\) and the definition of \(Q\). This function of the commuting momenta defines a bounded positive relational proper-time distance from the past endpoint at any finite \(Q_0\):
\[
 \Delta\tau_{Q_0}(p,J)
       =\frac{3M^2V_*}{2}\int_{-\infty}^{Q_0}
             \frac{e^{3s/2}}{\sqrt{E^2+D e^s}}\,ds
       \le \frac{3M^2V_*}{2\sqrt D}e^{Q_0}.
 \tag{6}
\]
The bound holds uniformly in the conserved momenta, including the zero value of \(E\). The same momentum multiplication realizes (6) as a bounded self-adjoint positive observable and hence finite on every normalized state. These are exact statements in the homogeneous volume-clock ordering. A map intertwining the area-clock reciprocal quantization and this volume-clock quantum representation, or a comparison of their quantum curvature observables, remains an open requirement.

## Replay

The companion checks the pinned material-area, volume-clock and charged-geometry sources, the exact square-root reduction, phase identity, semiclassical velocities and momentum trace/proper-time bounds, and finite translation diagnostics for the spectral measurement limits.

~~~sh
python3 -B ch39-radiation-charged-volume-clock.py
~~~
