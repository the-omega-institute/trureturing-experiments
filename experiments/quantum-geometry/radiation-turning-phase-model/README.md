# A turning-point comparison model with every critical extension as a strong-resolvent limit

The first radiation quartic threshold excludes full norm-resolvent transport. The following second-order comparison model gives an exact turning-point mechanism for dependence of the strong-resolvent limit on a boundary phase. It retains the critical positive quadratic energy and the vanishing negative quartic confinement of the slow direction. The actual fourth-order equation also has fast directions whose coupling remains to be controlled. [First quartic threshold](https://github.com/the-omega-institute/trureturing-experiments/pull/2435)

## Critical operator and its boundary phases

Fix \(\alpha>0\) and use the Hilbert space \(L^2([1,\infty),dq)\). The real differential expression is

\[
 H_\epsilon u=(q^2u')'+(\alpha q^2-\epsilon q^4)u,\qquad \epsilon\ge0.
\]

Use the left Dirichlet condition \(u(1)=0\). At \(\epsilon>0\), the substitution \(q=e^t\), \(u(q)=q^{-1/2}y(t)\) is unitary and transforms \(-H_\epsilon\) into

\[
 -\partial_t^2+\tfrac14-\alpha e^{2t}+\epsilon e^{4t}.
\]

The potential is bounded below and tends to positive infinity, so the right endpoint is limit point and the Dirichlet realization is uniquely self-adjoint. At zero spectral parameter use \(v=qu\). The differential equation becomes

\[
 H_\epsilon u=q\big(v''+(\alpha-\epsilon q^2)v\big)=0.
\]

For \(\epsilon=0\), the two independent real zero solutions are \(u_c(q)=\cos(\sqrt\alpha q)/q\) and \(u_s(q)=\sin(\sqrt\alpha q)/q\). Both are square integrable. At nonreal \(z\), the equation for \(v\) is \(v''+(\alpha-z/q^2)v=0\); variation of constants relative to the constant-coefficient oscillator and Gronwall's inequality bound \(v,v'\) on the positive half-line because \(q^{-2}\) is integrable. Thus the critical endpoint is limit circle.

The right Green boundary form is the Wronskian of the multiplied functions:

\[
 q^2(\bar u_1u_2'-\bar u_1' u_2)=\bar v_1v_2'-\bar v_1'v_2 .
\]

For the two real zero solutions it equals \(\sqrt\alpha\). The Dirichlet-relative minimal operator is the graph closure of smooth compactly supported functions on the closed half-line with left value zero, allowing arbitrary left derivative. Its self-adjoint extensions are indexed by real projective phase \(\phi\) modulo \(\pi\), using the right reference

\[
 u_\phi=\frac{\cos\phi\cos(\sqrt\alpha q)+\sin\phi\sin(\sqrt\alpha q)}q .
\]

Let \(\chi\) vanish near 1 and equal one sufficiently far right. The relative minimal domain plus the span of \(\chi u_\phi\) gives the extension domain, so compactly supported relative-core functions and this reference form a graph core. Nonproportional phases give different extensions by their nonzero Green pairing.

## Two exact Hermite subsequences and uniform tail tightness

For every \(\epsilon>0\), choose a real decaying zero solution \(v_\epsilon\) and normalize its Cauchy data at the auxiliary point zero by

\[
 v_\epsilon'(0)^2+\alpha v_\epsilon(0)^2=\alpha .
\]

This auxiliary normalization is used for tail references before cutting them off at the actual left endpoint. Set \(Q_\epsilon=\sqrt{\alpha/\epsilon}\) and

\[
 E(q)=v_\epsilon'(q)^2+(\alpha-\epsilon q^2)v_\epsilon(q)^2 .
\]

The decaying solution has \(E(\infty)=0\), and direct differentiation gives \(E'=-2\epsilon qv_\epsilon^2\). Hence \(E(q)\le\alpha\), and \(|v_\epsilon(q)|^2\le4/3\) for \(0\le q\le Q_\epsilon/2\). The full energy identity gives the weighted integral

\[
 \int_0^\infty q v_\epsilon(q)^2dq=\frac{\alpha}{2\epsilon}=\frac{Q_\epsilon^2}{2}.
\]

Consequently for \(A\ge1\) and \(Q_\epsilon/2>A\),

\[
 \int_A^\infty\frac{v_\epsilon(q)^2}{q^2}dq\le\frac4{3A}+\frac4{Q_\epsilon}.
\]

This bound proves uniform tail tightness as \(\epsilon\downarrow0\). Whenever normalized initial data converge to \((\cos\phi,\sqrt\alpha\sin\phi)\), ordinary compact-interval ODE convergence gives the corresponding limiting sinusoid with its derivative. The tail bound yields strong convergence \(u_\epsilon=v_\epsilon/q\to u_\phi\) in the physical Hilbert space.

In particular, choose \(\epsilon_n=(\alpha/(2n+1))^2\) and \(\beta_n=\epsilon_n^{1/4}\). The decaying zero solution is proportional to

\[
 H_n(\beta_n q)e^{-\beta_n^2q^2/2},
\]

where \(H_n\) is the physicists' Hermite polynomial. The even subsequence is normalized by \(v_n(0)=1\) and the odd subsequence by \(v_n'(0)=\sqrt\alpha\). These select \(u_c\) and \(u_s\) respectively.

## Graph convergence and all phases

Along any initial-phase convergent sequence, \(\chi u_\epsilon\to\chi u_\phi\) strongly and

\[
 H_\epsilon(\chi u_\epsilon)=[H_\epsilon,\chi]u_\epsilon
 \longrightarrow [H_0,\chi]u_\phi=H_0(\chi u_\phi)
\]

strongly, since the commutator is supported on a fixed compact interval and local Cauchy convergence holds. The cutoffs are in the respective self-adjoint domains. The operators also converge on each compactly supported Dirichlet-relative core function. Linearity gives graph approximants for every vector of the limiting extension core. To see why this implies strong-resolvent convergence, apply \((H_\epsilon-i)^{-1}\) to \((H_0-i)f\) for a core vector \(f\), using its graph approximant \(f_\epsilon\). The error tends to zero by the norm bound of the resolvent and the two graph convergences. These test vectors are dense, and all resolvents are uniformly bounded. Thus the even and odd sequences have different strong-resolvent limits.

For the remaining phases, use the decaying parabolic cylinder function \(v(q)=D_\nu(\sqrt2\beta q)\), with \(\beta=\epsilon^{1/4}\) and \(\nu=\alpha/(2\sqrt\epsilon)-1/2\). Its decay and zero values follow from the differential equation and standard parabolic-cylinder identities. The reflection identity for the gamma function gives

\[
 \frac{v'(0)}{v(0)}
 =2\beta\frac{\Gamma(1+\nu/2)}{\Gamma((1+\nu)/2)}
       \tan(\pi\nu/2)
\]

when \(v(0)\ne0\). Here the derivative is in \(q\). The gamma ratio is asymptotic to \(\sqrt{\nu/2}\) as \(\nu\to\infty\). Therefore, for any finite real slope parameter \(\tan\phi\), choose \(\nu=2m+2\phi/\pi\) and \(\epsilon=(\alpha/(2\nu+1))^2\), with \(m\) sufficiently large. The normalized projective data approach the desired phase. The slope-infinite phase is the odd Hermite sequence. This proves that every separated critical self-adjoint extension is a strong-resolvent subsequential limit. Conversely any sequence with a strong-resolvent limit has a further subsequence of normalized initial phases converging by compactness, so its limit is one of these extensions. [Parabolic-cylinder zero values](https://dlmf.nist.gov/12.2.ii) · [Hermite relation](https://dlmf.nist.gov/12.7.E2) · [Decaying asymptotic](https://dlmf.nist.gov/12.9.E1) · [Gamma ratio](https://dlmf.nist.gov/5.11.iii)

## Replay

Run the standard-library experiment:

```sh
python3 ch39-radiation-turning-phase-model.py
```

It checks the tuned Hermite differential equation exactly in polynomial coefficients, verifies exact weighted energy integrals at \(\alpha=1\) and compares normalized even and odd Cauchy solutions on compact intervals by numerical integration. The all-phase argument follows from the written proof and the stated special-function identities.
