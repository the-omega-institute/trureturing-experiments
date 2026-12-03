# A negative diagonal connection Hessian at the rank-five filtered reference

The stationary index-three reference of weighted energy 1290 is a saddle for the original classical flavor action, even at fixed \(G_0\), on the same split bundle and with its original RH harmonic twists. A smooth, co-closed Cartan variation on the two equal-flux lines has
\[
-16256.030850\le E_B''(0)\le -16256.030849.
\]
The Hessian divided by its squared Haar \(L^2\) norm in turn-valued connection coordinates lies in \([-10837.353900,-10837.353899]\). The evidence is a written analytic derivation with a rational interval certificate. [Original budget](https://github.com/the-omega-institute/trureturing-experiments/blob/c4dab193e17c1f805f6bed0ed119bd16a869eab7/experiments/ch39-omega-research/replay/ch39-filtered-action-chiral-budget.md) · [Stationarity and twists](https://github.com/the-omega-institute/trureturing-experiments/blob/72915bf0ecf7429f6e0a08ac22f38b0f62cb8ee4/experiments/ch39-omega-research/replay/ch39-equal-action-opposite-indices.md) · [Classification](https://github.com/the-omega-institute/trureturing-experiments/blob/3031713a39abe5a65b3db9e99c06239f220a3e63/experiments/ch39-omega-research/replay/ch39-stationary-filtered-split-minima.md).

## Action and physical contraction

Take \(X=\mathbb R^4/\mathbb Z^4\), \(G_0=I-J/5\), \(G_0^{-1}=I+J\), positive orientation \(dx^{1234}\) and unit Haar measure \(dx\). Let \(d_1,\ldots,d_4\) be the coordinate vectors and \(d_5=-\sum_{i=1}^4d_i\). Put \(L=13\) and \(N=L^2=169\). On a parallel split connection \(\nabla_\ell=d-2\pi i\mathcal A_\ell\) let \(f_\ell=d\mathcal A_\ell\) be its real turn curvature. For any real two-form \(h\), write
\[
Q(h)=|h|_{G_0}^2=\sum_{i<j}h(d_i,d_j)^2 .
\]
The last equality follows since the matrix \(D\) of five step columns satisfies \(DD^{\mathsf T}=G_0^{-1}\). The induced inverse metric on two-forms consists of its second minors, with the usual single sum over pairs in an orthonormal coframe.

For a translated plaquette at \(x\) with sides \(d_i/L,d_j/L\), let \(\theta_{\ell,ij}\) denote its line holonomy angle in radians. Define
\[
p(\theta)=\left|\frac1N\sum_{r=0}^{N-1}e^{ir\theta}\right|^2,\qquad
C_\ell(x)=\sum_{i<j}p(\theta_{\ell,ij}(x)).
\]
Then the original \(B=17I+C^2\) gives on the split connection
\[
 E_B[A]=\int_X\sum_{\ell=1}^5 (17+C_\ell(x)^2) Q(f_\ell(x))\,dx .
\]
The original Euclidean flavor action uses curvature in radians and physical volume, so \(S_F=(2\pi)^2 E_B/\sqrt5\). This is a positive constant scaling at fixed metric.

The reference is \(f=(u,v,w,u,-u)\), with \(u=dx^{12}\), \(v=dx^{13}-dx^{14}+dx^{23}-dx^{24}+3dx^{34}\), \(w=-u-v\). For any \(\ell\), let \(m_{\ell,ij}=f_\ell(d_i,d_j)\), let \(z_\ell\) count the faces with \(m_{\ell,ij}=0\bmod N\), and set \(b_\ell=17+z_\ell^2\). The unit-root evaluations give \(C_\ell=z_\ell\) and the following exact contractions.

| quantity | line 1 | line 2 | line 3 | line 4 | line 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(z_\ell\) | 7 | 3 | 0 | 7 | 7 |
| \(b_\ell\) | 66 | 26 | 17 | 66 | 66 |
| \(Q(f_\ell)\) | 3 | 15 | 18 | 3 | 3 |
| \(b_\ell Q(f_\ell)\) | 198 | 390 | 306 | 198 | 198 |

Their total is 1290. The Chern-Weil index is \(+3\), and the original connection and fixed-path metric first variations vanish by the pinned stationarity result. Keep the original flat terms \(\eta_u=xe^3+ye^4,\ \eta_v=x(e^1-3e^3)+ye^3,\ \eta_w=-\eta_u-\eta_v\), with additional terms \(\eta_u+\kappa,-\eta_u-\kappa\), \(\kappa=e^3/6+e^4/3\). Here \(x,y\) in \(\eta\) are RH double-clock coordinates. The argument works for every common real lift of the RH coordinates because all plaquettes are contractible and the perturbations below have zero harmonic projection. [Original RH flat twists](https://github.com/the-omega-institute/trureturing-experiments/blob/d94ab855c99fab8971faa754b5e2d63636e21bea/experiments/ch39-omega-research/replay/ch39-real-zero-clock-flat-twists-three-chiral-modes.md).

## Exact diagonal Hessian

For global smooth real one-forms \(a_\ell\) with \(\sum_\ell a_\ell=0\), vary \(\mathcal A_\ell(t)=\mathcal A_\ell+t a_\ell\). This preserves the determinant-one connection on the original bundle with the same transition functions. The curvature is \(f_\ell+t da_\ell\), hence its cohomology class and the integral index are fixed. Abelian Stokes gives the exact angle increment
\[
\theta_{\ell,ij}(t,x)=2\pi m_{\ell,ij}/N+t\alpha_{\ell,ij}(x),\qquad
\alpha_{\ell,ij}(x)=2\pi\int_0^{1/L}\int_0^{1/L}
da_\ell(x+s d_i+r d_j)(d_i,d_j)\,ds\,dr .
\]
The factor of \(2\pi\) multiplies the turn-valued flux integral over the full translated square.

All root angles are stationary points of \(p\). At the unit peak its angular second derivative follows by twice differentiating the Laurent sum,
\[
p''(0)=-\frac1{N^2}\sum_{a,b=0}^{N-1}(a-b)^2=-\frac{N^2-1}{6}=-4760.
\]
At every nonunit root \(m\bmod N\ne0\), use \(p(\theta)=[\sin(N\theta/2)/(N\sin(\theta/2))]^2\). Taylor expansion at \(\theta=2\pi m/N\) gives
\[
 p''(2\pi m/N)=\frac{1}{2\sin^2(\pi m/N)}>0 .
\]
Here \(p''\) denotes the angular derivative in radians. Thus \(C_\ell'=0\), \(B_{\ell\ell}'=0\) identically at the reference, and \(B_{\ell\ell}''=2z_\ell\sum_{i<j}p''(2\pi m_{\ell,ij}/N)\alpha_{\ell,ij}^2\). The first variation integrates to zero since constant \(f_\ell\) is harmonic. Differentiation under the integral is valid on the compact torus. The exact diagonal quadratic Hessian is
\[
E_B''(0)=2\sum_\ell b_\ell\int_X Q(da_\ell)\,dx
+2\sum_\ell z_\ell Q(f_\ell)\sum_{i<j}p''(2\pi m_{\ell,ij}/N)
     \int_X\alpha_{\ell,ij}^2\,dx .
\tag{1}
\]
The mixed curvature/weight first derivative vanishes. In particular the \(z_\ell=0\) line receives only the positive curvature contribution at second order.

Consider a nonzero integer covector \(k\) and constant real covectors \(v_\ell\) with \(\sum_\ell v_\ell=0\). Put \(a_\ell=v_\ell\sin(2\pi k\cdot x)\), \(h_\ell=k\wedge v_\ell\), \(K_i=k(d_i)\), \(s_i=\operatorname{sinc}(\pi K_i/L)\), with \(\operatorname{sinc}(0)=1\). Writing \(\tau=2\pi\), one has \(da_\ell=\tau h_\ell\cos(\tau k\cdot x)\). Integration over the square gives
\[
\alpha_{\ell,ij}=\frac{\tau^2}{N}h_\ell(d_i,d_j)s_i s_j
 \cos\left(\tau k\cdot x+\pi(K_i+K_j)/L\right).
\]
Both squared cosines have Haar average \(1/2\). Substitution into (1) gives the full diagonal sine-mode Hessian
\[
H(k,\{v_\ell\})=\tau^2\sum_\ell\left[
 b_\ell Q(h_\ell)+\frac{z_\ell Q(f_\ell)\tau^2}{N^2}
 \sum_{i<j}p''(2\pi m_{\ell,ij}/N)
 h_\ell(d_i,d_j)^2 s_i^2 s_j^2\right].
\tag{2}
\]
The corresponding cosine modes have the same Hessian. Different frequencies up to sign and their sine/cosine components are orthogonal in (1) because the loop integral is a translation-invariant convolution and the coefficient at the reference is constant. Within a given face the common phase shift preserves sine/cosine orthogonality.

## Strict negative Rayleigh witness

Use \(k=e^3\), \(v=e^4-\tfrac12e^3\), \(v_1=v,\ v_4=-v\), and \(v_2=v_3=v_5=0\). In \(G_0^{-1}\), \(\langle k,v\rangle=0\), so the connection variation is co-closed. Its harmonic projection vanishes and its curvature is nonzero. The squared Haar \(L^2\) norm of the two turn-valued forms is \(2\cdot |v|^2/2=3/2\). The determinant cancels pointwise. The two-form \(h=k\wedge v=e^{34}\) is supported in the five-step evaluation on the faces \(34,35,45\), with values \(1,-1,1\). On the reference \(u\) line those three faces have zero curvature, and \(Q(h)=3\). The nontrivial-root faces receive zero fluctuation there. Here \(K=(0,0,1,0,-1)\). Let
\[
 R=\operatorname{sinc}^2(\pi/13).
\]
The squared factors of the three active faces sum to \(2R+R^2\). Formula (2) gives the exact real expression
\[
 H=2\tau^2\left[198-
 \frac{21\cdot4760\,\tau^2}{169^2}(2R+R^2)\right].
\tag{3}
\]
The enclosed inner bracket is \([-205.885036,-205.885035]\) and \(R\in[0.980684,0.980685]\). The rational replay uses Machin's formula \(\pi=16\arctan(1/5)-4\arctan(1/239)\) with alternating-series remainder, followed by alternating sinc series and outward rounding. It gives the Hessian and Rayleigh intervals above. In particular,
\[
E_B[A_t]=1290+\tfrac12 Ht^2+o(t^2)<1290
\]
for all sufficiently small nonzero real \(t\). Multiplication by \(\tau^2/\sqrt5\) gives the strict physical action sign. The same trial works on the opposite-flux pair (1,5) since \(p''\) is even and the two weights and norms match. This proves instability even modulo diagonal gauge directions. For the same polarization and line pair at \(k=13e^3\), every active face has a nonzero step frequency divisible by 13. Its sinc factor is zero, and (2) gives a strictly positive second derivative \(2\tau^2\cdot66\cdot3\cdot13^2\). The reference is thus a saddle.

The bounded search over \(|k_i|\le1\), modulo \(k\mapsto-k\), projects each coordinate polarization orthogonally to \(k\) in \(G_0^{-1}\), drops zero projections, and tests each of the three equal/opposite \(u\)-flux pairs. It certifies 270 negative and 198 positive trial values, with zero interval ambiguity. These are trial counts, with possible equivalent polarizations. The analytic witness (3) suffices without characterizing the full Hessian spectrum or Morse index.

## Marked orbit and graph observations

The classified \(+3\) minima are the 20 marked curvature multisets obtained by even permutations of the five steps, with arbitrary line relabeling and the allowed constant flat twists. Each step permutation is an integral torus isometry since \(DD^{\mathsf T}=G_0^{-1}\) and it descends from a permutation on the five-step quotient lattice. Pullback by this isometry permutes the plaquettes, with possible orientation reversal. The function \(p\) is even, and (2) depends on squared face amplitudes, even root response and squared sinc factors. Pullback therefore sends the negative trial to a negative trial of identical Hessian and \(L^2\) norm. All constant flat twists give the same calculation. The conclusion also holds for the 20 opposite-index multisets obtained by odd permutations. The replay maps all 120 permutations to the already published frame lists, checking the norm, exact Hessian interval invariance and set equality. Each sign has 1200 ordered curvature frames, after accounting for the repeated line.

The harmonic terms and each of the five straight period transports based at the origin are preserved by this trial. For \(d_1,d_2,d_4\) the integrand vanishes, and for \(d_3,d_5\) the sine integrates to zero over a period. For the native \(34\) plaquette based at the origin, the angle increment on line 1 is \(\alpha=(2\pi/13)\sin(2\pi/13)\), and the angle increment on line 4 is its negative. Both background phases there are 1. Its total ordinary trace changes by \(2[\cos(t\alpha)-1]\) for small nonzero \(t\). Exact equality of the complete original graph matrices, or even this plaquette trace, would exclude this particular trial. The decreasing path here stays within one topological sector, with graph discrepancy tending to zero as \(t\to0\). Compare the different-topology equal-action stationary connections. [Graph comparison](ch39-equal-action-opposite-indices.md).

## Scope for the four questions

The conditional harmonic minimum with fixed index and zero internal metric stress at 1290 cannot select a field-local minimum of the fixed-metric original classical flavor action. In the second question this obstructs selecting the stationary index-three reference as a vacuum solely by that action on unrestricted smooth connections. The index survives along the trial, while the continuous kernel multiplicities and matching of the discrete chiral operator require their own analysis. For the fourth question the saddle lies in the fixed-metric connection block of the classical Hessian. The variations are unrestricted by zero internal stress away from the reference. Derivation of the gravity propagator, gravitational coupling and cosmological constant remains open. The first question's unification threshold and Higgs scale, and third question's flavor and baryon observables, remain independent. Additional terms in a proposed unified action can contribute other Hessian blocks and require calculation of the complete action.

## Replay

Use Python 3 with the six pinned input files listed in the certificate, all in the replay directory of the public archive. The code checks their byte digests, reconciles the source reference and physical contractions, uses rational arithmetic for the response enclosure and mode search, and verifies the transfer to the classified orbit lists.

~~~sh
python3 -B ch39-filtered-diagonal-hessian.py | diff -u ch39-filtered-diagonal-hessian.json -
~~~

[Replay script](ch39-filtered-diagonal-hessian.py) · [Interval certificate](ch39-filtered-diagonal-hessian.json) · [Download package](../ch39-omega-math-replay.zip).
