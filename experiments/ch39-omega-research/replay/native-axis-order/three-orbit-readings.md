# Three overlap readings of a four-dimensional rotation

Let $F(x)=Lx\bar R$ be a fixed gate with unit real quaternions $L,R$, or equivalently any $F\in SO(4)$. Observe one unit vector $x$ through the signed readings $h_n=\langle x,F^nx\rangle$. No orthogonality assumption on the starting orbit is needed. Set

$$
D=1+h_2-2h_1^2,\qquad W=h_3+h_1-2h_1h_2.
$$

If $D>0$, three readings determine both coefficients $T,U$ of the reciprocal characteristic polynomial $z^4-Tz^3+Uz^2-Tz+1$, hence every later signed reading:

$$
T=W/D,\qquad U=2(Th_1-h_2),\qquad
h_{n+4}=T(h_{n+3}+h_{n+1})-Uh_{n+2}-h_n.
$$

Indeed, the eigenvalues of a real orientation-preserving orthogonal matrix in dimension four form two conjugate pairs, including real endpoints with their multiplicities. Cayley–Hamilton gives the displayed recurrence for all integer indices. Orthogonality yields $h_{-n}=h_n$. Substituting $n=-2$ and $n=-1$ gives $U=2(Th_1-h_2)$ and $TD=W$ without dividing. In the bilateral model $T=4\operatorname{Re}L\operatorname{Re}R$, as one sees by summing the diagonal coefficients on $1,i,j,k$.

Geometrically, write $S=(F+F^{-1})/2$. Then $D=2\|Sx-h_1x\|^2$. Thus $D=0$ exactly when $F^2x-2h_1Fx+x=0$. In this case every future reading satisfies $h_{n+2}=2h_1 h_{n+1}-h_n$ and equals the Chebyshev polynomial $T_n(h_1)$. The orbit spans at most a plane. For any $h_1\in[-1,1]$ let $x$ lie in a plane rotating by $\arccos h_1$. The orthogonal plane may rotate by any angle without changing a single reading. When $h_1=\pm1$ the observed cyclic span is a line. This describes identifiability of two characteristic coefficients from a **marked vector**. Determining the coefficients fixes the spectrum and the unoriented rotation conjugacy class. The marked orbit or the orientation of an invariant plane can carry information beyond this spectrum.

The first two readings alone do not in general suffice when $D>0$. With $h_1=h_2=0$ all $h_3\in[-1,1]$ occur across real gates and starting vectors, and $T=h_3$. In that family the two possible signs of an oriented four-volume can still distinguish systems with identical signed readings at all lags. [Orthogonal initial triples](arbitrary-starting-ray-counts.md)

## A uniform error obstruction

If two orthogonal rotation planes have cosines $a,b$, and $x$ has squared mass $w$ in the second plane, then

$$
h_n=(1-w)T_n(a)+wT_n(b),\qquad D=2w(1-w)(a-b)^2.
$$

Keep the first angle at $\pi/2$. In the second plane compare angles $0$ and $\pi/3$, using the same $0<w<1$. Their traces are respectively 2 and 1, and both have positive $D$. Yet at **every** lag the readings differ by at most $2w$. The midpoint answers are compatible with both entire histories at absolute error $w$, even for adaptively chosen observation times. Arbitrarily small uniform error can therefore conceal an order-one difference in the trace near $D=0$. When $D$ is positive and the three readings are exact the recovery formula above still applies. This is an observation-specific instability in the proposed linear readout.

## Strict integer identities

Set $Gx=lx\bar r$ for arbitrary integer quaternions $l,r,x$. Write $K=(l\cdot l)(r\cdot r)$, $H=x\cdot x$, $P=x\cdot Gx$, $Q=x\cdot G^2x$, $W_3=x\cdot G^3x$, $t=4\operatorname{Re}l\operatorname{Re}r$ and $\Delta=KH^2+HQ-2P^2$. Strict OmegaMath proves both identities without dividing:

$$
HW_3=t\Delta+P(2Q-KH),\qquad
\|H(G^2x+Kx)-2P Gx\|^2=2KH\Delta .
$$

For nonzero $l,r,x$, normalization gives $D=\Delta/(KH^2)$ and $T=t/\sqrt K$. The [integer proof](OmegaThreeReadings.lean) reuses the arbitrary integer second- and third-overlap identities. At [trureturing revision 3c2b408982](https://github.com/the-omega-institute/trureturing/tree/3c2b40898227cb21e1bb59aaa3060dec83c488d8) the [Lean 4.35.0 strict replay](ReplayThreeReadings.lean) checks both roots with 230 transitive declarations and zero axioms. The real reconstruction, rank alternative and uniform-error obstruction follow from the arguments above. The [exact Python comparison](three-orbit-readings.py) checks 4,096 integer triples and 405 rational two-plane models, including their singular cases.

Use the [third-overlap build instructions](arbitrary-starting-ray-counts.md) to compile its exact dependencies into the same output directory. Then run

~~~sh
LEAN_PATH="$result_dir:$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaThreeReadings.olean" "$PROOF_DIR/OmegaThreeReadings.lean"
LEAN_PATH="$hosted_lib" lean --run "$PROOF_DIR/ReplayThreeReadings.lean" "$result_dir:$strict_lib"
~~~
