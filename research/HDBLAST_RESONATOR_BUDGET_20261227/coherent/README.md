# A coherent bypass for the total power

[Study](../README.md) · [Lower bounds](../resonator.md#how-much-direct-transmission-would-change-the-test) · [Verification](control.py)

Can interference do useful work in this calculation? In an energy-normalized **coherent envelope** test, a small direct wave suffices to track the two scalar output powers through a changing launch. The direct wave alone carries less than 4.008% of output. The precondition for the larger 13.8% lower bound fails because the two contributions to the output are phase aligned.

This construction grants a coherent input and a time-dependent lossless rotation acting on energy amplitudes. It does not generate the beam's angular pattern, derive a thermal source of coherent inputs, or realize a frequency-preserving quantum switch. The comparison isolates power and storage. The angular stress of a physical implementation still has to be calculated.

## Envelope construction

Let $J$ denote the [smoothed prescription](../../HDBLAST_POSITIVE_TRACKING_20261227/smooth/smooth.md) with width $10^{-5}$. For either energy lifetime $T=.00016,.00032$, write $y=\sqrt{J/2}$, $u=1/\sqrt5$, $b=2u$ and $h$ for a real state amplitude. Use
$$
 T h'=-h/2+u x,\qquad x=\frac{y+2Ty'}{2u},\qquad B_T=T h^2.
$$
This choice gives $h=y$ from empty. The smoothed launch has $y=O(s^{5/2})$, so both input and state start continuously. Before the rotation the returning and outward fields are $(x-uh,-bh)$. The identity
$$
 x^2-(x-uh)^2-b^2h^2=(T h^2)'
$$
holds for every real drive. Write $m=1+TJ'/J$, $A=m/(2u)-u$, $r=\sqrt{A^2+b^2-1}$. The input is $x=my/(2u)$. Rotate the two outgoing amplitudes by
$$
 \begin{pmatrix}c&d\\-d&c\end{pmatrix},\qquad
 c=\frac{Ar+b}{1+r^2},\qquad d=\frac{A-br}{1+r^2}=\frac{1-b^2}{A+br}.
$$
Use the limiting identity rotation at launch. Since $A^2+b^2=1+r^2$, this matrix is orthogonal. It maps $(A,-b)y$ to $(r,-1)y$. Thus the final outward power is $J/2$ and return power is $r^2J/2$. The total inventory is $1.5\tau J$, as in the earlier ideal prescription. The control uses the prescribed instantaneous power and derivative. The energy equation assigns zero drive work to the ideal rotation.

## Power and interference

The earlier logarithmic lower bound $J'\ge-2.56J$ survives positive averaging. Thus $m>.99918$ and $A^2>1/5$, so $r$ is real. At the output the direct field alone is $-dx$. Its power divided by $y^2$ is
$$
 \frac{.05}{(A/m+b r/m)^2}<.04008.
$$
Both $A/m$ and $r/m=\sqrt{(A/m)^2-1/(5m^2)}$ increase with $m$. The script substitutes the lower endpoint and rounds square roots down. At constant power, direct and resonant amplitudes are $-0.2y$ and $-0.8y$. They supply 4% and 64% in isolation, plus a 32% interference term. The direct share therefore need not reach the threshold derived for adding powers. Randomizing the relative phase would remove that term.

On the early test interval, $J'/J<.70$ gives combined incident power $X/J\le1.25(1+.70T_{\max})^2<1.251$ for $T_{\max}=.00032$. This falls below the generous 1.264 ceiling. There is no lower guarantee that such a coherent input is available. At startup the input to output ratio diverges. To bound the absolute requirement use the earlier unsmoothed current $j=w j_0$ and $j_0'=j Z$. Weighted Cauchy–Schwarz gives
$$
 \frac{(J+TJ')^2}{J}\le\left\langle\frac{(j+Tj')^2}{j}\right\rangle
 \le \left[(1+.70T)^2+(10\pi T)^2\right]\langle j_0\rangle .
$$
Use $w'/\sqrt w\le10\pi\sqrt{1-w}$, $Z<.70$ and the launch limit, defining zero terms before launch. Thus $X<1.251\langle j_0\rangle$ at positive ages. This compares aggregate power scales only.

## Separate numerical test

Run **python3 -IB control.py**. The script checks the bounds above and separately integrates the state equation by fourth-order Runge–Kutta with a synthetic envelope $y=\sin^3(\pi s/2)e^{-s/5}$ on $[0,1]$ and lifetimes .01 and .02. The larger lifetimes resolve the transient on modest grids. Each step tests the two rotated fields, the state, orthogonality and energy conservation. This is a test of the envelope equations. At the wave level rapid switching can cause sidebands and drive work, as the [switch analysis](../switch/switch.md) explains.
