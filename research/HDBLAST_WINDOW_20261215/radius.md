# A longer interval at flat resonance

[Model and two counts](window.md) · [Rational check](radius.py)

For the flat models of [window.md](window.md) at $f=1/4$, every allowed box and its infinite-volume limit satisfy

$$
 Y_{m,B}(t)>t^2+0.069t^4,\qquad
 Y_{m,F}(t)<t^2-0.736t^4,\qquad 0<|t|\le 0.036.
$$

Two refinements to the high-order count lengthen the time guarantee. We integrate the absolute value of the trapezoid kernel exactly on the line, and track which fermion is hit at each step. The proof uses flat resonance throughout.

## Kernel integral

Write $P_R$ as the convolution of centered intervals of widths $3R$ and $R$, divided by $R$. In the rescaled spatial coordinate $u=\pi R x$ its inverse Fourier transform times $dx$ is $\sin(3u)\sin u\,du/(\pi u^2)$. The absolute integral is

$$
 \frac1\pi\int_0^\pi |1+2\cos(2u)|\,du
 =\frac13+\frac{2\sqrt3}{\pi}.
$$

Indeed, fold the line into intervals of length $\pi$, using the partial fraction identity $\sum_{j\in\mathbb Z}(u+j\pi)^{-2}=\csc^2 u$ and $\sin(3u)/\sin u=1+2\cos(2u)$. The negative part lies between $\pi/3$ and $2\pi/3$. Periodization only decreases the integral bound. Cubing the line integral gives a bound below 3, so use $J_a=J_{\rm wide}=3$ and retain $J_{\rm narrow}=64$.

## Keeping the two fermions separate

Use the boson pairing and normalized fermion fields from count B in [window.md](window.md). Extract $C^s=(B_aB_c J_b)^s$ at $2s$ vertices. A subsequent opening hits a donor field at cost $\alpha=J_a/B_a$ or a daughter fermion at cost $\chi=J_c/B_c$. Mark the two field counts by $X,Y$ and the number of unmatched openings by $Z$. The first vertex contributes $2XYZ$. Hitting either fermion replaces it by the other and opens a pair. Closing a pair adds both fields. Thus each further step acts by

$$
 D=\alpha YZ\partial_X+\chi XZ\partial_Y+XY\partial_Z .
$$

At the end evaluate at $(1,1,0)$ to keep only fully paired words. Since $D(X^2/\alpha)=2XYZ$, the exponential generating series of the weighted counts at positive orders is $(X(z)^2-1)/\alpha$ along the flow

$$
 X'=\alpha YZ,\qquad Y'=\chi XZ,\qquad Z'=XY,\qquad
 (X,Y,Z)(0)=(1,1,0).
$$

The identities $X^2=1+\alpha Z^2$ and $Y^2=1+\chi Z^2$ give the same series $W=Z^2$ with

$$
 W''=2+4(\alpha+\chi)W+6\alpha\chi W^2,\qquad W(0)=W'(0)=0.
$$

The coefficient recursion is nonnegative. Setting $\bar J=(\alpha+\chi)/2$ and increasing $\alpha\chi$ to $\bar J^2$ gives the coefficientwise majorant $\tan^2(\sqrt{\bar J}\,z)/\bar J$, as verified by substitution. Including time ordering and the initial donor normalization,

$$
 |Y^{[2s]}|\le \frac{1}{f\bar J}\,[z^{2s}]\sec^2 z\,(C\bar J)^s |t|^{2s}
 \qquad(s\ge1).
$$

This replaces the maximum of the two opening costs by their arithmetic mean. It gives uniform convergence on compact subintervals of $|t|<\pi/(2\sqrt{C\bar J})$. Fixed coefficients have the same momentum-sum limits as before.

## Error at the stated endpoint

At $T=9/250$, $C\bar J$ is $2835/2$ in B and $657/2$ in F. Hence $\rho=C\bar J(T/(3/2))^2\le0.81648$ and $1/(f\bar J)<7$. The entire nonnegative series at $z=3/2$ sums to $\sec^2(3/2)<225$ by the degree-six cosine lower bound. For all $s\ge161$ extract the common factor $\rho^{161}$ and sum the remaining terms once.

| Vertices | Upper bound for the absolute remainder divided by $\lvert t\rvert^4$ |
|---|---|
| 6 through 320, connected count A | $\sum_{s=3}^{160} L_s T^{2s-4}<1.11999$ |
| 322 onward, weighted count | $7\cdot225\,\rho^{161}/T^4<0.000007$ |

Both bounds increase with the endpoint. The sum is below $1.12$. Subtract this from the absolute quartic lower bounds $3083123/2592000$ and $4811123/2592000$ to obtain the stated margins. The [script](radius.py) checks the rational inequalities and compares the first twelve paired orders of the path count with the differential recursion.

## Using the signed sixth coefficient to reach 0.04

The [signed calculation](diagrams.md) bounds the absolute sixth coefficient by 13 for every allowed box, including the limit. This replaces the generic $L_3=829.6$. Both the time and the precision improve. For the same flat models and $0<|t|\le 0.04$,

$$
 |Y_m-t^2-c_4t^4|<0.09 t^4,\qquad
 Y_{m,B}>t^2+1.09t^4,\qquad Y_{m,F}<t^2-1.76t^4.
$$

Use $T=1/25$, $z=25/16$ and $\rho=(2835/2)(T/z)^2=0.9289728$. The degree-ten cosine lower bound gives $\cos z>1/125$. Apply the same positive-series argument with the new radius $z$.

| Vertices | Bound divided by $\lvert t\rvert^4$ |
|---|---:|
| 6 | $13 T^2=0.0208$ |
| 8 through 960 | $\sum_{s=4}^{480}L_s T^{2s-4}<0.06904$ |
| 962 onward | $7\cdot125^2\rho^{481}/T^4<0.000020$ |

For a direct check on the sixth-order reversal, all the absolute estimates for orders eight onward are sums of powers at least eight. Thus at $0<|t|\le1/400$ the error **after** the sixth term divided by $|t|^6$ is below $0.06906\,t^2/T^4<1/5$. This is smaller than every absolute sixth coefficient in [diagrams.md](diagrams.md). The sign relative to the quartic approximation really does change with the box in B, even though its sign relative to the quadratic approximation stays the same. These improvements rely on flat energies.
