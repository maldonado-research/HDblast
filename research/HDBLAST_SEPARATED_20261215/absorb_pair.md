# Two slabs with an absorbing chain

[Run the check](absorb_pair.py) · [Single slab matching](../HDBLAST_OUTGOING_20261215/absorb.py) · [Absorber profiles](../HDBLAST_PARTITION_20261215/cross.py)

At $E=K=5$ an incident wave in the chain ground state approaches two unconverted donors from the left. Each slab has length $L=9.7$ and flips one donor. The gap has length $d$. Both slabs and the gap share one chain. This check solves the finite chain by matrix matching in $x$ and measures absorption directly. It needs no spatial pole calculation.

| $d$ | 240 smooth | 288 quartic | 352 smooth |
|---:|---:|---:|---:|
| 0 | $2.1071713\times10^{-6}$ | $2.1071744\times10^{-6}$ | $2.1071638\times10^{-6}$ |
| 0.25 | $7.1787166\times10^{-7}$ | $7.1786852\times10^{-7}$ | $7.1787028\times10^{-7}$ |
| 0.5 | $5.0539169\times10^{-8}$ | $5.0539004\times10^{-8}$ | $5.0539156\times10^{-8}$ |
| 1 | $1.2602472\times10^{-8}$ | $1.2602464\times10^{-8}$ | $1.2602466\times10^{-8}$ |
| 5 | $1.2823384\times10^{-8}$ | $1.2823379\times10^{-8}$ | $1.2823377\times10^{-8}$ |

The entries are integrated sink probabilities. Extra digits show the change with the chain cutoff and absorption profile. The largest spread is about $1.06\times10^{-11}$, at contact. The spread is an empirical convergence check. It does not bound the error of replacing the infinite chain.

## Chain and slab matrices

On $n$ sites take the tridiagonal chain with diagonal $(0,8,\ldots,8)$ and unit neighbor couplings. Subtract its lowest eigenvalue, denote the resulting operator by $h_n$, and let $Q_g$ project off its ground state. For site $j$ put $z=\max(0,j-24)/(n-25)$. Use the two ramps
$$
w_{\rm quartic}=0.32z^4,\qquad
w_{\rm smooth}=2\left[\frac{z(1-e^{-10z})}{20-19z}\right]^2 .
$$
In the free chain eigenbasis use $H=h_n-iQ_g w Q_g$. The projection leaves the incoming and far-field waves undamped. For total occupation $m$ the free matrix is $H_m=H-mI/8$. Order the donor bits locally as (passive, active). At each passive bit $p$ the slab matrix is
$$
B_p=\begin{pmatrix} H_p & R_0 \\ R_0 & H_{p+1}\end{pmatrix},
\qquad R_0=2|0\rangle\langle0|-I,
$$
where $|0\rangle$ denotes the chain endpoint in the same basis.

For any internal matrix $B$ use the outgoing velocity $U(B)=e^{i\pi/4}\sqrt{-i(I-B/E)}$ with principal matrix square root. Put $V=U(H_p)\oplus U(H_{p+1})$, $U=U(B_p)$ and $F=\exp(2i\sqrt{KE}LU)$. Matching values and derivatives at both faces yields
$$
f\pm g=[V+U\pm(V-U)F]^{-1}2V,\qquad
r=f+Fg-I,\qquad t=Ff+g.
$$
For incident columns $a,b$ from left and right the interior waves start at their respective faces with amplitudes $fa+gb$ and $ga+fb$. Stack the two passive blocks to form the full $r,t$.

## Propagation through the gap

Write $D$ for the free propagation over $d$, with blocks $\exp(2i\sqrt{KE}d\,U(H_m))$ in occupation order $(0,1,1,2)$. Let $S$ exchange the two middle donor components and put $G=SD$. The exchange converts local bases between slabs. Every excited chain component crosses the gap with its own matrix propagation, including at $d=0$ where $D=I$.

For unit incident column $e$ let $y$ enter the second slab from the left and $x$ enter the first from the right. Then
$$
y=G(te+rx),\qquad x=Gry,\qquad
(I\mp Gr)(y\pm x)=Gte .
$$
This sums all repeated reflections. The exterior columns in their local bases are $re+tx$ on the left and $ty$ on the right. Only chain ground components carry flux to spatial infinity. Weight each squared ground amplitude by $\sqrt{1+m/(8E)}$ to obtain $\mathcal R$ and $\mathcal T$.

## Two measurements

The incident speed is one. The finite-chain continuity equation gives
$$
1-\mathcal R-\mathcal T
=2\int_{\mathbb R}\|\sqrt w\,Q_g\psi(x)\|^2\,dx .
$$
The right side avoids subtraction near unity. Reconstruct the field by propagating each wave from its own face with matrix exponentials. In the first slab use inputs $(e,x)$ and in the second $(y,0)$. In the gap use $te+rx$ from the left and $Sry$ from the right. The incident exterior wave contributes zero to the projected sink. The program uses Romberg quadrature with 256 subintervals on each slab and each exterior segment of length 10, and 128 in each nonempty gap. This quadrature only measures the sink. The scattering solve uses the exact constant-region propagation formula throughout.

Run `python absorb_pair.py` with NumPy and SciPy. With 96 sites and absorption off, the largest absolute deficit was below $4\times10^{-14}$. With absorption on, the two measurements agreed within $1.7\times10^{-13}$ in these runs. This checks flux accounting for the finite problem. A reflecting chain alone cannot measure the guided flux.
