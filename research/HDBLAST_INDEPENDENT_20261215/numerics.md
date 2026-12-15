# Computing an outgoing probability for each chain

[Overview](README.md) · [Scattering proof](large.md) · [Thresholds](channels.md) · [Site-space check](absorb_twins.md) · [Data](results.csv)

The main calculation uses continuous spatial matching. It solves the two quantum environments on deformed spectral contours and then projects the fields onto the two sets of outgoing modes. The returned probabilities come from the projections themselves. Subtracting two large free currents from one is a separate check.

## A single region

The [program](twoenv.py) works in the units and conventions of [the scattering proof](large.md). Use the same spectral nodes on each independent chain. Include an atom at zero with weight $63/64$. For an $n$-point Gauss–Legendre rule with nodes $x$ and weights $w_x$ on $[-1,1]$, put

$$
t=(1+x)/2,\quad u=\pi t^p,\quad k=u-i\alpha\sin u,\quad
s=65/8-2\cos k,\quad
v_s=\sin k\,\sqrt{\frac{w_x p t^{p-1}(1-i\alpha\cos u)}{8s}} .
$$

The square $v_s^2$ integrates the continued endpoint measure $\rho(s)\,ds$. Use $v_0=\sqrt{63/64}$ for the atom. With the square roots absorbed into the coordinates, the flip sees $2vv^T-I$. This is a transpose because the integral is over a complex contour. Physical probabilities require absolute squares of the extracted amplitudes.

Each active state is a bit and a chain node. Use diagonals $d_{as}=s-a/8$, $a=0,1$. Diagonalize

$$
H_{\rm active}=\operatorname{diag}(d)+X\otimes(2vv^T-I)
=U\operatorname{diag}(h)U^{-1}.
$$

The other bit and chain are spectators inside this slab. For each spectator index $j$, the free and interior spatial wave numbers are

$$
K_j=\operatorname{diag}\sqrt{20(E-d_j-d)},\qquad
Q_j=\operatorname{diag}\sqrt{20(E-d_j-h)}.
$$

Here $K_j$ denotes a wave-number matrix local to this section. Exterior roots are outgoing or decaying. The internal signs drop out. For length $L=9.7$, the even and odd solutions have outward logarithmic derivatives $-Q_j\tan(Q_jL/2)$ and $Q_j\cot(Q_jL/2)$ at a face. Conjugate each by $U,U^{-1}$ to obtain $D_\pm$ in the free basis. Matching the value and derivative to waves of unit incident amplitude at the face gives

$$
S_\pm=(D_\pm-iK_j)^{-1}(-2iK_j)-I,\qquad
r=(S_++S_-)/2,\quad t=(S_+-S_-)/2 .
$$

These equations use block diagonal matrices over the spectator index. The [finite absorber calculation](absorb_twins.py) uses a different matching implementation and a dissipative site basis.

## Coupling the faces and measuring flux

Represent boundary fields as arrays with spectator rows and active columns. Free propagation across a gap $d_{\rm gap}$ multiplies each entry by $\exp(iK_{j,aa}d_{\rm gap})$ with $a$ now indexing the active basis. Passing to the other slab also transposes the array, exchanging the two bit-chain labels. Call this map $G$. It retains all the waves that decay in the gap. For the two sectors $\eta=\pm1$ of reflection combined with exchange, solve

$$
(I-\eta rG)x_\eta=t e_{00},\qquad
y_\eta=\eta Gx_\eta,\qquad f_\eta=r e_{00}+t y_\eta .
$$

Here $e_{00}$ has both occupations zero and both chains in the ground state. GMRES uses a relative residual tolerance of $3\times10^{-13}$, restart dimension 100 and up to 24 restart cycles. Failure stops the run. For left-only incidence the exterior outputs are $(f_++f_-)/2$ and $(f_+-f_-)/2$ in the local slab conventions. Take only the atom-atom components, multiplying each squared amplitude by $\sqrt{(E+m/8)/E}$ for $m$ converted donors.

Interior fields follow from their face values. In each eigenchannel of wave number $q$, use $\sin(q(L-x))/\sin(qL)$ and $\sin(qx)/\sin(qL)$ to interpolate the two faces. Combining the parity fields before interpolation gives the original left-incident solution on each slab, in local coordinates increasing from the outer face to the gap. Contracting its active chain index with $v$ and applying the bit flip times two gives the source of [equation (1)](large.md).

For each of the first six levels $\beta$ use the [tabulated onset](levels.csv) minus $49/8$. The [mode program](basis.py) solves the retained-chain trace equations at that level. It selects the eigenvector nearest zero of the assembled real symmetric boundary form and checks the residual. It normalizes the field by spatial quadrature, adding the two analytic decaying exterior norms. For the outgoing A branch the retained chain is B. Reflect and exchange to compute the B exit.

Evaluate each retained chain vector on the deformed contour with the endpoint polynomials described in the proof, using the analytic continuation of the real bra. Integrate the source against the mode on the slab by Gauss–Legendre quadrature. For each overlap $c$ the probability contribution is

$$
\frac{20\pi}{\sqrt{20E}}\rho(E-\beta)|c|^2 .
$$

If $E-\beta$ lies outside the band its density is zero. The two exits are orthogonal in the outgoing limit. The [results file](results.csv) stores reflected and transmitted probabilities followed by six contributions for A and six for B. The [comparison file](gaps.csv) sums these by chain and copies the [previous shared-chain probabilities](../HDBLAST_SEPARATED_20261215/gaps.csv) only at matched gaps. Empty cells are uncomputed comparisons.

## Packet average and accuracy

The [packet integrator](packets.py) averages over energy with uniform probability density on $[4.999,5.001]$. At gaps 0, 0.01 and 0.02 split the interval at its sixth onset $e$. On **each** side set $E=e+(b-e)t^2$, with $b$ the appropriate packet edge and $0<t<1$. The Jacobian resolves the square-root opening. The other gaps use one ordinary Gauss rule. The replay checks the total quadrature weight and mean energy.

| Contour order | Height $\alpha$ | Power $p$ | Spatial order | Retained sites for bound modes | Energy order per piece |
|---:|---:|---:|---:|---:|---:|
| 36 | 0.72 | 2.3 | 78 | 10 | 8 |
| 46 | 0.85 | 2.6 | 94 | 12 | 11 |
| 54 | 0.70 | 2.7 | 100 | 12 | 13 |

The last row supplies the reported packet estimates. Between the last two resolutions the largest absolute change in the summed guided probability was below $7\times10^{-14}$. The final packet flux imbalance was below $7\times10^{-12}$. At individual integration nodes it reached about $4\times10^{-10}$ near an opening. Multiple parameters change at once. Neither these differences nor a small residual certify a probability error bound. The CSV digits support reproduction.

At incident energy 5, the [matched absorber](absorb_twins.md) checked separate currents at three gaps. The largest absolute discrepancy per chain was below $6\times10^{-14}$ in the reference run. The methods use the same threshold locations. The absorber's smooth control underestimated the contact probability by about 4.6% while satisfying its own flux check. An isolated slab with the other donor unconverted gave a deficit consistent with zero. With the other bit already converted, the additional $1/8$ opened a route with estimated probability $4.23\times10^{-6}$ for this isolated encounter.

For infinite separation the [proof](large.md) reduces the packet average to the prior [three-phase integration](../HDBLAST_SEPARATED_20261215/cascade.md). The replay runs that calculation and compares both local contributions. It does not fit a limit to the finite gaps.
