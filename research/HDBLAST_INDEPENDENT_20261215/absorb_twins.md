# Measuring the two outgoing fluxes with finite absorbers

[Study](README.md) · [Code](absorb_twins.py) · [Thresholds](levels.csv)

At incident energy 5, the source moves from the left toward slab A and then slab B. It starts with both donors unconverted and both chains in their ground states. Each slab has length 9.7. Replace each chain by a finite set of sites with a passive termination. Integrating the loss on each chain separately gives the following probabilities per incident particle. These numbers are for a single energy.

| Gap | Chain A | Chain B | Sum |
|---:|---:|---:|---:|
| 0 | $6.300607\times10^{-6}$ | $6.326939\times10^{-6}$ | $1.262755\times10^{-5}$ |
| 0.15 | $3.612403\times10^{-7}$ | $4.068451\times10^{-7}$ | $7.680854\times10^{-7}$ |
| 1 | $1.405308\times10^{-9}$ | $1.173463\times10^{-8}$ | $1.313993\times10^{-8}$ |

The table uses 96 states per chain, including all terminal sites. The digits help compare numerical methods. The two sinks are nearly equal at contact. At gap 1, chain B receives about 89% of the absorbed probability. This is a partition of probability, with no assumption about equilibrium or heat.

## Why the termination matters

At contact, the sixth opening is only about 0.0002214 below the incident energy. The corresponding slow chain wave is easy to reflect. An 80-site control with a smooth loss ramp gives total losses of $1.20489\times10^{-5}$ at contact and $1.29589\times10^{-8}$ at gap 1. The contact value is about 4.6% low relative to the matched calculation, even though the control conserves flux including its own sink. A separate undamped 44-site control gives an absolute flux deficit below $4\times10^{-14}$.

For an outgoing channel with threshold $e_j$, measure its chain energy relative to the bulk diagonal $65/8$ by $z_j=5-e_j-2$. The unit-bond infinite tail has retarded self-energy

$$
F(z)=
\begin{cases}
z/2-i\sqrt{1-z^2/4} & -2<z<2,\\
z/2+\sqrt{z^2/4-1} & z<-2.
\end{cases}
$$

This is the solution of $F=1/(z-F)$ selected by negative imaginary part in the band and decay outside. The fit uses the six tabulated thresholds for each gap. It uses no scattering amplitudes or probabilities. There are six open targets at contact. At gaps 0.15 and 1 there are five open targets and one closed target $z_c$.

Attach a lossless terminal site of relative energy $b$ by a unit bond to the last ordinary site. Take $b=-1$ at contact, or $b=F(z_c)$ if a closed target is present. In parallel attach two lossy terminal sites per open target. For a closed target only, also couple each lossy site to its own lossless site at $z_c$ by a bond $\epsilon=0.03$. The terminal self-energy before ground projection is

$$
S(z)=\frac{1}{z-b}+\sum_\ell\frac{c_\ell}{y(z)-d_\ell+i w_\ell},\qquad
y(z)=
\begin{cases}
z & \text{at contact},\\
z-\epsilon^2/(z-z_c) & \text{otherwise}.
\end{cases}
$$

At $z_c$ every lossy contribution vanishes by continuity, and $1/(z_c-b)=F(z_c)$. This prevents spurious loss at the selected evanescent frequency in the termination. For open targets set $y_j=y(z_j)$, $w_{j,\pm}=\eta\min_{i\ne j}|y_j-y_i|$ and $d_{j,\pm}=y_j\pm w_{j,\pm}$. Equate the real and imaginary parts of $S(z_j)$ and $F(z_j)$ to solve for the real squared bonds $c_\ell$. The code requires all of them to be positive and checks the assembled terminal matrix at all six targets. Positivity here is a numerical property of these choices. Other target lists or widths may fail.

## Solving the finite system

The real chain has diagonal $(0,8,\ldots,8)$ and unit nearest-neighbor bonds up to the termination. Add 8 to the relative terminal energies. Subtract the lowest eigenvalue of the full undamped chain. Project the absorber off its normalized ground state $g$ with $Q=I-|g\rangle\langle g|$, adding $-iQwQ$ to the matrix. Thus the incident and asymptotically escaping ground waves are undamped. The smooth control instead uses an ordinary chain with $x_j=\max(0,j-16)/(n-17)$ at zero-based site $j$ and $w_j=2[x_j(1-e^{-10x_j})/(20-19x_j)]^2$.

In each slab the spectator bit and its chain contribute an additive spectral shift. For each spectator mode diagonalize the remaining active problem by reusing the same active eigenvectors. The finite matrices are complex symmetric. We use transpose normalization in the mode expansion and the physical Hermitian norm in site space for the sink.

Write $V$ for the diagonal free wave numbers in one spectator block, $U$ for the matrix of active eigenvectors in that basis, $K$ for the diagonal inside wave numbers and $P=\exp(iKL)$ for length $L$. Choose outgoing roots of $20(5-H)$ for each internal matrix $H$. Matching values and derivatives for even and odd incidences gives

$$
C_\pm=[VU+UK\pm(VU-UK)P]^{-1}2V,\qquad
r\pm t=U(I\pm P)C_\pm-I.
$$

Combine all blocks. With $G$ the free gap propagation followed by exchange of the two bit-chain labels, the inputs $y$ at B and $x$ returning to A satisfy $y=G(te+rx)$ and $x=Gry$ for the incident vector $e$. Solve $(I\mp Gr)(y\pm x)=Gte$ by GMRES. The exterior outputs are $re+tx$ and $ty$. For reflection and transmission retain the two chains' ground components and weight each squared amplitude by $\sqrt{1+m/40}$ for $m$ conversions.

The incident speed is one. The direct probabilities are

$$
P_i=2\int_{\mathbb R}\|\sqrt{w_i}Q_i\psi(x)\|^2\,dx,\qquad
P_A+P_B=1-\mathcal R-\mathcal T.
$$

Reconstruct the spatial waves from both faces. Integrate the physical sink in each slab with Gauss–Legendre order $p$, and in the gap and two exterior segments of length 10 with order $p/2$. The exterior incident wave has zero projected sink.

## Checks and limitations

Run `python3 -I -B absorb_twins.py` with NumPy and SciPy. The three choices $(n,\eta,p)$ are $(64,0.010,112)$, $(80,0.025,128)$ and $(96,0.015,144)$. There are 13 terminal sites at contact and 21 otherwise. The largest absolute spread in one chain's sink over these choices was $1.97\times10^{-13}$. The largest absolute difference between the total sink and the exterior deficit was $6.72\times10^{-14}$.

This test uses real chain sites, finite dissipation and direct norm integration. It shares the estimated threshold energies and the slab geometry with the channel calculation. It cannot validate the input thresholds independently. The exact scalar interpolation applies to the unprojected termination at selected energies only. The ground projection, finite spectator, remaining evanescent modes, spatial quadrature and exterior truncation introduce approximations. Neither the observed spread nor the finite-system conservation test bounds the error for infinite chains.
