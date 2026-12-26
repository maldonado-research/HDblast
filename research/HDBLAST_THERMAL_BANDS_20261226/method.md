# Transport from source labels to wall time

[Study](README.md) · [Field equations](flow.md) · [C++ implementation](bands.cpp) · [Retarded-grid comparison](retarded.md)

## Preparation and clocks

Set the AdS length to one. Two identical annuli start with mass parameter 8 per side between the stationary emitters at $e=1.8$ and an expanding receiver of radius 2. Use the [same initial slice and clock](../HDBLAST_OBLIQUE_TRANSPORT_20261226/solution.md) for every run. A radial marker from launch reaches the wall at inverse radius $z_0=0.40539201703575862$. There set wall proper time $t=0$ and $T_w=0$, even when that marker carries no energy. The initial wall radiation density is zero. Tension $\lambda=9/8$ stays fixed. All received energy is assumed to enter an isotropic surface component of pressure $R/3$ immediately. This is a boundary law, with no derivation of microscopic equilibration.

Let $t_1=3.671418026706$. The earlier and late means are the integrals of local incident power per unit proper area $Q$ from **both** faces over $[t_1-1,t_1]$ and $[t_1,t_1+1]$. Both intervals have unit duration. No bin is moved when the source changes.

## Source and angular grid

Take the [sharp](ports.md) or [gradual](launch.md) history. In emitter time $s$, set $h=0$ outside $[0.52,0.697]$, use $\sin^4(\pi(s-0.52)/0.16)$ to 0.60, one to 0.635, and $\sin^4(\pi(0.697-s)/0.124)$ thereafter. The inner edge is $q_0=[\delta h(2-\delta h)]^{3/2}$ plus an optional translation. For angular width $f_{\rm band}$ integrate over $q=q_0+f_{\rm band} y^3$ with Gauss–Legendre nodes in $0<y<1$ weighted by $3y^2$. Denote the normalized weights by $\omega_i$. In the cold control use one stream of unit weight at $q_0$. In the gradual case use the **full** instantaneous $J_0$ for the width and $J=wJ_0$ for particle weights.

Discretize emitter labels at spacing $1/N$ through 0.8. At emission use Simpson integration of $T_s=1/b$ and initialize the fractional Kodama shift $\kappa_i=K_i/b(s)-1$ to zero. Then $L_i=L_{i,0}/(1+\kappa_i)^2$ with $L_{i,0}=(e/b)^2 q_i^{2/3}$.

## Shared metric and receiver

At each radius use the [common metric](flow.md). Here $f$ denotes the metric function and $z=1/r$. A branch's primitive of $M_i\,dT$ is
$$
 \omega_i[8-\mu_e(s)] + \int_0^s 4e^3\omega_i J b\,\kappa_i\,ds,
 \qquad \mu_e=e^2(A^2-b^2).
$$
Use a trapezoid for the correction. Estimate $T_s$ by centered fourth-order differences in the interior and second-order stencils near the ends. Interpolate each primitive at the other streams' clocks by cubic Hermite interpolation. Subtract their sum from 8 for $\mu$. Accumulate $\chi$ similarly, using trapezoids for $M_i B_i\,dT$ in source labels, where
$$
 B_i=\frac{d_i}{2 f^2}=\frac{L_i^2 z^4}{2c_i(1+c_i)^2}.
$$
The ray speeds $V_i$ are given in the field equations. Use $d\kappa_i/dx=(1+\kappa_i)\sum_j M_j(B_i-B_j)$ with $M_j$ from the derivative of its mass interpolant and $B_j$ linear between knots. A single direction has zero exchange.

Advance all rays in $x=1/e-z$ by RK4 to $1/e-z_0$ in half the resolution parameter in steps. Then advance the wall and rays together using $\dot x=Hz$. Evolve $X_w=S+H$ to reduce cancellation at onset, with
$$
 F=1+z^2-\mu z^4,\quad S=(X_w+F/X_w)/2,\quad H=X_w-S,\quad R=S-\lambda .
$$
Start with $X_w=\lambda+\sqrt{\lambda^2-F}$. The wall equations are
$$
 \dot T_w=z/X_w+\chi Hz,\qquad
 c_{wi}=\frac{Sc_i-H}{S-Hc_i},\qquad
 Q_i=\frac{z^4 M_i}{2F}(\dot T_w-V_iHz)(S-Hc_i),
$$
$$
 \dot X_w=2(\lambda^2-1)-2(X_w-\lambda)^2-z^2+\sum_i Q_i(1-c_{wi}).
$$
The last equation follows by differentiating $H^2=S^2-F$ using $\dot R=Q-4HR$ and the wall mass equation. For each angular node land on its first arrival by repeating the RK4 step to solve $T_i(0,x)=T_w$, enabling its wall current only after crossing. Integrate to 0.002, then to each exposure edge with steps no larger than the inverse resolution. Continuing already absorbed labels is an auxiliary clock construction. The wall samples only incident rays. See the domain argument in [flow.md](flow.md).

## Output

In [cases.csv](cases.csv), scale 0 denotes the cold control, 5 gives $K=800$, 1 gives $K=4000$. [gradual.csv](gradual.csv) uses scale 5 throughout. Density is $R$ at closing. Heat is cumulative input $\int Q/z^3\,dt$, work is $\int HR/z^3\,dt$, and energy is stored $R/z^3$, all per unit solid angle. Heat is a bookkeeping name. It implies no temperature measurement. The code reconstructs heat from energy plus work, and each exposure from $\Delta R+\int 4HR\,dt$, checking against direct integration. The remaining sharp columns give closing inverse radius, mass per side and approximate minimum and maximum emitter labels among quadrature nodes. Those labels are estimates, independent of the physical band edges.

For a single run use the compiler flags in [verify.py](verify.py) and pass the arguments in the following order.

    ./bands 1000 12 96 .004 5 .8 .1 0

These are $N$, number of angles, resolution, $\delta$, width scale, last source label, ramp duration and translation in $q$. The four output rows correspond to the four stopping times. The [checks](checks.md) document convergence tests and the role of the source cutoff.
