# How much energy must lie outside a free particle model?

**Original result from the follow-up to [PR #350](https://github.com/maldonado-research/HDblast/pull/350).** This calculation was completed after [the echo edition](https://doi.org/10.5281/zenodo.25777858) and lies outside its files. It uses the [earlier scalar stress equations](https://github.com/maldonado-research/HDblast/blob/64a94691422e20beaba36d0cd70003158d67a21f/research/HDBLAST_SUPPLY_20261230/stress.md) and [saved inputs](https://github.com/maldonado-research/HDblast/blob/64a94691422e20beaba36d0cd70003158d67a21f/research/HDBLAST_SUPPLY_20261230/stress.csv).

At all 5,732 saved events, a stiff fluid at rest relative to the wall and a distribution of massless particles can exactly reproduce the wave's local stress tensor. The **minimum** fraction of the bulk matter energy that must be assigned to a sector beyond free particles ranges from **61.95% to 71.26%** under the assumptions below. This fraction uses the modeled stress directly. An echo measurement would need a reliable trace estimate and an independent energy density to infer a fraction.

## Bound and equality

Use an orthonormal wall frame with four spatial axes, signature $(-++++)$, and exclude the cosmological term and singular wall stress. Write $T=K+X$. Here $K$ is any nonnegative mixture of free on-shell particles with nonnegative mass squared. The residual $X$ obeys the dominant energy condition (DEC). No individual equation of state is required. Let $E=T_{00}>0$, $e_X=X_{00}$ and $L=T^a{}_a>0$.

For a spatial unit vector $v$, the two future null vectors $(1,v)$ and $(1,-v)$ give $e_X-X_{ij}v^iv^j\ge0$ by the DEC. Thus each of the four spatial pressures is at most $e_X$. Since the trace of each particle contribution is nonpositive,

$$
L \le X^a{}_a \le 3e_X,\qquad
\frac{e_X}{E}\ge\frac{L}{3E}.
$$

Equality requires a traceless particle sector and spatial stress $e_X I$. It also requires zero residual flux. Otherwise choose $v$ perpendicular to the flux $q$. The energy current of $X$ on the null vector $(1,v)$ would have Lorentzian norm squared $|q|^2>0$, contrary to the DEC. The minimizing residual tensor, if attainable, is unique and has the form of a stiff fluid with pressure equal to its energy density. This fixes its stress, leaving its microscopic origin open. For the two equivalent DEC formulations see [Maeda and Martínez, section 2, DEC4 and DEC6](https://arxiv.org/html/1810.02487v5).

## Constructing the remainder

For a round source with radial flux $j$, normal pressure $P$, and common tangential pressure $t$, write $L=P+3t-E$. Subtract the stiff tensor with $s=L/3$. The remaining energy and normal pressure are $e=E-s$ and $p=P-s$. Each tangential pressure is $t-s=(e-p)/3$. A null-particle representation requires

$$
0\le p\le e,\qquad j^2\le ep .
$$

These are also sufficient. For $p>0$, set $c=\sqrt{p/e}$. Take two groups with normal velocities $\pm c$ and energy densities $(e\pm j/c)/2$. Within each group distribute the remaining speed $\sqrt{1-c^2}$ uniformly over tangential directions. This matches the flux, eliminates angular cross terms and gives the three required tangential pressures. At $p=0$ the flux vanishes and all remaining particles can move tangentially. At $e=0$ no particles are needed.

The feasibility check matters. For example, the local scalar derivatives with $|v_{\rm time}|^2=4$, $|n|^2=1$, zero angular gradient and parallel time and normal derivatives give $E=P=2.5$, $|j|=2$, $s=1.5$. Then $e=p=1$ and the equality construction fails. Positive trace alone does not guarantee attainability.

## Numerical scope

Both grids and all three drives satisfy the strict interior inequalities at every saved location in $4\le R\le4.75$. The minimum fraction is computed separately at each event. These are exact rational comparisons of the stored decimals reconstructed with the stated scalar equations. They do not eliminate simulation or discretization error. The mixture matches all local components, including the pressures along the shell. There is no demonstration that either sector evolves consistently between events, supplies the scalar charge, satisfies the interaction law or reproduces the echo paths in a neighborhood. Testing conservation and transport with the same boundary data is the next physical check.
