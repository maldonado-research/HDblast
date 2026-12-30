# When do stress, a clock and a first arrival determine the angles?

[Study](README.md) · [Clock coefficient](clock.md) · [Checks](check.py) · [Simulations](extra.csv)

**It is sometimes possible to recover the full angular law without assuming just two directions.** For other data the same test gives bounds. Two examples with three directions show why measuring the amount of energy behind the front can help even when the arrival time is known.

## Four ordinary moments

Assume a fixed angular law $dP(x)$ normalized by reflected crossing energy, with $x=\mu\in(0,1]$ and finite inverse moment. The incident intensity and reflected fraction are known. Infer $M=E[x]$ and $G=E[1/x]$ from normal pressure and density. Infer $S=E[(1-x)^2/(1+x)]$ by comparing the leading clock coefficient with a known law at the same reflected fraction and mean. This last step assumes the [early-time hypotheses](clock.md) and identical, calibrated input and shell data. A single finite-age clock reading does not give the coefficient.

Since $(1-x)^2/(1+x)=x-3+4/(1+x)$, set $F=(S-M+3)/4$. Reweight by $d\nu=dP/[x(1+x)]$. The measurements give

$$
 (z_0,z_1,z_2,z_3)=\left(\int x^j\,d\nu\right)_{j=0}^3
                  =(G-F,F,1-F,M-1+F).
$$

Define two matrices

$$
 H=\begin{pmatrix}z_0&z_1\\z_1&z_2\end{pmatrix},\qquad
 K=\begin{pmatrix}z_1&z_2\\z_2&z_3\end{pmatrix}.
$$

For every proposed support interval $[a,b]$, both $K-aH$ and $bH-K$ must be positive semidefinite. The quadratic form of the latter on $(v_0,v_1)$ integrates $(b-x)(v_0+v_1 x)^2$. With uncertainty, test whether any admissible moments satisfy the inequalities. A small numerical determinant alone cannot identify a discrete distribution.

For positive definite $H$, the smaller and larger generalized eigenvalues $l,t$ of $K v=\lambda H v$ obey $a\le l<t\le b$. To see sharpness take the monic polynomial $x^2-Ax+B$ orthogonal to $1,x$ under $\nu$. Its coefficients solve $A z_1-Bz_0=z_2$, $A z_2-Bz_1=z_3$. Its roots are exactly $l,t$ by expansion of the determinant. They are distinct because the symmetric operator in the $H$ inner product sends the constant polynomial to $x$, which is independent of it. They are positive since $K$ is positive definite.

Choose masses on $l,t$ to reproduce $z_0,z_1$. Dividing any cubic by the monic polynomial proves exactness through $z_3$. The masses are positive by applying exactness to the squares of the two linear cardinal functions. Multiply the masses by $x(1+x)$ to recover a probability law. This is the two-node [Gaussian quadrature construction](https://dlmf.nist.gov/3.5#v) for the reweighted measure. Singular $H$ for consistent data implies zero variance and a single direction.

**Sharp bound and equality test.** The smallest possible fastest speed is $t$. If the observed upper edge is $t$, the nonnegative polynomial $(t-x)(x-l)^2$ integrates to zero. All energy must be on $l,t$, with lower share $(t-M)/(t-l)$. Likewise a lower edge at $l$ forces the same law. No prior bound on the number of angles is needed in these equality cases.

For $M=7/8,G=5/4$ the two-node family has

$$
 l=\frac{t-M}{Gt-1},\qquad
 F(t)=\frac{1+t+l-M}{(1+t)(1+l)},\qquad M<t\le1 .
$$

The derivative is $(GM-1)(Gt^2-2t+M)/[(1+t)^2((G+1)t-M-1)^2]>0$. Thus the clock orders this family. A has $t=1$, so the speed-of-light ceiling alone forces uniqueness given its exact three moments. B has $t=0.9$ and needs an additional upper-edge measurement for the same conclusion.

## A front experiment

For a fixed angular law launched into an empty gap, assume the fastest initial ray leads, with no earlier recapture, overtaking or competing branch at the front. The region interior to that ray carries only outgoing radiation before first contact. The radial constraints from the source and the zero launch strength therefore give the [outgoing Vaidya leading ray](../HDBLAST_BACKSCATTER_20261230/front.md). Where initial rays are ordered by speed and hit transversely, the first possible emitter hit is no later than that for $t$. Strict ordering of hit ages then makes equality an angular support test. This use of time requires the known emitter history and geometry. It does not follow for arbitrary time-dependent reflection laws.

Take $t=23/25$ and $l=3/10$ (case T92). This gives $F=1345/2496$ and $S=19/624$. Two further laws share **all four moments** and both have a radial front. The middle share is one minus the other two.

| Law | Low speed | Middle speed | High speed | Low share | High share |
|---|---:|---:|---:|---:|---:|
| C | 1/10 | 493/755 | 1 | 77/10020 | 1025/1572 |
| D | 1/4 | 139/173 | 1 | 35/766 | 67/136 |

To construct these examples choose the low speed $a<l$. Solve $\int(x-a)(x-b)(x-1)d\nu=0$ for the middle speed $b$. This gives $b=[z_3-(1+a)z_2+a z_1]/[z_2-(1+a)z_1+a z_0]$. Matching the first three moments fixes the weights and the cubic relation gives the fourth. Check positivity for each choice. The [arithmetic checks](check.py) use exact fractions. The speeds and shares were selected after exploring the model.

| Law | First front | Middle front | Energy received on both faces | Final emitter velocity |
|---|---:|---:|---:|---:|
| C | 0.222451 | 0.499083 | 0.14921670 | −0.00110736 |
| D | 0.222451 | 0.337853 | 0.14916607 | +0.00125142 |

These are [8,256-step runs](extra.csv) of the fully coupled equations through age 0.516. The slow direction has no hit by the deadline. C puts more power on the radial route, and its middle route has barely begun to return. The two total receiver deposits differ by about 0.034%. At age 0.2 their clock **rates** differ by about $1.19\times10^{-6}$. Matching the angular term through order $u^{N+3}$ leaves higher-order clock differences free.

## A measurement that separates C and D

At the radial front the same initial data, emitter trajectory, vanishing launch strength and regular one-sided ray derivatives give the same energy shift and launch-to-hit slope. With these hypotheses the [onset formula](opening.md) makes the ratio of cumulative returning energies tend to the ratio of radial shares,

$$
 \frac{A_C}{A_D}\ \longrightarrow\ \frac{34850}{26331}\simeq1.323535 .
$$

The [4,128-step traces](paths.csv) give 1.323535 at age 0.230 and 1.323491 at 0.300. The first pair of energies is only about $4\times10^{-8}$ and $3\times10^{-8}$ in model units. This is a numerical check of the ratio in this example. A timing measurement alone misses it.

For an ideal measurement of a radial share $p$, subtract $p/2$ from **each** $z_j$ since the radial atom weighs $p/2$ in $\nu$. With at most two remaining speeds, the same quadratic now reconstructs them uniquely. Without a count assumption it gives new bounds. The calculation supplies no experimental clock precision, angular resolution or map from these model quantities to sky data.
