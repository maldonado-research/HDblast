# What can the earliest pairs tell us about the wall?

[Study](README.md) · [What counts as a hit](arrival.md) · [Numerical check](inference.py) · [Results](inference.csv)

**Within the continuum model, one early count ratio can give two different wall parameters. Including the mean energy per arriving particle fixes the ambiguity.** This is an ideal inverse result. It requires identifying partners, correcting for a known energy shift and isolating the pair channel. Realistic inference would also need an uncertainty model.

## Two ratios from the same events

Take $0<h=\kappa/m<\infty$. Use the flat [decay law](decay.md) followed by the [direct propagation](arrival.md). Let $A,B,W$ denote the leading small-cone coefficients for both daughters, at least one daughter and the fraction of launch energy in arriving daughters. Count each pair once in each applicable category. The number of arriving daughters is proportional to $A+B$. All three coefficients multiply the same function of time just after the radial front. Define

$$
 c=\frac{A}{B},\qquad d=\frac{W}{A+B}.
$$

Thus $c$ is the limiting fraction of pairs with both hits among pairs with any hit. The second ratio $d$ is the mean energy of one arriving daughter as a fraction of the parent mass, referred to emission. For received energies divide out the radial energy multiplier as well. Both ratios cancel a common unknown intensity and common time factor. This limit takes a continuous angular spectrum first and assumes geometric optics and a common parent mass. Finite resolution and a [finite sphere](symmetry.md) can change the result.

Write $w$ for the smaller energy share, $E=1-w$, $u=wE$, $t=h^2$ and

$$
 D_t(u)=(w^2+t)(E^2+t)=u^2-2tu+t+t^2 .
$$

The three coefficients, in order, are proportional to

$$
 \int_0^{1/2}\frac{u}{D_t(u)}(w^3,\ E^3,\ w^4+E^4)\,dw .
$$

## At most two parameters give the same count ratio

For a fixed target $0<c<1$, put $H(w)=u(w^3-cE^3)$. Its only interior zero is $w_*=c^{1/3}/(1+c^{1/3})$. A solution satisfies

$$
 0=\int_0^{1/2} H(w)\,
 \frac{(w^2+t)^{-1}-(E^2+t)^{-1}}{E^2-w^2}\,dw .
$$

The quotient is continuous at the upper endpoint. Suppose there were three positive solutions $t_i$. In place of $1/(z+t)$ we could use any linear combination of the three functions $1/(z+t_i)$ and a constant. The same integral would vanish. By partial fractions this includes

$$
 P(z)=\frac{(z-w_*^2)(z-1/4)(z-(1-w_*)^2)}
 {(z+t_1)(z+t_2)(z+t_3)} .
$$

But $P(w^2)$ has the sign of $H(w)$, and $P(E^2)$ has the opposite sign. The integral is strictly positive. The same proof counts zeros with multiplicity. A repeated root permits differentiation in $t$, providing $(z+t)^{-2}$ and for a triple root also $(z+t)^{-3}$. Differentiation is legitimate on a compact neighborhood of each positive $t$.

The ratio tends to zero as $h$ decreases to zero because the denominator integral grows logarithmically and the numerator stays bounded. As $h$ increases without bound the ratio tends to $7/57$, obtained by integrating the polynomials with weight $u$. The [rational sign check](inference.py) gives $c(0.5)<0.13$, $c(0.8)>0.13$ and $c(1.5)<0.13$. Thus the equation $c=0.13$ has exactly two positive solutions and an interior maximum exists above this value. Every stationary point is a strict extremum since a level can have multiplicity at most two. There can be no local minimum. A level just above one would be attained on both sides nearby and also farther left because the left limit is zero. This proves the maximum is unique.

## Why the energy ratio removes the ambiguity

Normalize $u E^3/D_t(u)$ to a probability density on $0<w<1/2$. Let $r=(w/E)^3$. The observables now give two expectations,

$$
 c=\mathbb E r,\qquad (1+c)d=\mathbb E g(r),\qquad
 g(r)=\frac{1+r^{4/3}}{1+r^{1/3}} .
$$

For $x=r^{1/3}$,

$$
 g''(r)=\frac{2(x^4+2x^3+2x+1)}{9x^5(1+x)^3}>0 .
$$

Two distinct parameters give distinct densities. The difference has at most two sign changes, since its sign is set by a nonzero linear combination of the two quadratics $D_t$ in the strictly increasing variable $u$. Equal normalization and equal first moment force at least two sign changes. Otherwise a constant or a linear function of $r$ would have strictly positive integral against the signed difference, after a possible sign flip.

Take the line through the two points on the graph of $g$ at those changes. The difference between $g$ and that line is strictly negative between them and positive outside. Its integral against the signed density difference cannot vanish. The line itself integrates to zero. Hence the expectations of $g$ differ, proving that the two measured ratios determine $h$ uniquely within this family. They need not identify the microscopic interaction among other families.

## How precise would a test have to be?

| $h$ | $c$ | $d$ |
|---:|---:|---:|
| 0.599543 | 0.130000 | 0.706240 |
| 0.782037 | 0.131374 | 0.705144 |
| 1.102583 | 0.130000 | 0.706699 |

The two 13% solutions differ by only about $0.000459$ of the parent energy per hit, or 0.065% of the mean. The count ratio has zero slope at its maximum. Unique recovery in the noiseless limit can still be poorly conditioned. An ideal limiting count ratio above the maximum would rule out this channel under the stated assumptions. Applying that test at a **finite** deadline would be incorrect.

The code brackets the sign of $A-0.13 B$ using rational arithmetic on 4,096 equal cells, bounding the product $u$, the two denominator factors and the increasing cubic separately and rounding outwards. It computes the displayed values by quadrature and bisection, including the derivative of the count ratio for the maximum. Increasing the Gauss order from 40 to 80 changes these estimates by less than $10^{-12}$ in absolute value. The printed decimal locations are numerical estimates. The exact sign and root-count arguments do not require their precision.
