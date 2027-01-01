# Which rays can reach the wall again?

[Study](README.md) · [Local equations](../HDBLAST_RESERVOIR_20270101/feedback.md) · [Arithmetic checks](focusing.py)

**A ray must gain enough radius to catch the expanding wall.** In a regular bulk filled with collisionless massless particles, gravity limits how much radius a ray can gain. For angle-independent thermal transmission and the expansion bounds below, at most **1.350%** of the emitted power lies in directions that can return by the cut. Measured on arrival, the first contacts carry at most **1.356%** of emitted comoving energy. With [directional transmission](opacity.md) the geometric cone still applies under the same gravitational hypotheses, but the share of power inside it must be recomputed.

## Geometry and hypotheses

Use the [earlier radial equations](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_OBLIQUE_TRANSPORT_20261226/geometry.md) in units of the bulk length. Take spherical symmetry with $k=1$, or planar symmetry with $k=0$. Write the metric as a two-dimensional base plus $R^2 d\Sigma_k^2$ with unit sphere or flat fibers. Define

$$
 f=|\nabla R|^2=k+R^2-m/R^2,\qquad U=m/R^4,\qquad
 Z=R_a/R .
$$

Here $R_a>10^{26}$ is the opening radius. Assume $m\ge0$, the null energy condition and nonnegative pressure in every radial frame. The stress conditions hold for a nonnegative particle distribution. Assume a regular outgoing null chart connecting each returning trajectory to the wall on intervening null slices. Rays travel freely between contacts, with no scattering, reflection at an inner boundary or external source. The argument applies to smooth solutions or piecewise smooth ones with continuous ray tangent and radius gradient at internal interfaces. It does not prove existence of that geometry.

On the wall, let $H=\dot R/R$ in proper time $t$ and $S=n(R)/R=1+\rho\ge1$ for unit normal $n$ toward increasing radius. First assume only $.01\le H\le.129$ up to the first cut at $.01$. A sharper estimate will also use $.123\le H/Z^2\le.129$.

## The radial derivative

On a nonradial null geodesic with affine parameter $\lambda$, the tangent momentum magnitude $l=R^2|d\mathbf x/d\lambda|_{\Sigma_k}$ is conserved. The projection of its tangent onto the base is $(l/R)V$ with $V$ unit timelike. Let $N$ be the spacelike unit vector orthogonal to $V$ on the base. Put $P_V=\kappa_5^2 L^2 T(N,N)/3$, with the cosmological constant excluded. The normal Einstein equation gives

$$
 -3\,\mathrm{Hess}_{\rm base}R(V,V)/R-3(k-f)/R^2-6=3P_V .
$$

The fiber part of the geodesic contributes $l^2 f/R^3$ to the second radial derivative. Consequently, writing $w=(dR/d\lambda)/l$,

$$
 \frac{dw}{d\lambda}=\frac{l}{R}\left(\frac{k}{R^2}-2U-P_V\right),
 \qquad
 \frac{d}{d\lambda}\left(w^2+\frac{k}{R^2}\right)
 =-\frac{2lw}{R}(2U+P_V).
$$

Let $a$ be the inward launch cosine at $e$, and $b$ the outward arrival cosine at $r$, both in the wall frame. Projecting onto the wall velocity and normal gives

$$
 w_e=\frac{H_e-a S_e}{\sqrt{1-a^2}},\qquad
 w_r=\frac{H_r+b S_r}{\sqrt{1-b^2}}\ge .01 .
$$

In the plane $w$ is nonincreasing. In the sphere we must exclude a deep inward excursion followed by an outward turn.

## How far can the ray go?

In the outgoing chart the base metric is $-A^2 f\,du^2-2A\,du\,dR$ with $A>0$. The radial equation $\partial_R\log A=R\kappa_5^2 L^2 T_{RR}/3\ge0$ gives $A\le A_{\rm wall}$ on the interior of a slice. The wall clock satisfies $R_a A_{\rm wall}\,du=Z\,dt/(S+H)$. Along the ray put $q=AR^2(du/d\lambda)/l>0$ and $F=f/R^2$. Nullness gives $Fq^2+2wq=1$, so

$$
 \frac{dZ}{du}=\frac{R_a A}{2}(F-q^{-2})
 \le \frac{R_a A_{\rm wall}}{2}(1+Z^2/R_a^2).
$$

Since $\dot Z=-HZ$ at the wall, the integral of $R_a A_{\rm wall}\,du$ between contacts is at most $\int Z\,dt\le100$. Thus $R_a\arctan(Z/R_a)\le1+50$ along the ray and $Z<52$. On the final positive-$w$ segment, $w^2+k/R^2\ge w_r^2\ge10^{-4}$. A preceding zero would require $k/R^2\ge10^{-4}$, impossible by the excursion bound. Hence **every returning ray has $w>0$ throughout**. The quantity $W=\sqrt{w^2+k/R^2}$ is nonincreasing from launch to arrival.

Already $a<H_e\le.129$, and $w_e\le H_e$ since the launch expression decreases with $a$. Therefore

$$
 \frac{.01+b}{\sqrt{1-b^2}}\le W_e\le\sqrt{.129^2+10^{-52}},
 \qquad b<.11810 .
$$

These bounds need no lower bound on $H/Z^2$. Exactly radial directions have zero measure in the continuum considered here.

## The deadline narrows the cone

Now impose $.123\le H/Z^2\le.129$. From nullness, $q^{-1}\le w+\sqrt{w^2+F}\le W_e+\sqrt{1+W_e^2}$. Thus $-dZ/du=R_a A w/q\le R_a A_{\rm wall}g(W_e)$, with $g(W)=W(\sqrt{1+W^2}+W)$. Integrating and changing variables on the wall yields

$$
 \frac{1}{g(W_e)}\le
 \frac{1}{Z_e-Z_r}\int_{Z_r}^{Z_e}\frac{dZ}{H(S+H)} .
$$

Set $d=.123$ and $C=\sqrt{.01/.129}\le Z_r$. Bound the integrand by $1/(d Z^2)-1/(1+dZ^2)$. This decreasing function has a larger average if the lower endpoint is moved down to $C$. On $[C,Z_e]$, Jensen's inequality gives the average of $1/(1+d Z^2)$ at least $1/[1+d(1+C+C^2)/3]>.9473=B$. Hence with $X=d(.27842)<d C$,

$$
 g(W_e)\ge\frac{X Z_e}{1-B X Z_e},
 \qquad
 \frac{W_e^2}{Z_e^2}\ge
 \frac{X^2}{(1-B X Z_e)(1+(2-B)X Z_e)} .
$$

The inverse is $g^{-1}(s)=s/\sqrt{1+2s}$. The denominator on the right increases up to $Z_e=1$. Subtracting $k/R_a^2$ still leaves more than $.0342^2$, so $w_e>.0342 Z_e$. It follows that

$$
 a\le Z_e(.129 Z_e-.0342\sqrt{1-a^2}).
$$

Using $Z_e\le1$ first gives $a<.095$ since $a+.0342\sqrt{1-a^2}$ increases on $[0,.129]$. Substitution gives a convenient upper bound

$$
 a\le A_e=Z_e(.129 Z_e-.034045)\le .094955 .
$$

## From one ray to thermal energy

Assume the [half-space power law](../HDBLAST_RESERVOIR_20270101/heat.md) $3a\sqrt{1-a^2}\,da$ at every launch. Conservation of $l$ fixes the ratio of comoving energies $R E_{\rm wall}$ at the two ends to $\sqrt{(1-a^2)/(1-b^2)}$. Integrating over the whole allowed cone gives upper bounds on the returning launch share and the first incident comoving energy share, respectively,

$$
 1-(1-A_e^2)^{3/2}<.01350,\qquad
 \frac{3A_e^2(2-A_e^2)}{4\sqrt{1-.11810^2}}<.01356 .
$$

The same uniform bounds hold after weighting launch times by any nonnegative comoving emitted power. At $Z_e=.5$, after the wall doubles in radius, the energy bound has fallen below $.000351$. These are bounds on first contacts. Counting reflected visits again or assigning heat to the wall requires a boundary law.

Run `python3 -IB focusing.py` to verify the rounded inequalities by rational arithmetic and print the cone bounds at several launch radii.
