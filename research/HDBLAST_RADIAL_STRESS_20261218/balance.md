# A radial bound in an expanding spacetime

[Overview](README.md) · [What happens when the tangential pressure can be negative](pressure.md)

## Geometry and local energy

Work on a prescribed, spatially flat expanding background with four spatial dimensions,

$$
 ds^2=a(\eta)^2(-d\eta^2+d\mathbf x^2),\quad
 \mathcal H=a'/a\ge0,\quad r=|\mathbf x|,\quad n=\mathbf x/r.
$$

Use $c=1$, a smooth positive scale factor and conformal time $\eta$. In the orthonormal frame of comoving observers write $\rho=T^{\hat0\hat0}$, $j_i=T^{\hat0\hat i}$ and $S_{ij}=T^{\hat i\hat j}$. Assume a symmetric, covariantly conserved total stress tensor with compact spatial support away from the origin on each time interval considered, uniformly on compact intervals. Assume smoothness sufficient for the following integrations. No symmetry of the angular profile is required. Use

$$
 j_r=n\cdot j,\qquad S_{rr}=n^T S n,\qquad \tau=\operatorname{tr}S-S_{rr}.
$$

The hypotheses for the first bound are

$$
 |j|\le\rho,\qquad S_{rr}\ge j_r^2/\rho,\qquad \tau\ge0,
$$

with zero stress at zero density. They hold for kinetic matter with nonnegative distribution and subluminal or lightlike velocities. Indeed each stream of energy density $w$ contributes $(w,wv,wvv^T)$ to $(\rho,j,S)$. Apply Cauchy–Schwarz to the radial velocities. Local reactions may exchange energy and momentum among streams. All participating stress must be included and satisfy the hypotheses in total.

Write $\int_a f=a^4\int_{\mathbb R^4} f\,d^4x$ at the time under consideration. Define

$$
 E=\int_a\rho,\quad P=\int_a j_r,\quad W=\int_a\operatorname{tr} S,\quad
 G=\int_a\tau/r,\quad J=\int_a\sqrt{\rho^2-|j|^2}.
$$

$P$ adds signed projections on the local radial direction. It can equal $E$ on a sphere whose vector momentum vanishes. The integrand of $J$ is the Lorentz norm of the energy current seen by the chosen observer. It counts rest energy for cold dust on the slice, including the volume conversion. For a general stressed material it need not equal rest-frame energy times proper fluid volume. Restricting to any retained component with future causal energy current only decreases $J$ if the remaining current is future causal, by the reverse triangle inequality. The choice of slicing matters.

## Radial momentum balance

Using the Christoffel symbols $\Gamma^0_{00}=\mathcal H$, $\Gamma^0_{ij}=\mathcal H\delta_{ij}$, $\Gamma^i_{0j}=\Gamma^i_{j0}=\mathcal H\delta^i_j$ in $\nabla_\mu T^{\mu\nu}=0$ yields

$$
 \rho'+\partial_i j_i+\mathcal H(4\rho+\operatorname{tr}S)=0,\qquad
 j_i'+\partial_k S_{ik}+5\mathcal H j_i=0 .
$$

Integrate the first identity and pair the second with $n_i$. The derivative $\partial_k n_i=(\delta_{ik}-n_in_k)/r$ gives the angular stress term with a positive sign. There are no boundary terms. Differentiating the physical volume factor gives

$$
 E'=-\mathcal H W,\qquad P'=-\mathcal H P+G .
$$

Assume $P_0\ge0$. Since $(aP)'=aG\ge0$, the sign persists. Cauchy–Schwarz gives $P^2\le E\int_a j_r^2/\rho\le EW$. Thus

$$
 C=E^2-P^2,\qquad
 \frac12 C'=-\mathcal H(EW-P^2)-PG\le0.
$$

The local bound follows from another application of Cauchy–Schwarz,

$$
 J\le\int_a\sqrt{(\rho-j_r)(\rho+j_r)}\le\sqrt C\le\sqrt{C_0}.
$$

For massless kinetic matter alone $W=E$, so $(a^2 C)'=-2a^2PG\le0$. Expansion can further tighten the estimate.

With initial outward null energy $F$ plus stationary cold energy $M$, $E_0=M+F$ and $P_0=F$. Hence $C_0=M^2+2MF$. When $M=0$, $C=0$ forces $\rho=j_r$ almost everywhere because $\rho-j_r\ge0$. A positive kinetic distribution can then contain only streams of unit speed directed exactly outward wherever density is nonzero. A collision integral with the assumed properties cannot generate a massive component, counterstream or angular spread there. With full dominant energy and nonnegative $\tau$, [the deficit argument](pressure.md) gives the same zero-deficit result without the kinetic radial-pressure inequality.

## Equality without heating

Take $a=1$ and a smooth stationary dust density $m(r,\omega)$ in an annulus $R_1<r<R_2$, with $M=\int m\,d^4x>0$. Choose $R_2-R_1<t_c<R_1$. Superimpose a noninteracting outgoing null density

$$
 f(t,r,\omega)=\frac FM\left(\frac{r+t_c-t}{r}\right)^3m(r+t_c-t,\omega).
$$

Its current and stress are $fn$ and $fnn^T$. The transport of $r^3 f$ verifies conservation. The supports are initially disjoint, so $J(0)=M$. At time $t_c$, $f=(F/M)m$ throughout the dust. The local norm $\sqrt{m^2+2mf}$ integrates to $\sqrt{M^2+2MF}$. The beams subsequently separate. Equality can therefore occur with no microscopic transfer at all.

## What changes the estimate

For power density and force density supplied by an external source $\nabla_\mu T^{\mu\nu}=Q^\nu$, define $U=a^5\int Q^{\hat 0}d^4x$ and $V=a^5\int n_iQ^{\hat i}d^4x$. Add $U,V$ to $E',P'$ and $EU-PV$ to $C'/2$. A fixed comoving boundary also contributes outward flux terms $-a^4\int_{\partial D} j\cdot m\,dA$ and $-a^4\int_{\partial D} n_i S_{ij}m_j\,dA$ for outward unit normal $m$ and coordinate area $dA$. Moving boundaries add transport terms. In particular the single initial-slice estimate cannot be applied to a sequence of external injections by summing their energies.

The calculation uses a background metric, without backreaction. A localized gravitating shell changes the connection and introduces junction conditions. No claim about that system follows by replacing its scale factor in these equations.
