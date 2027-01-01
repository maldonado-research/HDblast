# A positive oscillator model of exponential drag in an expanding patch

[Overview](README.md) · [Stationary junction](bath.md) · [Coordinate coupling](expansion.md) · [Code](transfer.py)

In the earlier [quantum consistency test](../HDBLAST_STATE_TEST_20270101/README.md), drag with classical thermal kicks left too little uncertainty. A Gaussian completion added diffusion by construction. Here the field couples to actual oscillator degrees of freedom in an effective model. The same couplings generate both the response and the fluctuations. This is a different realization of the drag and need not reproduce the diffusion matrix of that completion.

## Variables and action

Freeze $H$ at a post-pulse pivot on the [homogeneous solution](scales.md). Follow one real, massless test mode for $u=H(t-t_i)$, with wall time in bulk length units. Its physical momentum in Hubble units is $x=Xe^{-u}$. Define

$$
 s=x^{-3/2},\quad h=s'/s=3/2,\quad z=y',\quad
 d=H\tau,\quad \kappa=1/d,\quad \lambda=\kappa-h>0,\quad
 (g_1,g_2)=(10,.05)/H,\quad G=g_1+g_2.
$$

Primes denote $u$ derivatives. The field normalization uses $H_{\rm phys}/(2\pi)$ per logarithmic interval, as in the [earlier projection](../HDBLAST_COUPLING_20270101/spectator.md). Normalize each canonical commutator to $2i$ with the appropriate delta function for the baths. Write $\int_\Sigma$ for a sum over the two independent reservoirs and an integral over $0<\nu<\infty$ in Hubble units. Use the reservoir coordinate $\mathcal B=\int_\Sigma c_j Q_j$ with real couplings. Take the Lagrangian

$$
 \mathcal L=\frac{s^2}{2}(z^2-x^2y^2)
 +\frac12\int_\Sigma [(Q'_j)^2-\nu^2 Q_j^2]+s z\mathcal B.
$$

The momentum $p=s^2 z+s\mathcal B$ gives $[y,z]=2i x^3$. The Hamiltonian in these variables is

$$
 \mathcal H=\frac{(p-s\mathcal B)^2}{2s^2}
 +\frac{s^2 x^2 y^2}{2}
 +\frac12\int_\Sigma(\Pi_j^2+\nu^2Q_j^2),\qquad \Pi_j=Q'_j.
$$

It is positive as a quadratic form with regulators in place. Its explicit time dependence allows exchange of energy with the expansion. This construction does not establish autonomous passivity, a covariantly conserved total stress tensor, or a microscopic realization on the five-dimensional geometry.

## Choose the spectrum by inverting the response

The equations are $z'+3z+x^2y=-(\partial_u+h)\mathcal B/s$ and $Q_j''+\nu^2Q_j=c_j s z$. The retarded susceptibility of $\mathcal B$ to $s z$ determines the force. For Laplace variable $p_L$ in the right half-plane choose

$$
 \widehat\chi_j(p_L)=\int_0^\infty\frac{c_j^2}{p_L^2+\nu^2}\,d\nu
 =\frac{g_j\kappa}{(p_L+h)(p_L+\lambda)},\qquad
 J_j(\nu)=\frac{\pi c_j^2}{2\nu}
 =\frac{g_j\kappa^2\nu}{(\nu^2+h^2)(\nu^2+\lambda^2)}.
$$

Partial fractions give the displayed transform and $\int c_j^2 d\nu=g_j\kappa$. In time, $\chi_j(0)=0$ and $(\partial_u+h)\chi_j=g_j\kappa e^{-\lambda u}$. The factor $s(v)/s(u)$ supplies the remaining $e^{-h(u-v)}$. Thus the induced force is exactly

$$
 -G\kappa \int_0^u e^{-\kappa(u-v)}z(v)\,dv.
$$

The bath force in the scaled equation has spectral weight $(\nu^2+h^2)J_j$. It agrees with the Robin spectrum in the [line example](expansion.md) for the respective drag. In particular its vacuum tail is proportional to $1/\nu$. Pointwise force variance needs regulation. The integrated observables below converge. Bare bath zero-point energies are subtracted in comparing preparations. No ultraviolet-complete stress has been computed.

## What is prepared at the start?

Let $(y_0,Z)$ be a free input with symmetrized covariance

$$
 P_0=\begin{pmatrix}1+X^2&-X^2\\-X^2&X^4\end{pmatrix},
 \qquad [y_0,Z]=2iX^3.
$$

Each independent free oscillator $(Q_j,P_j)$ has symmetrized covariance $\operatorname{diag}(r_j,\nu^2r_j)$ where $r_j=\coth[\nu/(2\Theta_j)]/\nu$. Take $\Theta_1=0$ (vacuum limit $1/\nu$) and $\Theta_2=T/H_{\rm phys}$. The hot channel includes its vacuum. These temperatures specify initial free inputs. Stationarity of the coupled expanding state is unnecessary.

For $0\le\alpha\le1$ prepare the original momenta by the canonical shear

$$
 p_0=s_0^2 Z+\alpha s_0\mathcal B_0,\qquad
 \Pi_{j0}=P_j+\alpha s_0 c_j y_0 .
$$

Both shifts are essential. Comparing different $\alpha$ in the same physical Hamiltonian compares different states. With $\mathcal B_f$ propagated freely from $(Q_j,P_j)$ and $\chi=\sum_j\chi_j$, the solution has $\mathcal B=\mathcal B_f+\alpha s_0 y_0\chi+\chi*(s z)$. Equivalently

$$
 z_0=Z-(1-\alpha)\mathcal B_0/s_0,\qquad
 z'+3z+x^2y=f-\frac{(\partial_u+h)\mathcal B_f}{s},\qquad
 d f'+f=-G z,\quad f_0=-\alpha G\kappa y_0 .
$$

The last initial value produces a transient force called initial slip. At $\alpha=1$ the field starts with its free velocity and experiences the full slip. At zero there is no slip and the initial velocity is noisy. The same random operator $\mathcal B_0$ appears in the future forcing. Resampling it independently gives an incorrect covariance.

Let $D=(1+X^2)/X^3$, $V_B=\int_\Sigma c_j^2r_j$. The determinant of the covariance of $(s_0 y_0,s_0 z_0)$ and the excess initial expectation of the displayed Hamiltonian relative to uncoupled inputs are

$$
 \Delta=1+D(1-\alpha)^2 V_B,\qquad
 E=\tfrac12[(1-\alpha)^2 V_B+\alpha^2 D G\kappa].
$$

The physical energy per real oscillator is $E H_{\rm phys}/2$ in units with $\hbar=1$. This is an energy difference for a specified quench protocol. Total switching work for a physical device requires its dynamics. Subtracting the total derivative $(\alpha s y\mathcal B)'$ in the Lagrangian would change the momenta and add $\alpha h s y\mathcal B$ to the transformed generator when written in the shifted variables. Using that generator as a new energy for each $\alpha$ would change the comparison. The [cost calculation](cost.md) optimizes the initial correlations frequency by frequency.

## Late field variance

For the homogeneous drift, $A y+B z+d C f$ is invariant if

$$
 A'=x^2 B,\qquad B'=-A+3B+G C,\qquad d C'=C-B .
$$

The terminal projection onto the constant mode has $A(0\text{ in }x)=1$, $B=C=1/(3+G)$ at $x=0$. At $x=X$, write $A,B,C$ as sums of $a_n,b_n,c_n^{\rm adj}$, respectively, indexed by **even** $n\ge0$, including the factors $X^n$. Start with the terminal constants. For $n=2,4,\ldots$,

$$
 a_n=-X^2 b_{n-2}/n,\qquad b_n=\frac{a_n}{3+n+G/(1+nd)},\qquad
 c_n^{\rm adj}=\frac{b_n}{1+nd}.
$$

Integrate the free force by parts against $B(u)$. The initial endpoint cancels the $-\mathcal B_0/s_0$ part of the velocity and leaves $\alpha B/s_0$. Inside the integral the weight is $(B'-2hB)/s$. Thus with $A_\alpha=A-\alpha G C$ and $I(\nu)=\sum_n(n+2h)b_n/(n+h-i\nu)$,

$$
 S=(A_\alpha-X^2B)^2+X^2 A_\alpha^2
 +X^3\int_\Sigma c_j^2r_j|\alpha B-I(\nu)|^2.
$$

The first two terms propagate the free field including slip. The last one propagates the free oscillators. Their sum is a convex quadratic in a common $\alpha$. Holding the drift fixed does not determine $S$.

## Checks in time and frequency

At $H=.282,\ \tau=.00343,\ X=2,\ \Theta_2=72$, [startup.py](startup.py) integrates two adjoint rows back from $u_f=.05$ with terminal outputs $y,z$. For each row the free field coefficients are $(A(0)-\alpha G C(0), B(0))$ in time notation. Denote this two-row matrix by $M$. The bath coefficients are

$$
 R=\alpha X^h B(0)-x_f^h B(u_f)e^{i\nu u_f}
 +\int_0^{u_f}x^h(-A+G C)e^{i\nu u}\,du.
$$

Add $\int_\Sigma c_j^2r_j\operatorname{Re}(R^*R^T)$ to $M P_0 M^T$ for the covariance $V$. The commutator divided by $2i$ must equal

$$
 X^3\det M+\int_\Sigma(c_j^2/\nu)\operatorname{Im}(R_y^*R_z)=x_f^3.
$$

A Legendre expansion of the interior weight uses spherical Bessel transforms. Raising the upper frequency from $10^5$ to $2.4\times10^5$ and the number of terms from 44 to 56, with the nonoscillating endpoint tail integrated analytically, changes the determinant ratios by less than $4\times10^{-8}$. At the finer setting the relative commutator residual is below $10^{-9}$ for all three cases. These are numerical convergence checks.

| $\alpha$ | $\det V/x_f^6$ | Late $S$ |
|---:|---:|---:|
| 0 | 60.14857 | 4.72053 |
| .5 | 24.01735 | 1.61263 |
| 1 | 9.49729 | .83298 |

[projection_check.py](projection_check.py) independently integrates the late adjoint from $u_f=16,20$ and contracts its time weights against the two-time free correlations. It uses exponential integrals in vacuum and Matsubara poles for the warm branch. At $X=2,5$ and $\alpha=0,1$ the variance and its components agree with the frequency calculation within $4\times10^{-12}$ in the reference run. These checks concern the effective linear model. They cannot verify a five-dimensional origin for the pulse.
