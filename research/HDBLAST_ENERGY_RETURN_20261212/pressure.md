# Why returning energy does not equalize the pressures

An electric impulse can slow all the particles in one stream. It cannot stop them all at once because they started accelerating at different times. For the two incoming populations, **less than 88.3434% and 88.5040%** of the particle energy at the first electric zero can return as net electric work during contraction. The pressure along the field stays much larger than either transverse pressure, even at the least favorable impulse.

These statements concern comoving energy and a fixed field axis. They require collisionless motion with unchanged transverse momenta, retained incoming particles and nonnegative additional populations. The pressure bounds concern particles alone. They do not apply to a coherent quantum stress tensor or to a spatial average over different field directions.

## A lower bound that holds for any longitudinal impulse

Read the [incoming cohorts](extract.py) as birth potentials $A_i$, birth fields $y_i>0$ and weights $w_i$ counting both charges. Write $A$ for the current potential, $m=\mu\alpha$ for the comoving mass and $t$ for squared transverse momentum, with mean $y_i/\pi$ at birth. In the [Cloud 8 convention](https://doi.org/10.5281/zenodo.25137494), a member of cohort $i$ has energy $\omega=\sqrt{(A-A_i)^2+m^2+t}$. Thus

$$
D\ge D_{\rm old}\ge\sum_i w_i |A-A_i|\ge F=\sum_i w_i |A_{\rm med}-A_i|.
$$

The slope of the absolute-value sum changes from negative to positive at a weighted median. This minimizes the lower bound. The actual energy minimum need not occur there. At the first zero, denoted by $*$, concavity of the square root gives an upper bound $U_*$ on $D_*$ by replacing $t$ with its mean in every cohort. The energy equation is $D-D_*=W_{\rm el}+\int M\,d\alpha$, where $W_{\rm el}$ includes creation work and $M\ge0$. For nonincreasing radius,

$$
- W_{\rm el}/D_*\le 1-F/U_* .
$$

This limits **net** return from the first zero. Several separate periods of negative work could add to a larger amount if positive work intervenes.

| Pulse | Weighted median | Energy floor $F$ | $U_*$ | Upper bound on net return |
|---|---:|---:|---:|---:|
| 0 | 716.76544 | .0002839457 | .0024359217 | 88.3434% |
| 1 | 717.66467 | .0002837778 | .0024684838 | 88.5040% |

## A pressure bound from the spread in birth times

Let $Q=P_L-P_T$, where $P_T$ is the average of the two transverse pressures. A particle contributes $(m^2+3t/2)/\omega$ to $D-Q$. At fixed distance $d=|A-A_i|$ this expression increases with $m^2$ and is increasing and concave in $t$. For any upper bound $Y$ on the cohort means and $m\le m_*$, the mean contribution is at most

$$
h_Y(d)=\frac{m_*^2+3Y/2}{\sqrt{b^2+d^2}},\qquad b^2=m_*^2+Y.
$$

Use $Y=\max_i y_i/\pi$. Sort the potentials and define $P=\sum_i w_i$, $w=\max_i w_i$ and $L=\max_i (w_i+w_{i+1})/[2(A_{i+1}-A_i)]$. In any interval of radius $r$, summing the adjacent inequalities counts each interior weight and half of each endpoint weight. The enclosed weight is at most $\min(P,w+2Lr)$. Since $h_Y$ decreases, the largest possible integral under this constraint places weight $w$ at zero distance and then $2L$ per unit distance until exhausted. Integrating gives

$$
D_{\rm old}-Q_{\rm old}\le B_o=(m_*^2+3Y/2)
\left[\frac{w}{b}+2L\operatorname{asinh}\!\left(\frac{P-w}{2Lb}\right)\right].
$$

In both populations $B_o/F<0.000075$. Hence **$Q_{\rm old}/D_{\rm old}>0.999925$** for every impulse. This still holds if the electric field changes sign repeatedly while these same populations survive and $m\le m_*$.

## Adding pairs on one negative passage

Assume $|y|\le V=.029$, $.999\le\alpha\le\alpha_*$, a monotone decrease of $A$ by at most 800 and midpoint cells of potential width at most $.8$. The [local source](return.cpp) adds at most

$$
\rho=\frac{.303^2 V}{2\pi^3}\exp[-\pi(.999\mu)^2/V]
$$

units of weight per unit potential. The dephased correction multiplies the dilute weights by $1-2f_1$ with $0\le f_1<.00033$ on the input grid and its linear field interpolation. Bound the entire positive integrand by the dilute one **before** using its mean $Y=V/\pi$. At any reading the new cohorts occupy one side of the current potential. Their deficit obeys

$$
D_{\rm new}-Q_{\rm new}\le B_n=\rho(m_*^2+3Y/2)
\left[\operatorname{asinh}(800/b)+.8/b\right].
$$

The first term integrates $h_Y$ over the occupied side. For midpoint cells the excess over the integral is at most the largest cell width times the total drop of $h_Y$, bounded by $.8 h_Y(0)$. The same mean argument covers positive transverse quadratures integrating constants and the first moment exactly. Thus **$Q/D\ge 1-(B_o+B_n)/F>0.99990$** in both cases under these conditions. These bounds allow the current to vanish while the particles remain strongly directed.

## How much energy must collisions redistribute?

Take $|Q|/D\le .10$ as an illustrative target. At one instant the pressure difference per unit particle energy lies in $[-1/2,1]$. Changing a fraction $f$ of the energy at fixed total energy reduces $Q/D$ by at most $f$ for isotropic replacement or $3f/2$ for arbitrary redirection. Even the weaker Cloud 8 inequality $Q\ge D-3C_b/2$ at the first zero requires **over 89.93%** for isotropic replacement or **over 59.95%** for arbitrary redirection. Here $C_b$ is the total energy spent at birth.

A different bound works for collisions at several times while energy returns. For each particle set $r=\sqrt{m^2+t}$. Its contribution to $D-Q$ never exceeds $r+t/(2r)$, which cannot increase during collisionless longitudinal motion and contraction. This ceiling is at most $3\omega/2$ at birth or just after a collision. For energy-conserving collisions let $U$ sum the incoming energies of all participants at each collision in the same comoving units, counting repeats. Summing the ceilings over surviving particles, using each last collision or birth, gives

$$
D-Q\le\tfrac32(C_b+U),\qquad
\frac{U}{D}\ge .60-\frac{C_b}{D}\quad\text{if }|Q|/D\le .10 .
$$

Use all births through the reading and the **remaining** energy $D$. For example, if at least 15% of $D_*$ remains and cumulative birth energy is at most $.0006D_*$, at least $.596D$ must have participated. This is a necessary energy exposure for the stated collision model. It gives neither the number of collisions nor a sufficient condition for thermal equilibrium.

Run `python -I -B pressure.py` next to the two birth arrays and zero records. The [script](pressure.py) checks the displayed inequalities with interval arithmetic on the supplied numeric inputs. [Values](pressure.json) are rounded for display. The bounds do not certify the accuracy of the input populations or the field history. The magnitude and width conditions for the negative passage must be checked separately.
