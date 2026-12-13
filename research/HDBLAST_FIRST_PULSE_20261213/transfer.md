# What actually takes energy from the scalar?

**At the first crossing of the drive threshold, the net work of the scalar on the wave sector is positive.** A second result concerns the charged field. Even after allowing for the changing mass and the initial occupation, the cumulative electric work computed with the raw current must be positive on average near that crossing. The numerical size of this second statement depends on the definition of the current. It gives no positive bound on irreversible heating.

Use the [relative-energy assumptions](relative.md). The [crossing window](window.md) defines $\tau$ by $W(\tau)=10^{-7}$, with $W=\int|g||x|\,d\eta$, and gives
$$
 8.74\times10^{-16}<P_s(\tau)=\int_0^\tau g x\cdot y\,d\eta<5.401\times10^{-15}.
$$
The ordinary electric energy there exceeds $0.14P_s(\tau)$. This is a comparison to the scalar work in comoving units. The available energy of the scalar is much larger.

## 1. A bound on mass work before the crossing

In the notation of [the relative calculation](relative.md), $\Delta=C-N=G+S$. The triangle inequality in the combined energy norm gives, up to and including the crossing,
$$
 \sqrt{2Q_+}\le L+\sqrt2\|\sqrt\omega\,S\|_2+|x|
 \le 1.05(10^{-7}+10^{-21})+\sqrt2(.35)10^{-11}+1.52\times10^{-10}.
$$
Here $Q_+=D+(|x|^2+(1-Z_E)|y|^2)/2$, and $D$ includes all momenta in the run. Thus $\sup Q_+<5.6\times10^{-15}$. The integrated [mass-work estimate](masswork.md) with this maximum gives
$$
 D(0)+\int_0^s \alpha' M\,d\eta<1.07\times10^{-18}
 \qquad (0\le s\le\tau).
$$
This estimates the largest possible positive contribution of the changing mass to the raw excitation. The mass work need not be positive.

## 2. Measuring cumulative electric work on each window

Define $J_E(s)=\int_0^s y\cdot\mathcal J\,d\eta$ with the raw current. The [exact identity](../HDBLAST_INITIAL_STATE_20261213/current.md) gives $J_E(s)=D(s)-D(0)-\int_0^s \alpha' M\,d\eta$. On **every** window of length 20 contained in $[\tau-600,\tau]$ the same modal projection exceeds $3.25\times10^{-8}$. This gives 30 disjoint windows, ignoring shared endpoints. In the final window it exceeds $3.8\times10^{-8}$.

Apply [the excitation test](low.md) with the two projection floors. A bar denotes an average of the quantity over the window. The columns are overlapping tests and cannot be added.

| Window of length 20 | $\overline D_{|p|\le1}$ exceeds | $\overline J_E$ exceeds | $\overline J_E/P_s(\tau)$ exceeds |
|---|---:|---:|---:|
| Anywhere in the last 600 | $6.27\times10^{-19}$ | $1.16\times10^{-17}$ | 0.21% |
| Final 20 | $8.57\times10^{-19}$ | $1.63\times10^{-17}$ | 0.30% |

For the last two columns use the lower bound $\overline D\ge\overline D_{|p|\le4\times10^6}>.01207 E_*^2$ with the appropriate $E_*$. The result averages work **from contact up to the varying endpoint**. It does not give the work newly delivered during a window, a monotone current or a surviving particle yield.

With any of the stated constant electric subtractions the work on this same solution is
$$
 \widetilde J_E(s)=J_E(s)-Z_E|y(s)|^2/2 .
$$
A reversible polarization contribution can be large enough to matter here. The lower bounds for $J_E$ do not fix the sign of $\widetilde J_E$. Changing the equations by allowing $Z_E$ to vary would also change the energy balance, as illustrated by the [moving-mass test](moving.md).

## 3. Why an instantaneous count can be misleading

As a diagnostic only, evaluate the [local constant-field number law](https://github.com/maldonado-research/HDblast/blob/a61bc8e8b6e4404095de6a3df7db4d2bf9553bb3/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md) on this same early field. At every site $|Y|<4\times10^{-7}$ through $\tau$, $m>.28$. The local number produced per unit conformal time would be
$$
 \frac{q^2}{2\pi^3}|Y|^2\exp(-\pi m^2/|Y|).
$$
Its integral through the crossing is below $10^{-260000}$ in model units by bounding the exponent and the prefactor separately. The instantaneous low-momentum number in the quantum calculation can be much larger. The local formula estimates new particles. An instantaneous projection onto positive energy levels during the drive also sees reversible distortion of the vacuum. No ratio between these two numbers measures the error in the **outgoing** particle count. A [completed pulse with vacuum endpoints](../HDBLAST_AFTER_CONTACT_20261213/short.md) allows a different comparison.

## 4. How much could this matter for the shell?

At $\tau$, $g>1$ from the [time bins](window.md), so $u^2/2>.00378$ in shell density units. Using $\epsilon Q_+/\alpha^4$ for the positive auxiliary density, the absolute modified density is below $1.13\times10^{-39}$ and hence below $3\times10^{-37}$ of scalar kinetic density. This includes the small gravitational shift bounded in [the shell proof](../HDBLAST_INITIAL_STATE_20261213/logshell.md).

Over the longer interval $300000\le s=\lambda t_{\rm proper}\le .002\lambda$, the separate [global density caps](masswork.md) and $u>.118$ bound that fraction by **$1.33\times10^{-17}$ for either placement** and **$1.24\times10^{-20}$ for separated maxima**. These are instantaneous ratios in the stated sector, with a different clock from $\eta$. The [arithmetic checker](transfer.py) verifies all conversions.

A measurable transfer inside the equations is compatible with a negligible effect on the total shell energy. These two modes with this seed cannot dominate the energy budget over that late interval. More modes, other matter channels, a different incident history or longer evolution require separate analysis.
