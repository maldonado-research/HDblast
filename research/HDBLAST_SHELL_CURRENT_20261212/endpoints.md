# Can any incoming state fit the earlier energy budget?

**Under the assumptions below, no.** Take the last 1,024 quantum time units before the reference crossing in either passive shell history. Keep its electric field and geometry. Let the charged modes evolve freely in this field for that interval, without a reset. Even allowing the least expensive initial quantum state for each mode, their energy densities at the two ends must add to **more than 30.9**. The old wave and its entire reservoir together have **less than 16.6** on the same comparison. At least one endpoint would require over 1.86 times its budget.

Adding the endpoints is a test of two simultaneous inequalities. It does not measure energy produced over the interval. Preparing a state that avoids excitations at the end can itself cost energy at the beginning.

[The sharper estimate](annuli.md) groups modes by transverse momentum. It raises the bound on the same set to 47.82 and gives more than 68.54 with two additional groups.

## Hypotheses and interpretation

1. Prescribe the incident electric history in a homogeneous local approximation, with the fixed projection and scales of [the shell calculation](patch.md). The one species has charge magnitude $q=.303$, $\mu=m/\Omega\in(.28,.287)$ and two spin blocks. We neglect magnetic deflection, spatial variation, scattering and particle escape. This is an assumption about the physics of a patch. The old wave amplitudes are spatial RMS coefficients. Interpreting them as a homogeneous field whose energy must fit the same mean budget is an additional assumption.
2. Use $s=\Omega L(t-t_*)$, $\alpha=a/a_*$, $v=p\cdot y$, with $p$ fixed along the final electric vector. Energies mean densities multiplied by $\alpha^4/E_0^2$. Let $b$ denote longitudinal kinetic momentum in the comoving units of the patch, so $db/ds=v/\alpha$. Assume continuous, piecewise differentiable histories satisfying
$$
.99999\le\alpha\le1.00001,\quad .98\le v\le1.01,\quad
|dv/db|\le4\times10^{-5},\qquad |d\alpha/db|\le10^{-9}.
$$
The [interpolation test](precursor.md) checks these inequalities and $W+Z<8.3$ at both ends for four cubic histories. These are interpolants of computed data. The proof also covers any other histories within the stated bounds.
3. Let $D=\int_{-1024}^0(v/\alpha)\,ds$. Then $1000<D<1068$. Include the continuum of modes with transverse momentum $0\le l\le.4$ and $b_i=-k$, $b_f=D-k$, $8\le k\le D-8$. This bounded continuum of crossing momenta has finite measure and extends much farther longitudinally than the $|k|\le45$ band in the [restart experiment](patch.md). It is enough to include this subset with the indicated density of states. No ultraviolet limit is taken.
4. Transport each mode unitarily with its time-dependent Dirac Hamiltonian. Count energy above the instantaneous filled negative level and require nonnegative energy for omitted modes. Allow the whole old wave plus reservoir budget at each end, even though the prescribed wave still carries energy. Require that the charged sector fit within this amount, with no extra sector paying its cost. We also give a finite matching variant below.

The test concerns a proposed microscopic interpretation of an earlier **passive** calculation. The original calculation imposed a current and never contained these spinors. We do not splice its early history to the restarted solution as one physical history.

## The least possible energy at two times

For either spin sign, define
$$
h=(l,\pm\mu\alpha,b),\quad \omega=|h|,\quad n=h/\omega,\qquad
i\,d\psi/db=(h\cdot\sigma)\psi/v
$$
with Pauli matrices $\sigma$. This follows from $i\,d\psi/ds=(h\cdot\sigma)\psi/\alpha$. Write the initial one-body correlation matrix as $(cI+R\cdot\sigma)/2$. Its eigenvalues are in $[0,1]$, hence $|R|\le1$. The expectation above the filled negative level is $w=\omega+h\cdot R$. Allowing the whole unit ball includes mixed states, coherent superpositions and unequal particle and hole populations. Even in a correlated initial state, these one-body blocks evolve independently under the prescribed block-diagonal quadratic dynamics.

Use the volume mean in a homogeneous periodic box followed by the momentum continuum limit. The spatial average eliminates interference between distinct momenta. Each principal block of the one-body correlation matrix remains a positive contraction even for a correlated many-body state. The bound does not apply to a pointwise energy density in a general inhomogeneous state.

Let $O$ be the spin rotation from start to end and $P$ the probability that an initially negative level ends positive. Then $n_f\cdot O n_i=1-2P$. Minimization over $R$ gives, with $S=\omega_i+\omega_f$,
$$
\begin{aligned}
\min(w_i+w_f)
&= S-|\omega_i n_i+\omega_f O^T n_f|\\
&= S-\sqrt{S^2-4\omega_i\omega_f P}
 \ \ge\ \frac{2\omega_i\omega_f}{S}P .
\end{aligned}
$$
The extremizing vector points opposite the vector being normed, unless that vector vanishes. This step eliminates the need to pick an incoming vacuum. The probability $P$ is a property of the propagator used to bound all states.

## Uniform transition estimate for a finite crossing

For each mode freeze $\alpha,v$ at $b=0$, using subscript $c$. Rotate the constant transverse part to the first axis. The whole-line Landau–Zener system then has diagonal entries $\pm b/v_c$ and off-diagonal entry $\rho_c/v_c$, where $\rho^2=l^2+\mu^2\alpha^2<.5^2$. Staying on the same diabatic level changes an incoming negative eigenstate to an outgoing positive eigenstate. Its transition **amplitude in modulus** is
$$
\sqrt{P_\infty}=\exp[-\pi\rho_c^2/(2v_c)]>.66 .
$$
This uses the standard [Landau–Zener formula, Sun, Eq. 5](https://arxiv.org/abs/2504.02576). We only use this exactly solvable auxiliary problem. The physical sweep has finite endpoints and a varying slope.

**Central part.** For $|b|\le R_0=8$, compare the two propagators in a common fixed basis. By unitarity, their operator-norm difference is bounded by the integral of the Hamiltonian difference. With $d_v=4\times10^{-5}$ and $d_a=10^{-9}$, this is at most
$$
2\int_0^{R_0}\left[(b+.5)b\,d_v/.98^2+\mu b\,d_a/.98\right]db < .016 .
$$
At either join the actual eigenstate differs from its frozen counterpart, modulo phase, by at most $\mu d_a/2$. Indeed the two unscaled vectors $h$ and $h_c$ differ by at most $\mu d_a R_0$ and the length along their straight interpolation is at least $R_0$ in norm. The eigenstate rotates by half the angle of the unit vector.

**Outer parts.** On either side, choose parallel-transport phases for the instantaneous eigenvectors and remove dynamical phases. The remaining off-diagonal generator has norm $|dn/db|/2$. This follows by differentiating the projector $(1+n\cdot\sigma)/2$. A transported eigenstate therefore stays within $\int |dn/db|\,db/2$ of the target instantaneous eigenstate modulo phase. Use this forward on the incoming side and backward on the outgoing side. For the actual vector,
$$
|dn/db|\le .5/b^2 +\mu d_a/|b| .
$$
Its longitudinal derivative contributes $\rho/\omega^2$, and the mass derivative contributes at most $\mu d_a/\omega$. Each of the two actual tails costs at most $.5/(2R_0)+\mu d_a(1068-R_0)/(2R_0)$. The frozen tails go to infinity with $d_a=0$ and cost at most $.5/(2R_0)$ each. These four errors add to less than $.126$. Arbitrary phases on the incident and tested outgoing vectors leave the transition modulus unchanged.

Combining the central, join and outer errors by the triangle inequality gives
$$
\sqrt P>.66-.016-10^{-8}-.126>.5,\qquad P>1/4 .
$$

## Integrating the lower bound

Since $2xy/(x+y)$ increases in each positive argument, we may replace $\omega_i,\omega_f$ by $k,D-k$. Summing both spins and integrating with the [patch measure](patch.md), the sum of endpoint densities for just this set satisfies
$$
\begin{aligned}
\mathcal E_i+\mathcal E_f
&>\frac{q^2}{2\pi^2}\frac{.4^2}{2}\frac14
 \int_{8}^{D-8}\frac{2k(D-k)}{D}\,dk\\
&=\frac{q^2}{2\pi^2}\frac{.4^2}{8}
 \left(\frac{D^2}{3}-128+\frac{2048}{3D}\right)>30.9 .
\end{aligned}
$$
The bracket increases for $D>16$. Already a **766-unit** subinterval under the same field bounds has $D>750$ and requires a sum above **17.38**, if its endpoints also have the stated budget and its corresponding crossing modes are present. This is a sufficient duration for a conflict. It does not locate the earliest departure. At our scale 1,024 units last about $3.77\times10^{-19}$ seconds.

**One finite subtraction check.** Use the fixed sphere $l^2+b_i^2\le1100^2$ in the initial comoving labels of the patch. It contains the selected modes. If the energy convention also subtracts $\kappa_{1100}v^2/2$ at each end, with [the constant reference coefficient](linear.md), the total correction is less than .02. Indeed $\operatorname{asinh}(1100/\mu)<10$ and $\kappa_{1100}<10q^2/(6\pi^2)$. The lower bound on charged energy still exceeds the budget after subtraction. This check treats one chosen local electric term. It supplies no bound on arbitrary gravitational counterterms, interaction energies or nonlocal subtractions.

[The checker](endpoints.py) uses rational margins for the constants and a cubic lower Taylor bound on the exponential. It separately integrates six finite two-component systems and compares the smallest eigenvalue of the two-time energy operator with the formula above. The tests illustrate the identity. The uniform bound follows from the inequalities.

## Consequence for HDblast

Changing the initial population alone cannot preserve these passive histories within the specified collisionless model. A physical continuation must address the field and charged sector together earlier, or supply a reason to change the assumptions. A finite spatial region, magnetic forces, collisions, a different charged spectrum, additional energy or a current that changes the field can all matter. The argument gives no evidence that an actual primordial shell existed or that it heated successfully.
