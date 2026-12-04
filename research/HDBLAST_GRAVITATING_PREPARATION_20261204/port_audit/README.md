# Independent null-coordinate check of emission and recoil

The input is the actual opening state of the gravitating preparation from the independent Hamiltonian solver. The three source modes use radius-rescaled canonical displacements and momenta. Their intrinsic energy quadratures are $C_i,P_i$, with $U_i=U_0(C_i^2+P_i^2)$ per copy. In shell proper time the sum current is $j=g_1P_1+g_2P_2$. The two high modes radiate, the slow mode stays closed, and the prescribed receiving bulk sends no waves back. The combined local power density is $F=\kappa U_0 b^2j^2/a^3$. A quintic turns the port opening $b$ from zero to one over the first fast-mode period. The endpoint is eight fast periods after the common-current zero.

## Independent gravitational variables

Define $z=1+e-H$. Replacing the expansion rate $H$ and bulk mass $\mu$ by $z$ gives

$$
H=1+e-z,\qquad
\frac{\mu}{a^4}=(z-1)^2+a^{-2}-2ez,\qquad
\dot z=2+a^{-2}+2z^2-(4+e-3p)z .
$$

The last equation follows by subtracting $\dot H$ from $\dot e$. The outgoing flux lowers both rates by the same $F$ and cancels from $\dot z$. The matter equations still include the energy that the ports remove. Direct integration checks the recovered bulk mass and expansion rate against

$$
\mu-\mu_0=\int 2a^4 z F\,d\tau,\qquad
H-H_0=\int\!\left[a^{-2}-3(1+e)(e+p)-2\mu/a^4\right]d\tau-\int F\,d\tau .
$$

Reported extrema use 512 fixed intervals per fast period; marginal spheres use dense-output roots. The two independent source terms in the comoving energy ledger are emitted energy $\int a^3F\,d\tau$ and pressure work $\int3a^3Hp\,d\tau$. Including both verifies the change in $\kappa\sum U_i$. At a fixed-radius instantaneous transfer of density $d$, the null-flux part preserves $z$ and yields $H_+=H_--d$ and $\Delta\mu=2a^4z d$. Holding $H$ fixed in a mathematical comparison would produce a mass increment differing by $a^4d(d-2H_-)$ (null increment minus fixed-$H$ increment). For a finite opening the expansion and pressure terms must be integrated.

## What survives the change of solver

Twenty forward cases cover both source counts, both initial bulk masses, expanding and contracting starts, and both donor preparations. Four of the cases start at zero expansion with zero initial bulk mass and the radius fixed by the constraint. Those four remain outside the marginal-sphere threshold and finish contracting. Each reproduces the emitted energy, recoil, final radius and mass, and transported slow energy. The maximum difference in $\mu$ is $1.5\times10^{-10}$, in $H$ it is $7.8\times10^{-12}$, and in per-copy slow energy it is $8.8\times10^{-14}$. A closed-port control reproduces zero emitted power and constant mass.

For each of the two contracting, two-copy, $\mu_0=4$ preparations, the local bulk metric function $f=1+a^2-\mu/a^2$ crosses zero. Relative to opening, the center crossing time is 0.00376462 and the offset time is 0.00376152. At each event the inward areal rate per radius is $H-(1+e)<0$, the initially outward rate $H+(1+e)$ reaches zero and then becomes negative. This locates a marginal symmetry sphere and then a trapped sphere on the modeled bulk side. The variable $z$ stays positive through the transition. A global event horizon or a complete future spacetime would require additional information.

The audit also restarts each of the four eight-period inverse solutions from its quoted initial radius, expansion and mass, recomputes the charge and coast, and emits using the null-coordinate equations. The target is a shell momentarily at rest at radius two. The result records the residual mass, acceleration and initial mass sign. The mass parameter, local shell radiation and source energy are different physical quantities. This emitter has no zero-state creation, angular modes or returning radiation.

Run `python -I -B port_audit/check.py --opening independent/results.json --primary port/results.json --inverse inverse/results.json --output port_audit/results.json` from the study directory.
