# Two moving boundaries in five-dimensional gravity

[Study](README.md) · [Surface action](material.md) · [Symbolic check](junction.py) · [Solver](source.py) · [Independent formulation](alternate.py)

Use $G_{ab}-6g_{ab}=6T_{ab}$, AdS length and light speed one. All states below are classical. There are two identical gaps at the expanding receiver, each supplied by a separate spherical emitter with an empty AdS core. Work per unit solid angle unless a density per proper area is specified. Use $u$ for outgoing null time equal to emitter proper time. The [earlier radial equations](../HDBLAST_FIRST_RECOIL_20261227/nonlinear/README.md) for a massless scalar extend to two copies by summing squares and products. Write
$$
 ds^2=-a^2h\,du^2-2a\,du\,dr+r^2d\Omega_3^2,\qquad
 h=1+r^2-m/r^2,\quad H=ah,\quad q=\psi_r .
$$
Here $m$ is the gravitational mass parameter. With $\lambda=63$ and two radial amplitudes, the equations are
$$
 a_r/a=2r|q|^2,\quad m_r=2r^3(h|q|^2+\lambda |\psi|^2/r^2),\quad
 m_u=4r^3(hq-\psi_u/a)\cdot\psi_u,
$$
$$
 2 q_u=Hq_r+(H_r+3H/r)q-3\psi_u/r-a\lambda\psi/r^2,\quad
 H_r=a(2r+2m/r^3-2\lambda |\psi|^2/r).
$$
A subscript $u$ holds radius fixed. Start at $m=8$, $\psi=q=0$, source radius $s=1.8$, source speed $y=0$, receiver radius $R=2$ and surface radiation density $\rho=0$. Use only the regular expanding branch outside trapped regions. The scalar has a material boundary at the emitter. It does not continue into the vacuum core.

## Moving emitter

Put $A=\sqrt{1+s^2+y^2}$ and $b=A-2s\Sigma> |y|$. The angular junction and choice of clock set $m_s=s^2(A^2-b^2)$, $a_s=1/(b+y)$, $H_s=b-y$. With outward normal $(-1,b)$ and velocity $(1,y)$, define
$$
 W=\psi(u,s),\qquad v=W'=F+(b+y)q_s,\quad F=-\partial_W U,
 \qquad J=v\cdot F,\qquad P=(|F|^2+|v|^2-\lambda |W|^2/s^2)/2 .
$$
The prime here is a total derivative in $u$. The action gives $\chi''=-3y\chi'/s-U_\chi$ and $(s^3Q)'=-s^3 W\times F$. The exterior normal acceleration from the Einstein constraints is $(y'+s+m_s/s^3+2sP)/b$. Subtract $(y'+s)/A$ and set the jump to $4\Sigma+6p$. Thus
$$
 s'=y,\quad y'=A[(3bp/s-P)/\Sigma-2\Sigma]-s,\quad
 \Sigma'=-J-3y(\Sigma+p)/s,\quad m_s'=-4s^3(bJ+yP).
$$
These equations remain regular at $y=0$ for positive $\Sigma$. The action supplies $p$ and $\Sigma$. The last two equations serve as checks in the main solver. Energy loss, surface work and mass loss have distinct weights. At rest with $y'=0$ this gives the [earlier pressure requirement](../HDBLAST_JOINT_EMISSION_20261219/junction_check.md). For radial null matter $P=J$ it gives the [moving Vaidya equation](../HDBLAST_EMITTER_LAUNCH_20261218/motion.md).

## Expanding receiver

Take constant tension plus potential $9/8$ and assign all net absorbed energy to radiation with pressure $\rho/3$. This is a stipulated dissipative boundary. Use $\sigma=9/8+\rho$, receiver proper time $\tau$, $k=d\log R/d\tau>0$ and
$$
 k^2=\sigma^2-1-1/R^2+m_R/R^4,\quad C=\tau'=a_R R(\sigma+k),\quad R'=CRk .
$$
The normal from either interior is $\nu=(-1/C,R\sigma)$ and the velocity is $U_R=(1/C,Rk)$. Impose, on each face,
$$
 S=(U_R-\nu)\psi=(2\psi_u-Hq)_R/C,\quad (U_R+\nu)\psi=R(\sigma+k)q_R=\eta S.
$$
The signed amplitude $\eta$ fixes the fraction $\eta^2$ of the outward characteristic power sent back at the wall. This differs from the fraction of total launched energy returning to the source. Bulk scattering can return a signal even at $\eta=0$. The flux and pressure on a single face are
$$
 J_R=(1-\eta^2)|S|^2/4,\quad P_R=(1+\eta^2)|S|^2/4-\lambda|\psi_R|^2/(2R^2).
$$
Use both faces for heating. Differentiating the angular junction and evaluating the mass constraints give independent comparisons
$$
 \rho'=2CJ_R-4Ck\rho,\quad
 k'=C(1/R^2-2m_R/R^4-4\sigma\rho-2P_R),\qquad
 m_R'=-4CR^4(\sigma J_R+kP_R).
$$
Hence $R^3\rho=\int 2CR^3J_R\,du-\int R^2\rho R'\,du$. No additional energy is assigned to the absorbing device. For the reference calculation to age 0.52, deposited energy 0.302435 less expansion work 0.114343 leaves 0.188092 in this component. All three are local model energies per solid angle. An equilibrium temperature cannot be inferred from them without additional physics.

## Where the internal charge goes

For one gap take the $SO(2)$ current $j^a=-\psi\times\nabla^a\psi$ after angular averaging. Direct substitution gives
$$
 \partial_u(r^3\psi\times q)=\partial_r[r^3\psi\times(Hq-\psi_u)] .
$$
With initially zero total charge, the check on each side is
$$
 s^3 Q+\int_s^R r^3\psi\times q\,dr+
 \int_0^u C R^3\psi_R\times[(1-\eta)S/2] \,du=0 .
$$
The final integral counts charge transferred into the wall from **one** face. It does not prescribe a wall charge capacity. A consistent symmetric option is to conjugate the second copy pair across the wall (reverse the second field and phase on the other side). The two contributions then cancel in total with identical stress and heating. The wall must still mediate the exchange. With the same sign on both sides it would have to store twice the integral or discharge it. A microscopic wall action and the costs of either option remain open.

## Comparing different response laws

The clock table is fitted with zero imposed return. Keep it fixed and change only $\eta$ from 0 to +0.05. We compare at equal **emitter proper age** for the inner radius and equal **receiver radius** for radiation. If $X_\eta$ is a quantity for one material, use $\Delta s=s_{.05}(.52)-s_0(.52)$ and $100[\rho_{.05}(4.5)/\rho_0(4.5)-1]$. The second number is a percentage. These are diagnostics chosen in a numerical investigation. The curves cross and the sign can depend on the chosen section.

| Source curvature coefficient | Change in source radius | Density change at 4.5 | Deposited energy by age 0.52 with reflection |
|---:|---:|---:|---:|
| 0 | +0.00020823 | +0.31446% | 0.301158 |
| 200 | −0.00003384 | −0.03490% | 0.301686 |

The two applications of the junction conditions compare physical quantities in the model. Neither is an astronomical measurement. More energy deposited by the end need not imply greater density at an earlier radius. Time of arrival and expansion work both matter.
