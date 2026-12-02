# A fixed source at the outer tube and a moving shell

The source is a prescribed incoming field at a tube a proper distance 0.002 from the shell. The tube clock and its areal radius evolve. Holding the pulse fixed means giving it the same field amplitude and shape as a function of **tube proper time** in each comparison for a given launch. The energy that the source radiates can therefore change with the tube area. This recovers a physical boundary condition used before particles first formed. [Earlier source and shell calculation](../../HDBLAST_AXIAL_ENERGY_ORIGIN_20261202/launch/)

We reran each original charged-fluid solution up to first particle formation. At the last stored state with zero charged rest content we copied the inward field, outward field and vector potential at every radial node for each of the three modeled Maxwell coefficients. The tube clock and the original radial metric were saved separately. Initial radiation already traveling in the collar is part of the calculation. A stronger early pulse shifted formation late enough that **all three external sources were off throughout its post-formation interval**, while fields were still present in the collar. In the original launch a compact transverse pulse still crossed the tube after formation. In its proper time this pulse has support from 6.2516 to 6.2576. [Initial-state recorder](birth.py) · [Registered tube profiles](../../HDBLAST_POLARIZATION_20261121/fields/waveforms.hpp)

## Geometry and field equations

Use the Gaussian-normal line element

$$
ds^2=-N(t,x)^2dt^2+dx^2+r(t,x)^2 d\Omega_3^2 .
$$

Here $x=0$ marks the shell, $x=d$ marks the source tube, $u=r_t/N$, and $t$ measures proper time on the shell. The boundary data from the homogeneous shell of density $e$ and mean pressure $p$ are

$$
(r,r_x,u,N,N_x)_{x=0}=(a,-a(1+e),aH,1,-1+2e+3p).
$$

Write $I_m,O_m,U_m$ for the inward and outward characteristics and potential of each of the three coexact modes with wave number 2. Set $E_m=I_m+O_m$, $Z_m=I_m-O_m$, and $B_m=2U_m/r^2$. Let $M=r^2(1+r^2+u^2-r_x^2)$ be the local mass. At each Runge–Kutta stage we integrate the radial constraints outward:

$$
\begin{aligned}
r_{xx}&=r+M/r^3-r\sum_m(E_m^2+Z_m^2+B_m^2),\\
u_x&=-2r\sum_m E_m Z_m,\\
N_{xx}&=N\big[1-3M/r^4+\sum_m(5B_m^2-Z_m^2+E_m^2)\big].
\end{aligned}
$$

The three field coefficients source the scalar, angularly averaged geometry. Mode orientations and inhomogeneous or anisotropic metric perturbations would require additional Einstein equations. In the original parent only the axial field sourced the geometry. An axial-only control recovers that convention.

With $G=Nr_x/r$ and $h=Nu/r$, each mode satisfies

$$
\begin{aligned}
(\partial_t-N\partial_x)I&=[N_x+3(G-h)/2]I-(G+h)O/2-2NU/r^3,\\
(\partial_t+N\partial_x)O&=(G-h)I/2+[-N_x-3(G+h)/2]O-2NU/r^3,\\
U_t&=Nr(I+O).
\end{aligned}
$$

The inner boundary sets $O=E_{\rm shell}-I$. At the outer boundary the prescribed $I$ depends on $\tau_d$ with $d\tau_d/dt=N(t,d)$. Each source radiates proper energy $2\int r(t,d)^3 I_m^2\,d\tau_d$ per common spatial angular-volume factor. Outgoing radiation can leave the domain. A finite domain plus this radiation condition defines the experiment. [C++ radial constraints and Maxwell integration](collar.cpp) · [Python interface](propagate.py)

## Independent control with the original fluid

The radial solver uses cubic Gauss–Lobatto elements with an upwind interface flux. It integrates the fields and source clock by fourth-order Runge–Kutta and reconstructs the constraints radially with fourth-order Runge–Kutta. Geometry prescribed from the earlier calculation gives a separate control. Across all six initial states, the new solver with the original wall electric field, original wall stress and axial bulk gravity reconstructed each of the three incident coefficients within $4.6\times10^{-6}$ of its own peak amplitude relative to the parent on the same grid. The four-dimensional shell histories used to impose field and matter data were linearly interpolated in time. Below are further controls for this reconstruction. [Control procedure](controls.py) · [All measured errors and wave energies](results.json)

| Finest-grid control | Original | 0.1% stronger |
|---|---:|---:|
| Source time at first formation | 6.23649 | 9.94228 |
| Energy emitted at the tube after formation | 0.000781729 | 0 |
| Local incident shell fluence, $2\int\sum_m I_m^2 dt$ | $7.06708\times10^{-7}$ | $2.27996\times10^{-9}$ |
| Maximum absolute error in source clock | $1.0\times10^{-10}$ | $1.2\times10^{-10}$ |
| Outer mass transport residual divided by peak accumulated transfer | $4.4\times10^{-7}$ | $1.2\times10^{-8}$ |

The mass test compares $M(t,d)-M(0,d)$ to the time-integrated radial flux and work at the source. The largest absolute discrepancy in any of the five reconstructed metric coefficients over all matched samples was below $6.7\times10^{-10}$. When the original coarse spatial grid was doubled with the same fluid wall data, the compact transverse waveform shifted by $0.0501\%$ of its peak, despite small time-integration error. Comparisons of small changes use matched spatial grids. The emitted boundary energy and the local incident shell fluence use different measures and enter different energy balances.

## Controlled change to the emitter after formation

For the stronger history, the timing experiment adds a second transverse pulse to the existing radial fields. Its start is specified in tube proper time after the original registered emissions have finished. Write $T=0.006$ and $0<v=(\tau_d-\tau_{\rm start})/T<1$. The additional inward coefficient is $A\sqrt{8/(3T)}\sin^2(\pi v)$ on this interval and zero outside. Its center is $\tau_{\rm start}+0.003$ and its squared field integrates to $A^2$ in emitter proper time. To compare pulses at fixed physical emitted energy we evaluate $2\int r_d^3 I^2 d\tau_d$ with the calculated tube radius, so the scale $A$ can differ between launch times. The original-source runs use their registered waveform. [Controlled timing experiment](../timing/)
