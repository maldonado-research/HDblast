# Dirac passages on the two responding pulses

**The endpoint convention matters.** Across 40 selected passages in both spin blocks the largest relative discrepancy with the locally constant field approximation (LCFA) was 11% for instantaneous endpoint states. With the second-order adiabatic endpoint prescription below, it was $2.74\times10^{-6}$ or less. These are finite-interval comparisons on two histories already shaped by the kinetic current. They test one ingredient of the assumed source. They do not determine the total pair yield, the induced current or its effect on the fields independently.

## Histories and modes

The histories are the magnetic starts at contact, with 16,384 source steps and the responding kinetic calculation at its standard particle time step. Denote the electric field in units of $E_0$ by $e=y/\alpha^2$, with $\alpha=a/a_*$. We locate the first electric maximum in each history using the cubic Hermite interpolant in the receiver calculation. They occur near $s=673647.37$ and $666728.94$. Choose ten centers $s_c$, five about each maximum at offsets $-12000,-4000,0,4000,12000$. Here $e_c$ ranges from 0.01998 to 0.03190. Each center defines a different canonical longitudinal momentum.

For each passage use $b=A(s)-A(s_c)$, with $dA/ds=y/\alpha$. Use four transverse momenta $\ell$ fixed by $z=\pi\ell^2/y_c\in\{0,0.5,1,2\}$, and both signs $\sigma=\pm1$. With the same mass $\mu=0.2861189079$ in units of $\Omega_0$, the rescaled free Dirac equation in a homogeneous electric field has two Pauli blocks. The three mutually anticommuting matrices multiplying transverse momentum, mass and longitudinal momentum square to identity. Their product times $i$ commutes with all three. On its two eigenspaces the matrices can be represented by Pauli matrices with opposite orientation. Choosing the sign on the mass matrix gives
$$
 h=(\ell,\sigma\mu\alpha,b),\qquad
 i\,\frac{d\psi}{db}=\frac{h\cdot\boldsymbol{\sigma}_{\rm P}}{y}\psi,
 \qquad \frac{ds}{db}=\frac{\alpha}{y}.
$$
The field here is a prescribed background for the spinors. There is no spatial variation, magnetic force, collision term or spinor feedback in this check. The kinetic source uses the single-spin linear-crossing probability
$$
 F=\exp[-\pi(\ell^2+\mu^2\alpha_c^2)/y_c]
  =\exp[-\pi\mu^2/e_c-z].
$$
This is the infinite linear-sweep result with the coefficients frozen at the crossing. The comparison measures the exit probability $P$ for each specified entry state. The sampled values of $F$ range from $3.48\times10^{-7}$ to $3.16\times10^{-4}$.

## Finite endpoints

Let $w=|h|,\ n=h/w,\ D=[y/(2w)]\,d/db$. A positive Bloch vector transported by the Pauli equation satisfies $D r=n\times r$. Expanding about $n$, matching successive orders in derivatives, and enforcing unit length through second order gives
$$
 r_1=-n\times Dn,\qquad
 r_2=-(I-nn^{\mathsf T})D^2n-\tfrac12|r_1|^2n .
$$
Indeed $n\times r_1=Dn$ and $n\times r_2=Dr_1$. With $b$ derivatives denoted by primes, the perpendicular part of the second term is
$$
 -\left(\frac{y}{2w}\right)^2
 \left[(I-nn^{\mathsf T})\frac{h''}{w}
       +\left(\frac{y'}{y}-3\frac{w'}{w}\right)n'\right].
$$
Normalize each of $n,\ n+r_1,\ n+r_1+r_2$ separately to define the instantaneous, first-order and second-order axes. For each prescription prepare the state on the **negative** axis at $-B_c$ and project onto the **positive** axis at $+B_c$. This is a choice of what counts as an excitation at finite times. The derivatives enter only in the boundary states. Inside the interval we solve the full two-component equation.

| Largest $\lvert P/F-1\rvert$ over both pulses and both blocks | Instantaneous | First order | Second order |
|---|---:|---:|---:|
| $B_c=4$ | 0.11035 | $1.0880\times10^{-4}$ | $2.733\times10^{-6}$ |
| $B_c=6$ | 0.03559 | $2.4081\times10^{-5}$ | $2.401\times10^{-6}$ |
| $B_c=6$, frozen $e,\alpha$ | 0.04730 | $3.4049\times10^{-5}$ | $5.455\times10^{-8}$ |
| $B_c=4$, half kinetic step | 0.11041 | $1.0883\times10^{-4}$ | $1.970\times10^{-6}$ |

For the second-order prescription, changing $B_c$ from 4 to 6 changes $P/F$ by at most $6.33\times10^{-7}$. Halving the central kinetic step from 12 to 6 and selecting the same offsets and $z$ about each new peak changes that ratio by at most $8.17\times10^{-7}$. The probabilities themselves change by up to $6.24\times10^{-5}$ in units of the original $F$. Agreement in the ratio therefore overstates the precision of the absolute prediction. The frozen control retains finite entry and exit cuts even though its reference probability is asymptotic.

## Numerical checks and replay

Interpolate $e,\alpha$ separately in $s$ using the emitted values, electric slopes and $d\alpha/ds=\alpha H/\lambda$ as cubic Hermite data. Integrate the product $e\alpha$ piece by piece as a polynomial to locate both endpoints. Over all emitted knots within 400 units of their centers, the reconstructed potential difference differs from the emitted potential difference by at most $2.46\times10^{-6}$, or $6.16\times10^{-7}$ with the half step. This check anchors the emitted potential at the center by its own cubic Hermite interpolant. The spinors use the integral of $e\alpha$ so that the field and longitudinal momentum obey the same differential relation.

The Python calculation uses SciPy DOP853, with relative tolerance $2\times10^{-12}$ and absolute tolerance $4\times10^{-14}$, evolving the clock and the first column $(u,v)$ of the spin propagator. Traceless Hermitian evolution fixes the second column as $(-v^*,u^*)$. With these tolerances the largest squared-norm defect is below $8\times10^{-11}$ and the reconstructed exit clock differs from the polynomial-inversion result by less than $10^{-9}$ in $s$. Loosening both tolerances by 100 changes $P/F$ by at most $2.71\times10^{-8}$ for the second-order, $B_c=4$ comparison.

Run the following beside run.py, model.cpp and input.json using Python, NumPy, SciPy and a C++17 compiler available as g++.

    python -I -B spin.py

The script compiles in a temporary directory, recomputes the four field histories and compares the 40 rows with spin.json. Each main and wide array has rows in increasing endpoint order and columns for the two signs $(-1,+1)$. The other per-mode controls store the second-order values. The offsets, transverse grid and endpoint tests form an exploratory sample. A calculation of the full quantum current would require incoming-state information, contributions outside these windows and a treatment of vacuum polarization.
