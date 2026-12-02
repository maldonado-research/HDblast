# A return wave with a known sign and amplitude

The radial solver evolves inward and outward electric wave amplitudes, $I$ and $O$. Its shell boundary prescribes $E=I+O$. A sign or normalization error at that boundary could affect every particle calculation. Here an exactly solvable limit gives an independent prediction for the returning amplitude in the same convention. [Test and numerical results](results.json) · [Solver](../../HDBLAST_AXIAL_CURRENT_20261121/return/collar.cpp)

Use a stationary collar of constant radius $r=0.4$ and unit lapse. All initial perturbations vanish. This is a mathematical test geometry. With $h=I-O$ and the angular potential $v$, the solver equations in the outward coordinate $x$ reduce to

$$
E_t=h_x-4v/r^3,\qquad h_t=E_x,\qquad v_t=rE.
$$

Consequently $E_{tt}=E_{xx}-4E/r^2$. Give the wall a linear electric ramp $E(0,t)=t/T$ on $0\le t\le T$. On the half-line, the decaying Laplace-space solution has spatial dependence $\exp[-x\sqrt{s^2+4/r^2}]$. The equation for $h$ gives $\widetilde h=\partial_x\widetilde E/s$, so the inward characteristic at the wall is

$$
\widetilde I(0,s)=\tfrac12\left(1-\sqrt{1+4/(r^2s^2)}\right)\widetilde E(0,s).
$$

Here $\widetilde E(0,s)=1/(Ts^2)$ if the ramp continues, and later values of the drive cannot affect earlier output. Expanding the square root and transforming each term back gives

$$
I(0,t)=-\frac{t}{2T}\sum_{k=1}^{\infty}{1/2\choose k}\frac{(2t/r)^{2k}}{(2k+1)!}.
$$

The tested collar has length $0.2$ and propagation speed one. Changing the outer boundary can first affect the shell at time $0.4$. We end at $T=0.3$, after the outgoing wave has reached the tube but before any outer echo can reach the shell. A linear ramp is represented exactly by the solver's piecewise-linear driver. Thirteen terms and seventeen terms gave the same reference curve to the precision checked. The predicted endpoint is $-0.091182548$ for a positive unit wall field. The largest discrepancy over the full trace fell from $2.60\times10^{-5}$ to $5.09\times10^{-8}$ of the peak analytic return as we increased the number of radial elements from four to 32. A second, oppositely signed polarization gave exactly twice the return magnitude. A third, undriven polarization remained zero. [Reproduction script](check.py)
