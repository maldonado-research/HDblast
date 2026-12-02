# How late could the axial pulse arrive at the shell?

Take the recorded shell radius and the coefficient coupling the axial field to the shell through the first charged-particle births. Start the axial field at zero. We allow any real-valued incoming wave at the shell and give it the full **1.95224 units** of gross inward axial energy measured in this history. A direct calculation of the best possible waveform on this background places its latest onset near shell time **5.16186** if the target is **499.67055** units of stored axial energy by time **6.25163**. An independent analytic inequality excludes all arrivals beginning at 5.303 or later on the interpolated history. The earlier benchmark supplies the storage target. [Numerical calculations](reach.json) · [Target and energy budgets](../../HDBLAST_PULSE_MEMORY_20261201/energy_ceiling.json)

“Arrive at the shell” refers to the incoming field at the shell boundary. Reflected waves can propagate in the surrounding space and contribute to this incident field on subsequent passages. The time and energy of an event at the outer source require propagation through that space. Changing the incident waveform can also change the shell background. This calculation treats the recorded radius and coefficient as given, even when an ideal input takes a different shape from the simulated one.

## Exact optimization problem at the shell

In proper shell time $t$, let $a>0$ be the radius, $K>0$ the field coefficient, $X$ and $B$ the axial electric and magnetic fields, and $I$ the inward characteristic. Put $K_b=K(t_b)$, with $t_b$ the last instant before the first charged births. The displacement and magnetic flux give the coordinates

$$
x=\frac{a^2}{\sqrt{2}}\begin{pmatrix}K X/\sqrt{K_b}\\ \sqrt{K_b} B\end{pmatrix},
\qquad u=\sqrt{2}\,a^2 I .
$$

Then $\|x(t_b)\|^2$ is the final axial field energy and $\int u^2dt$ is the gross wall-incident energy. At earlier times the two coordinates use the same fixed $K_b$. Before births there is no charged current, and the parent equations for the axial mode of curl magnitude 2 give

$$
\dot{x}=A(t)x+b u,\quad
A=\begin{pmatrix}-2/K & -2K/(aK_b) \\ 2K_b/(aK)& 0\end{pmatrix},\quad
b=\begin{pmatrix}2/\sqrt{K_b}\\0\end{pmatrix}.
$$

Write $h(t)=\Phi(t_b,t)b$, where $\Phi$ propagates the homogeneous equation, and $W_s=\int_s^{t_b} h(t)h(t)^Tdt$. For a wall field initially zero at the chosen start $s$, $x(t_b)=\int_s^{t_b}h(t)u(t)dt$. Maximizing the final energy over input shapes with budget $E$ gives $E\lambda_{\max}(W_s)$. For a specified two-component final field $x_*$ and invertible $W_s$, the minimum-energy waveform is $u(t)=h(t)^T W_s^{-1}x_*$ with energy $x_*^T W_s^{-1}x_*$. These follow by projection onto the two endpoint response functions and Cauchy–Schwarz. As the start moves later, the admissible set of inputs shrinks.

Allowing the full interval, the numerical gain is $5.973\times10^5$. The optimal wall input for an arbitrary final direction meeting the target would use about **0.000837** units. A waveform chosen to match both components of the actual 613.388-unit final state would use about **0.001027** units. The large gain is conditional on the substantial energy exchange with the prescribed changing coefficient. The signed, freely shaped wall inputs in this optimization would have to be derived from an actual source and shell evolution to serve as physical alternatives.

## A bound that holds for every waveform

For an independent inequality define the instantaneous energy coordinates $y=(a^2\sqrt{K/2}\,X,a^2\sqrt{K/2}\,B)$. Then $\|y(t)\|^2=U(t)$ is the instantaneous stored energy. In these coordinates the source-free terms consist of a skew-symmetric rotation, damping on the electric component and the diagonal term $\tfrac12(d\ln K/dt)\,\mathrm{diag}(-1,1)$. The driven norm therefore obeys

$$
\frac{d}{dt}\|y\|\ \le\ \tfrac12|d\ln K/dt|\,\|y\|+\frac{2}{\sqrt K}|u|
$$

with the right derivative understood at zero. Define $V(s,t_b)=\int_s^{t_b}|d\ln K|$. Integrating the norm inequality and applying Cauchy–Schwarz bounds the energy gain by $4\int_s^{t_b}e^{V(r,t_b)}dr/K(r)$. Independently, the complete energy balance gives $\dot U\le u^2+|d\ln K/dt|U$ by dropping the nonnegative reflected-wave power. Together these imply

$$
\frac{U(t_b)}{E}\le\min\left(e^{V(s,t_b)},\ 4\int_s^{t_b}\frac{e^{V(r,t_b)}}{K(r)}dr\right)
$$

for zero initial field. For positive $K$ linear on each native time interval, the integral term contributed by interval $i$ equals $4\Delta t_i e^{V(t_{i+1},t_b)}/\min(K_i,K_{i+1})$. We evaluate the input budget by four-point Gaussian quadrature, exact to roundoff for the degree-six interpolation polynomial $a^4 I^2$. The upper bound on storage is below 437 units for all onsets at 5.303 or later, even allowing the entire measured inward budget in the shorter window.

After $K$ first attains its maximum of 3400.04 at 5.36007 it never increases before birth. The integral gain bound then reduces to $4(t_b-s)/K_b$. Starting at that first maximum limits storage to **2.7411 units** with the original inward budget. Once $K$ reaches its final constant value at 6.24765, passivity on a constant-coefficient interval gives the tighter gain bound $1-e^{-4(t_b-s)/K_b}$ and caps the endpoint energy at **0.01218**. [Constant-coefficient proof](../../HDBLAST_PULSE_MEMORY_20261201/field_bound/)

## Numerical checks

The midpoint integrator operates on every recorded radial time interval and again after halving the interval. For each discrete system we form the exact input-to-endpoint columns by backing up the homogeneous matrices, sum the Gramian, and check an optimized waveform by propagating it forward. Evaluating the actual input against the backward response also recovers the recorded endpoint field within $2\times10^{-8}$ of its amplitude on both grids. The latest onset changes by less than one native step under refinement. The numerical time 5.16186 describes the optimized fixed-background calculation. The analytic exclusion at 5.303 uses only the input budget and the coefficient history. [Replay code](solve.py)
