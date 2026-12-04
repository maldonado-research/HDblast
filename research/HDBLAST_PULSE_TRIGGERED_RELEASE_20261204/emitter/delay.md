# Does a finite travel time change the passive-emitter trigger?

The adjacent-sheet calculation uses the returning field immediately. We gave the waves a finite travel time in **both** directions and kept track of all the electromagnetic energy in flight. At the benchmark depth 0.002 the feedback signal takes 0.00400445 shell time units to make a round trip. The scalar still crosses the barrier and the radiation fraction still reaches half.

Use the eightfold center state, the pure axial coupling $2\times10^5$, $b=0.0003$ and the new homogeneous oscillator with initial proper energy $E=0.0006$ per copy per solid angle, proper frequency $\omega=4$ and coupling $g=2$. Its initial velocity is zero. Start with no new traveling pulses in the gap. For a chosen depth $d$, compute $A=\cosh d-(1+V)\sinh d$ and one-way delay $\delta=\int_0^d dy/[\cosh y-(1+V)\sinh y]$ from the false-vacuum reference collar. The delayed closure uses the fixed clock ratio $d\sigma=A\,dt$, area scale $r=Aa(t)$ and a lossless radial waveguide with this fixed delay. Keeping those relations after potential release is an effective extension. The calculation does not integrate the changing five-dimensional metric and field throughout the collar. [Reference geometry and energy normalization](../source/) · [Implementation](delay.py)

To express all powers in shell time, write $i(t)=Ar^{3/2}I_{\rm tube}(t)=-Ag\sqrt{E/2}\,u(t)$ and $o(t)=a^{3/2}O_{\rm wall}(t)$. The arriving characteristic is $I_{\rm wall}(t)=i(t-\delta)/a(t)^{3/2}$. The returning characteristic reaches the source with $Ar^{3/2}O_{\rm tube}(t)=o(t-\delta)$. The shell evolves the full nonlinear gauge, scalar, radiation and live mass equations. In the source quadratures $x,u$ the delay equations are

$$
 \dot x=A\omega u-Hx/2,\qquad
 \dot u=-A\omega x+Hu/2+g[i(t)+o(t-\delta)]/\sqrt{2E}.
$$

Their pooled source energy in common-clock units is $U_s=2AE(x^2+u^2)$. Define the waveguide inventory

$$
 U_g(t)=2\int_{t-\delta}^t [i(s)^2+o(s)^2],ds,
$$

with both traveling fields zero at negative times. The three cumulative terms are the far-side radiation $F'=2[i(t)+o(t-\delta)]^2$, net receiver flux $C'=2[i(t-\delta)^2-o(t)^2]$ and mechanical source work $W'=2AEH(u^2-x^2)$. Differentiation cancels every prompt and delayed port term and gives **$U_s+U_g+F+C-W=2AE$**. Reflected waves can return energy from the energized wall to the source and the far boundary. The signed $C$ can therefore become negative. All terms are per unit solid angle.

The zero-flight limit crosses the saddle at wall time 0.546537 and reaches the first radiation majority at 1.827385. At depth 0.002 these become **0.550109 and 1.835415**. Runs at depths 0.001 and 0.004 bracket these shifts. In the depth-0.002 run the minimum sampled bulk mass through time 2.2 exceeds 0.274. The scalar release powers a large outward flux: at time 2.2, $C$ is about $-398{,}168$ and $F$ is about $398{,}202$ in the per-solid-angle comoving accounting. Those integrated outgoing energies can exceed the small seed energy because the shell's initial potential also provides energy. [Numerical records](results.json)

We integrate consecutive one-flight intervals, using the preceding intervals' dense trajectories as causal input to the ODE on the current interval. At each interval endpoint the energy identity, nonnegative wave inventory and mass are checked. Before the first crossing the balance error is below $5\times10^{-8}$ of the starting pooled energy. Over the whole run it is below $5\times10^{-9}$ of the combined absolute energy accounts and below 2% of the much smaller initial pooled energy. A factor-ten tighter ODE tolerance at depth 0.002 checks both crossing times and the late net receiver flux. A physical longer-range emitter would also require its own gravitational matching, finite-wavelength propagation and a way to prepare its starting energy and phase.
