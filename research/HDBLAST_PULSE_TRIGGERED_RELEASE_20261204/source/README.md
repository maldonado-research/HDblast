# Can a finite source supply the triggering pulse?

The tested wall input is $I(\tau)=2\times10^{-5}\sin^2(\pi\tau/0.5)$ for $0<\tau<0.5$. Its two-sided incident fluence is $\int2I^2d\tau=1.50\times10^{-10}$ in the parent's normalized shell units. We compare three sources: the measured oscillator already present at radius 120, a fresh timed emitter on a nearby surface, and an early central flash. The late wall simulation uses the specified coherent field. The source experiments below calculate a single-pass transport and energy budget on a reference geometry. [Wall interaction](../transition/) · [Geometric precursor calculation](../../HDBLAST_BULK_CAUSAL_REACH_20261204/launch/)

## Direct propagation from the nearby tube

Retain the parent's positive plateau $V=0.111$ and AdS curvature length one. For this propagation control set the exterior mass, bulk stresses and other shell components to zero. The radius of the resulting de Sitter shell on its expanding branch is

$$
 a(\tau)=a_0\cosh(s\tau)+(\dot a_0/s)\sinh(s\tau),\qquad
 s=\sqrt{V(2+V)},\qquad \dot a_0=\sqrt{s^2a_0^2-1}.
$$

In inward Gaussian-normal distance $y$ the metric is $dy^2+A(y)^2[-d\tau^2+a(\tau)^2d\Omega_3^2]$, with $A(y)=\cosh y-(1+V)\sinh y$. At the original source distance $d=0.002$, set $A_d=A(d)=0.997779999$. This reference reproduces the inherited ratio of tube to wall radius and the tube lapse at the four endpoints within $7\times10^{-12}$. Equality of these two local diagnostics does not reconstruct the bulk field or the source history. [Measured starting states](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json)

A radial signal takes $\delta=\int_0^d dy/A(y)=0.002002224$ of wall proper time. An emitter event with tube radius $r=A_da(\tau-\delta)$ is observed at wall radius $a(\tau)$. Relative tube and wall clock increments satisfy $d\sigma=A_d\,d\tau$. For a narrow radial packet the received-to-emitted photon frequency ratio is also $A_d$. Conservation of photon number in each solid angle gives the following characteristic transfer, using the same sign as at emission,

$$
 I_{\rm wall}(\tau)=A_d[r/a(\tau)]^{3/2} I_{\rm tube}(\sigma).
$$

The power in a two-copy incoming direction is $2r^3 I_{\rm tube}^2$ per unit solid angle and per unit emitter proper time. The local field relation assumes a transparent tube-to-shell path, radial geometric optics, and coherent, lossless phase transport. It omits scattering, new radiation returning to the source, and a gravitational junction for the emitting tube. Finite wavelength and the existence of a source for the required Maxwell polarization both need a bulk field solution. The pulse has finite duration and its envelope is selected in the wall clock.

## What the actual oscillator has left

We keep both measured terminal displacements and momenta, their separate signs, and both calibrated frequencies. We set the returning field to zero to isolate how much of the original reservoir remains. With the tube expanding as above, no extra mechanical drive, and energy $U=K+V_{\rm osc}$ per copy and per unit solid angle, the source equations give

$$
 U'=h(K-V_{\rm osc})-2r^3I_{\rm tube}^2,\qquad
 (U/r)'=-2hV_{\rm osc}/r-2r^2 I_{\rm tube}^2,\qquad h=r'/r .
$$

A prime is a tube proper-time derivative. Since $r$ increases, this gives an all-time bound even though the radius continues doing work on both oscillator modes. For emission beginning at the radius-120 starting state, the wall fluence obeys $\int 2 I_{\rm wall}^2d\tau\le A_d U_0/a_0^3$. We integrated the oscillator equations to tube time 0.018, by which time the normalized remaining oscillator energy was below $5\times10^{-20}$. Independent quadrature of the arriving squared characteristic checks the received energy. A stationary matrix-exponential control recovers the initial oscillator energy integrated over its two outgoing faces. [Parent oscillator calibration and energy ledger](../../HDBLAST_POLARIZATION_EMITTER_20261203/audit/) · [Source implementation](check.py)

| Inherited run | Terminal oscillator energy per copy | Measured single-pass wall fluence | All-time ceiling |
|---|---:|---:|---:|
| Fourfold center | $3.2933\times10^{-8}$ | $1.8945\times10^{-14}$ | $1.9016\times10^{-14}$ |
| Eightfold center | $3.4341\times10^{-8}$ | $1.9755\times10^{-14}$ | $1.9829\times10^{-14}$ |
| Fourfold positive half-angle | $1.5117\times10^{-8}$ | $8.6949\times10^{-15}$ | $8.7286\times10^{-15}$ |
| Eightfold positive half-angle | $1.5522\times10^{-8}$ | $8.9292\times10^{-15}$ | $8.9626\times10^{-15}$ |

The fresh trial pulse has over **7,564 times** the fluence affordable from the most favorable remaining source. The wall can also hold energy in its initial sheet. Under the [wall balance](../gate/) the height crossed by an initially stationary scalar cannot exceed the starting sheet energy plus the integrated incident fluence if all other transfers from that subsystem are outward or diluted by expansion. Even if we give all that sheet energy and the oscillator's entire fluence ceiling to the scalar, the $b=0.0003$ barrier exceeds the budget by factors **9.29 to 11.99** across the four starts. For $b=0.0002$ the shortfall is at least **2.75**. This test isolates radiation from the spent oscillator in the specified propagation control. A continuing external power supply, pre-existing signal already in the collar, and radiation coherently fed back into the emitter are separate energy sources/histories. [Full numerical results](results.json)

## A fresh finite nearby emitter

The inverse problem has an explicit finite-energy solution with a specified timing law. Take a fresh rest-energy reservoir $U(\sigma)$ on each tube copy, initially distributed over the whole emitting sphere, radiating symmetrically through its two faces. Assume its co-moving stored energy per solid angle has zero expansion work. Let the programmable outlet satisfy $U'=-\gamma(\sigma)U$, with $2r^3I_{\rm tube}^2=\gamma U$ and positive emitted characteristic. Equal output through the two faces of each copy makes their combined power into the two collar regions equal to one reservoir's debit. An absorber can discard waves arriving back at this source to keep its prescribed emission independent of the load; the energy of discarded waves is outside the debit.

Write $p(\tau)=2I_{\rm wall}(\tau)^2$. For arrival starting at wall time zero, start the source at wall time $-\delta$ and set its own clock to zero there. For $0\le\sigma\le A_d(0.5)$, define

$$
 P(\sigma)=a(\sigma/A_d)^3 p(\sigma/A_d)/A_d^2,\quad
 E_{\rm debit}=\int P\,d\sigma,\quad
 U(0)=2E_{\rm debit},\quad
 \gamma(\sigma)=P(\sigma)\Big/\left[U(0)-\int_0^\sigma P(s)ds\right].
$$

The nonnegative denominator is at least $E_{\rm debit}$. Outside the pulse use $\gamma=0$. The release rate and power turn on and off continuously. A separate forward integration of the energy store recovers the target incident profile and fluence, leaves half the store, and gives a peak sampled release rate about 3.74 per unit tube time. This construction chooses the outlet's timing and initial sphere-wide energy. Its energy bookkeeping does not derive the clock, angular coherence or the microscopic source-medium interaction.

For the eightfold center state the debit is **0.0003754393 per copy per solid angle**, just **0.03838%** of the original oscillator's *initial* store of 0.978115. It is nevertheless **about 10,933 times** that oscillator's actual remaining energy. Across the four states the ratio of debit to remaining energy is about 10,933 to 24,836. Initializing the constructed source with twice its debit is a timing choice that keeps its rate finite, not a measured second reservoir. The fresh and spent comparisons use the same normalized energy-per-solid-angle convention. The geometric model computes the properly timed single-pass input on its reference wall. A fully coupled solution would allow the tube, propagation geometry, scalar and induced returning field to respond to one another.

## Energy required of an early central flash

For photons emitted at the center of pure AdS and received on the same reference shell, set $D(\tau)=a(\tau)(1+V)+\dot a(\tau)$. The source clock satisfies $dT_s/d\tau=\omega_{\rm rec}/\omega_{\rm emit}=1/D$. The incoming shell energy across both copies is $2\pi^2\int a^3 p\,d\tau$. The necessary pooled luminosity at the center and its integrated energy are

$$
 L_c(T_s)=2\pi^2 a^3p(\tau)D(\tau)^2,\qquad
 E_c=2\pi^2\int a^3 p(\tau)D(\tau)\,d\tau .
$$

For the eightfold center run, a pulse supplying the desired wall fluence has $E_c=1.60391$ and delivers 0.00739442 in the normalized shell energy units when one sums photons over their different arrival events. The source clock would have to run from $-0.01079350$ to $-0.00847325$, with the bounce at zero. The endpoint frequency ratios are 0.005225 and 0.004102. The measured emission window agrees independently with the difference of the shell static time minus the radial null travel time.

The normalization of this energy can be checked against the live mass law. For an outward single-pass radial null packet with $J=P_n=I^2$, the incident term has $|\Delta\mu_{\rm inc}|=4\int a^3 D I^2d\tau=E_c/\pi^2$ per copy. Thus the test pulse corresponds to mass **0.16251 per copy**, about **42.76%** of the eightfold center's measured initial $\mu$. It is useful to check when a finite source of this energy would alter the reference geometry. In the separate idealization of a compact, spherically symmetric emitter with only this mass and vacuum outside, the Schwarzschild–AdS factor is $1+r^2-\mu/r^2$. For a static emitter outside its horizon its surface radius must exceed **0.3772** (rounded). Keeping the fractional change in $1+r^2$ below 1% at the source would require a radius beyond **1.887**. The 1% choice is an illustrative weak-field criterion. It is not an accuracy bound on the whole spacetime. A finite emitter has a different clock and a different transfer from a point at the center. This mass comparison diagnoses the limits of treating a transparent central point as a physical origin of the wave.

As a final independent check, we integrate the incident debit, returning-wave credit and magnetic-pressure contribution from the actual live-wall solution of the pure-axion benchmark through the end of the pulse. In the eightfold center calculation, the three terms are **0.162510**, **0.039591** and **0.002488**. They give $\mu_f=0.380041-0.162510+0.039591+0.002488=0.259610$. The gross incident term agrees closely with the static ray control while the live wall returns some energy. A central reservoir or nearby emitter that supplies this gross incident input must have an origin of its own. The near match during this short interval provides no guarantee of continued agreement once the wall releases its potential. [Trial equations and live geometry](../transition/)
