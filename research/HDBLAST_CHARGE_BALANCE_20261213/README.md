# Can a current on the three-sphere conserve both charge and energy?

Ricardo Maldonado · 13 December 2026 · GitHub supplement to [HDblast, spherical currents](https://doi.org/10.5281/zenodo.25141685)

In the earlier shell study the particle current drove electric fields with nonzero divergence. An energy balance alone could not tell us whether the charges moved consistently with those fields. Here we propagate pairs on a three-sphere, add new pairs every step and require **two independent spatial moments of Gauss's law** to remain satisfied while the fields evolve.

**The test passes, with an important warning.** At the finest spatial resolution tested over time, the Gauss residual is below $2\times10^{-19}$. Dropping the polarization charge in the diagnostic leaves a discrepancy of about $10^{-6}$. Yet the coarsest grid can still get the initial sign of a charge component wrong. The result supports the integration method. Further spatial resolution and a physical source model are essential.

This supplement was prepared after the main archive and is distributed separately. A [time-dependent estimate](intervals.md) extends the parent study's conditional energy result to both curl signs and gradients through 1450. It uses analytical inequalities for the original incident histories. The four-field test below deliberately uses different scales to make errors visible. Neither calculation establishes that a higher-dimensional event produced a hot universe.

## 1. What is being tested?

The [numerical test](gauss.py) uses the parent [field convention](https://github.com/maldonado-research/HDblast/blob/9dd1013e978b88463b0fa2d10e7855c845f89d27/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md), with constant comoving mass $M=.28611890789888017$, scalar drive $g=.45$ and angular speed scale $\sigma=.2$. Time is conformal and runs from 0 to 2.4. These deliberately large fields and rapid angular motion make this a numerical stress test. There is no contracting shell solver here.

Use the two positive curl modes $V_3,V_{12}$ with coincident maxima, and the first two normalized gradients from the [harmonic decomposition](https://github.com/maldonado-research/HDblast/blob/9dd1013e978b88463b0fa2d10e7855c845f89d27/research/HDBLAST_SPHERICAL_CURRENTS_20261213/closure.md). In complex coordinates let $t=|z_1|^2$, $b=\operatorname{Re}(z_1^{11}z_2)$ and
$$
 h_1=\sqrt{312}\,b,\qquad
 h_2=\sqrt{15/13}\,(-156+182t)b,\qquad
 G_i=\nabla h_i/k_i,\qquad (k_1,k_2)=(\sqrt{168},\sqrt{224}).
$$
These scalars have degrees 12 and 14. They are $-\operatorname{div} U_i/\sqrt{2i(i+11)}$ in the earlier notation. For $P=(V_3,V_{12},G_1,G_2)$ take $E=Py$, $B=-Px$, $c=\sigma(3,12,0,0)$. Initially $x=(.05,.01,0,0)$, $y=(.45,.32,0,0)$ with no charges. The two gradients have zero magnetic coefficients throughout.

Births use fixed Gauss–Legendre nodes for $t$ and equal phase weights for $\chi=9\arg z_1$ and $\psi=11\arg z_1+\arg z_2$. Each phase uses $2\pi(j+.25)/m$ for $0\le j<m$. The map is nine-to-one in the original phases. Its deck rotations preserve the four fields by pullback. The sampling is a finite source approximation. The code checks the vector and scalar Gram matrices. Particles subsequently leave their birth sites.

## 2. Birth work has a charge consequence

During a step of duration $\Delta$, let $E_m$ be the midpoint electric field. At each birth site with normalized volume weight $w$ create two opposite charges of equal number weight $\Delta C/2$ halfway through the step, at rest. With $\kappa=.303^2/(2\pi^3)$ and $F=|E_m|$ take
$$
 \Delta C=w\Delta\kappa F^2 e^{-\pi M^2/F},\qquad
 I_{\rm pol}=\sum_{\rm sites} M\Delta C\,P^\top E_m/F^2 .
$$
Use zero at $F=0$. This integrated polarization current makes $y_m\cdot I_{\rm pol}=\sum M\Delta C$. Coincident births of opposite charges add no free charge. For each of the two scalars impose
$$
 \rho_{{\rm free},i}=\sum_p w_p s_p h_i(q_p),\qquad
 \Delta\rho_{{\rm pol},i}=\sigma k_i I_{{\rm pol},G_i},\qquad
 -\sigma k_i y_{G_i}=\rho_{{\rm free},i}+\rho_{{\rm pol},i}.
$$
Here $s_p=\pm1$ is the charge sign. The last relation is the projection of $\sigma\operatorname{div}E=\rho$ onto $h_i$. Integrating the divergence of the polarization current supplies a bound charge, initially zero. This is an effective constitutive choice. A microscopic treatment of separated births, quantum phases and vacuum polarization could give a different current.

## 3. Use the same particle path for work and charge

Each existing particle moves for $d=\Delta$ and each newborn for $d=\Delta/2$. Use the actual momentum with charge sign explicit in the force. In the parallel frame at the initial point, write
$$
 \omega_j=\sqrt{M^2+|p_j|^2},\qquad
 v_*=\frac{p_0+p_1}{\omega_0+\omega_1},\quad
 q_1=\exp_{q_0}(\sigma d v_*),\quad
 p_1-p_0=s_p d(\bar P y_m+v_*\times(-\bar P x_m)).
$$
Here $p_1$ is expressed back in the initial frame. Store it at the endpoint by parallel transport. The path is the connecting great-circle arc with constant parallel velocity. The columns of $\bar P$ are parallel-transported path averages. Four-node Gauss integration approximates them. For gradient columns the component along the path is set by the exact difference of the scalar potentials,
$$
 d\,v_*\cdot\bar G_i=\frac{h_i(q_1)-h_i(q_0)}{\sigma k_i}.
$$
The implementation evaluates polynomial divided differences and the sine cardinal function to avoid subtracting almost equal endpoint values. Zero velocity requires no correction. The free current integrated over the step is $I_{\rm free}=\sum_p w_p s_p d\,\bar P^\top v_*$. The endpoint formula now gives $\Delta\rho_{{\rm free},i}=\sigma k_i I_{{\rm free},G_i}$.

Advance the fields implicitly using componentwise products,
$$
 \Delta x=\Delta c\,y_m,\qquad
 \Delta y=\Delta(g-c)x_m-I_{\rm free}-I_{\rm pol}.
$$
The notation $\Delta c\,y_m$ here denotes the time step times $c\,y_m$ with $c$ fixed. Since $x_G=0$, these updates preserve Gauss's law for the two test scalars. Dotting the force with $v_*$ removes magnetic work and gives the exact kinetic energy difference at constant mass. For total wave energy $W=(|x|^2+|y|^2)/2$ and $D=\sum w_p\omega_p$, including newly created rest mass,
$$
 \Delta(W+D)=\Delta\,g\,x_m\cdot y_m.
$$
Both identities are algebraic for a solved step. The numerical iteration tolerance and floating-point arithmetic limit measured precision. Neither identity requires a converged field spectrum.

## 4. What the checks show

Each row reports maximum absolute errors over time. The first four rows refine time only. The last two check spatial sensitivity. The two alternative diagnostics use the computed trajectories with one term changed. They do not rerun the fields with a different source.

| Birth grid | Steps | Energy | Gauss | Omit bound charge | Midpoint current discrepancy |
|---|---:|---:|---:|---:|---:|
| 8 × 2 × 2 | 12 | 1.83e−15 | 3.52e−19 | 5.05e−6 | 4.08e−7 |
| 8 × 2 × 2 | 24 | 1.46e−16 | 2.67e−19 | 5.05e−6 | 1.01e−7 |
| 8 × 2 × 2 | 48 | 1.00e−15 | 3.12e−19 | 5.03e−6 | 2.51e−8 |
| 8 × 2 × 2 | 96 | 1.05e−15 | 5.45e−19 | 5.03e−6 | 6.28e−9 |
| 8 × 4 × 4 | 24 | 1.67e−16 | 2.68e−19 | 1.06e−6 | 3.58e−8 |
| 12 × 4 × 4 | 24 | 1.94e−16 | 1.76e−19 | 1.05e−6 | 3.58e−8 |

Sampling each arc only at its midpoint gives a cumulative free charge discrepancy that falls roughly fourfold when the time step halves. Omitting bound charge gives an error that persists. The successive differences of the final field coefficients and particle energy together in Euclidean norm are .01921, .004944 and .001245. These are numerical consistency checks on this time interval.

### A check that conservation cannot replace

At the initial time the second polarization charge slope changes **sign** with the spatial grid. In units of $10^{-6}$ per conformal time the two slopes are

| Grid | First | Second |
|---|---:|---:|
| 8 × 2 × 2 | +2.0952 | −8.4445 |
| 12 × 4 × 4 | +1.4744 | +1.1138 |
| 32 × 24 × 24 | +1.4019 | +1.0374 |
| One phase integrated analytically, 256 × 256 | +1.4020 | +1.0376 |

The [independent slope calculation](slopes.py) averages the gradient over $\psi$ before applying quadrature. Put $p=\sqrt{11}t^5$, $S=.32p+.45\sqrt{2t}\cos\chi$, $F^2=S^2+.45^2(2t)\sin^2\chi$. The mean component of $G_i$ along the short direction is $\sqrt{2i(i+11)}\,L_i p/k_i$ by the Jacobi equation. The perpendicular components have zero mean. Thus
$$
 \rho'_{{\rm pol},i}(0)=
 \sigma M\kappa\sqrt{2i(i+11)}
 \left\langle L_i p S e^{-\pi M^2/F}\right\rangle_{t,\chi}
$$
with $L_1=\sqrt{13/11}(12t-11)$ and $L_2=\sqrt{15/11}(66-156t+91t^2)$. The 128 and 256 point calculations agree within one part per million. This concerns the initial rate alone. The full transport history still needs spatial convergence tests.

## Reproduction and context

Use Python 3.12 and NumPy 2.3.5. The [stored output](results.txt) includes the raw errors and matter energies. Run the following in this directory. The final command checks the time intervals given the parent shell constants. Reproduce those constants using the bounds group of the [parent study](https://github.com/maldonado-research/HDblast/tree/9dd1013e978b88463b0fa2d10e7855c845f89d27/research/HDBLAST_SPHERICAL_CURRENTS_20261213).

    python -I -B slopes.py
    python -I -B gauss.py
    python -I -B intervals.py

The design draws on [Kraus et al.](https://arxiv.org/abs/1609.03053) for compatible gradient and curl operators, [Kormann and Sonnendrücker](https://arxiv.org/abs/1910.04000) for discrete gradients and path integration, and [Chen et al.](https://arxiv.org/abs/1903.01565) for relativistic particle work and charge conservation. [Gorbar et al.](https://arxiv.org/abs/1909.10332) distinguish conduction from polarization in a kinetic production model. These references motivate methods. They do not validate the local source for a contracting cosmological shell.

A physical follow-up would evolve the radius, scalar and comoving mass with the transported particles, include the driven positive curl 14 and further modes, refine the source integration, and test the creation model against a renormalized quantum current. The direction of long-wave transfer and the production of a thermal state remain open.
