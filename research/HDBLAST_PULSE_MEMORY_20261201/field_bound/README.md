# How much can the incoming wave change the wall field at fixed current?

Consider two wall solutions on the same recorded radius, with the same gauge coefficient and the same particle current at each time. Subtract their fields. The difference current vanishes, even if the individual currents are large. This comparison isolates the direct electromagnetic response. In the accompanying live runs the particles can also change their current. [Parent Maxwell equations](../../HDBLAST_AXIAL_CURRENT_20261121/fields/) · [Live comparisons](../)

## Energy bound for an arbitrary waveform

For one polarization in proper wall time, write the difference fields as $y=\sqrt{K/2}\,a^2(\delta X,\delta B)^T$ and the difference in the incoming characteristic as $u=\sqrt{2}\,a^2\delta I$. Then $\|y\|^2$ is the field energy of the difference and $u^2$ is incoming power in the project normalization. With constant $K=2.54$ and the parent curl eigenvalue 2, the wall equations give

$$
\dot y=A(t)y+b u,\qquad
A=\begin{pmatrix}-2/K&-2/a\\2/a&0\end{pmatrix},
\qquad b=(2/\sqrt K,0)^T .
$$

Let $\Phi(t,s)$ be the source-free evolution from $s$ to $t$, and let $T=t-t_b$. Since $A+A^T=-bb^T$, source-free difference energy satisfies $d\|y\|^2/dt=-4y_1^2/K\ge -4\|y\|^2/K$. Hence the smallest singular value of $\Phi(t,t_b)$ is at least $e^{-2T/K}$. For zero initial difference, the linear operator taking the input waveform to the final field has squared operator norm equal to the largest eigenvalue of its two-by-two controllability Gramian. Integrating $\partial_s[\Phi(t,s)\Phi(t,s)^T]=\Phi(t,s)bb^T\Phi(t,s)^T$ gives

$$
W(t)=\int_{t_b}^t\Phi(t,s)bb^T\Phi(t,s)^T ds
     =\mathbf{1}-\Phi(t,t_b)\Phi(t,t_b)^T .
$$

Two bounds follow, including for a changing positive radius.

* For identical initial fields and different incoming waves, $\|y(t)\|^2\le(1-e^{-4T/K})\int_{t_b}^{t}u^2 ds$.
* For different initial fields and identical incoming waves, $\|y(t)\|^2\ge e^{-4T/K}\|y(t_b)\|^2$.

The bounds apply separately to each polarization and add for their combined difference energy. The energy in a difference field is quadratic in that difference. The signed change in energy between two full solutions also includes their interference term. A responsive particle current can exchange energy with the field and changes this comparison.

## Numerical evaluation

The audit uses the dedicated history and radial driver from the preceding corrected-vector pulse run. It cuts the integration interval at the stated endpoint, interpolates the tabulated radius and incoming fields linearly in proper time, and integrates $2a^4 I^2$ with four-point Gaussian quadrature, exact for those degree-six polynomial segments up to floating-point error. It also directly propagates the incident-field differences and both columns of $\Phi$ with an implicit midpoint method on the native radial knots. The two transverse inputs retain their production amplitude $0.04/\sqrt{2}$. All energy entries use the project's dimensionless units. [Upstream history extraction](../../HDBLAST_AXIAL_CURRENT_20261121/fields/extract.py) · [Recorded bounds and direct responses](bounds.json)

| Proper wall time | Axial incoming energy since first birth | Upper bound on the axial difference amplitude as a fraction of its birth amplitude | Axial difference energy from removing the stored field, fixed current |
|---|---:|---:|---:|
| 6.6805 | 0.0000746620 | 0.02445% | 312.740 |
| 7.05 | 0.0000900904 | 0.03242% | 176.851 |

The initial axial energy was 613.388. At 7.05 the lower bound requires at least 28.44% of that difference energy to survive when initial axial fields alone change at fixed current. The numerical propagation gives 28.83%. The delayed transverse wave contributes another 0.008094 of incoming energy over the same interval. Including all three modes gives a 0.309% upper bound on the difference amplitude relative to the initial combined field norm. The experiment in the enclosing study changes the axial channel only.

From the enclosing study directory, with the same `dedicated_half.npz` used for the kinetic comparison, run

~~~sh
python -I -B field_bound/audit.py /path/to/dedicated_half.npz --output /tmp/hdblast-bounds.json
~~~
