# How much of the emitted wave can return?

We propagated electromagnetic disturbances from the expanding shell into the finite five-dimensional region between the shell and the outer source. Curvature in this region scatters some of the outward radiation back. At the outer source the added incoming disturbance is held at zero. The comparison starts at the first formation of charged particles in each run and covers 0.798375 shell proper-time units. Three orthogonal coefficients of the lowest coexact vector harmonic ($\kappa=2$) use the same radial equations on this round shell. [Earlier Maxwell solver and boundary conditions](../../HDBLAST_AXIAL_CURRENT_20261121/return/) · [Launch histories](../../HDBLAST_POSTBIRTH_LAUNCH_20261202/parent/)

The table gives the peak returning characteristic as a percentage of the peak change in the physical electric field at the shell. The test wave is a specified smooth electric drive. The upper limit applies to any temporal profile on the indicated geometry under the same boundary conditions. All figures are amplitudes. Power and particle heating require their own energy budgets. [Numerical results](results.json)

| Launch | Radial elements | Smooth test wave | Arbitrary-profile upper limit, rounded upward |
|---|---:|---:|---:|
| Original | 6 | 0.080194% | 0.085179% |
| Original | 12 | 0.080183% | 0.085161% |
| Original | 24 | 0.080182% | 0.085152% |
| 0.1% stronger | 6 | 0.081373% | 0.083066% |
| 0.1% stronger | 12 | 0.081527% | 0.083150% |
| 0.1% stronger | 24 | 0.081544% | 0.083153% |

On the finest stronger-launch geometry the explicit test profile reaches about **98.1% of the amplitude bound**. The original launch reaches about 94.2%. The numerical values here measure what the radial region can return when given a specified drive. The actual particle currents select their own electric history.

## Reconstructing the geometry

We reran each launch and radial resolution with the same charged-fluid parent, recording the radius $r$, radial derivative $r_x$, radial velocity $u$, lapse $N$ and $N_x$ at four Gauss–Lobatto nodes per element. Time interpolation between successive recorded slices is linear and spatial interpolation is cubic on each element. At the sampled times within the comparison window, the shell radius, physical axial electric field and original incoming characteristic reproduced their matching charged-fluid parent values. The collar's proper depth is 0.002. A one-way characteristic crossing takes at most 0.002004 shell-time units in all six cases. Scattering can also occur close to the shell. [Recorder and matching checks](run.py)

The independent parent solver drives an otherwise empty test mode with a smooth turn-on followed by an oscillation, starting 0.004 time units after each history's first formation. The separate radial solver then propagates the recorded boundary drive through the saved interpolated geometry. At native resolution, halving its time step changes the peak waveform difference by less than $6.8\times10^{-12}$ in absolute amplitude, while doubling its radial elements changes it by less than $1.3\times10^{-8}$. Across all six backgrounds, the largest pointwise discrepancy between the independent wave implementations is below 0.017% of the peak returned test wave. The other two Cartesian test drives are zero and their responses stay zero. The largest normalized residual of the radial energy ledger is below $8\times10^{-12}$. [Independent controls](results.json)

## A characteristic bound retaining the sign of damping

Let $I$ and $O$ be the inward and outward *changes* in the Maxwell characteristics and $U$ the change in tangential potential. The imposed change in the physical electric field at the shell is $X$. Initial data vanish, the inner boundary has $O=X-I$, and the outer boundary has $I=0$. Writing $G=Nr_x/r$ and $H=Nu/r$, the two transport equations have diagonal coefficients $A_I=N_x+3(G-H)/2$ and $A_O=-N_x-3(G+H)/2$. Their off-diagonal coefficients are $-(G+H)/2$ and $(G-H)/2$. Both contain $-2NU/r^3$, and $U_t=Nr(I+O)$. The electric fields here use physical units in the shell frame. The factor $a^2$ that converts physical field to conformal field is applied separately by the wall solver. [Original characteristic equations](../../HDBLAST_AXIAL_CURRENT_20261121/return/README.md) · [Signed bound implementation](local_gain.py)

On each radial element we convert the recorded cubics to their Bernstein coefficients. Their smallest and largest coefficients enclose each cubic, including extrema between nodes. Taking the union of the two adjacent time-slice bounds encloses its temporal interpolant. We bound $r_x+u$ and $r_x-u$ directly and use the local positive lower bounds for $r$ and $N$ when forming ratios. Taking the largest of the cellwise upper bounds gives $a_I\ge A_I$, $a_O\ge A_O$, and $b_{IO},b_{OI}$ bounding the absolute off-diagonal coefficients. The resulting inward diagonal coefficient is negative throughout all six histories.

Take a window of length $T$, let $\tau$ be the collar depth divided by the minimum lapse, and write $Y=(\sup|I|,\sup|O|)^T$. The potential source is at most $p(Y_I+Y_O)$ with $p=T\max(2N/r^3)\max(Nr)$. Each backward characteristic reaches either a spatial boundary or the initial surface within $\tau$. Its self-interaction is bounded by an integrating factor. Define $h_j=(e^{a_j\tau}-1)/a_j$ with $h_j=\tau$ for $a_j=0$, and define $B=\exp(\tau\max(0,a_O))$. Integrating along both characteristic families gives

$$
Y\ \le\ M Y+\binom{0}{B\|X\|_\infty},\qquad
M=\begin{pmatrix}
h_I p & h_I(b_{IO}+p)\\
B+h_O(b_{OI}+p) & h_O p
\end{pmatrix}.
$$

Here $B$ in the lower left accounts for the boundary datum $X-I$. All entries are nonnegative and every measured spectral radius is below 0.03. The first component of $(1-M)^{-1}(0,B)^T$ therefore bounds the ratio of peak returned characteristic to peak wall drive. The estimate is causal and its whole-window constants apply on each prefix. Since the identical scalar response acts on all three axes, projection onto any fixed unit direction also establishes $\sup_t|\delta\boldsymbol I(t)|\le\eta\sup_t|\delta\boldsymbol E(t)|$ for Euclidean vector magnitudes.

For comparison we separately evaluated the earlier absolute-coefficient calculation across the same window. On the finest stronger-launch grid it gives an upper amplitude ratio of 0.1033%. Taking cellwise ratios and keeping the sign of the diagonal produce the improvement in the table. Both estimates bound the continuum Maxwell equations with the stated interpolated coefficients. The code uses ordinary floating-point arithmetic with enclosure margins. The three radial grids test sensitivity to the parent geometry. Other histories and boundary conditions are needed to assess the physical model itself.
