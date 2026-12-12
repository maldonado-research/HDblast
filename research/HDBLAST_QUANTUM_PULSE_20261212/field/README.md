# Does the energy shortfall rely on the weakest parts of the wave?

**Cloud 5 follow-up · 12 December 2026 · Cloud 5 follow-up included in the quantum pulse study**

No, under the assumptions below. We can set the pair source to zero everywhere the electric field is weaker than half its root mean square at the test instant. The remaining regions alone would still require a current coefficient **above 500,000**. The instantaneous current grid ends at 400,000.

We also checked how quickly the field can change in those regions. The result concerns a short comparison interval. It cannot establish that a constant-field formula is accurate enough to predict the particle population. The simulation steps themselves span hundreds of those intervals.

## Setup and question

Use the [Cloud 5 pair-cost test](https://github.com/maldonado-research/HDblast/blob/b552c71e73582d6efbca295e23c7d3d3187a6662/research/HDBLAST_WAVE_CURRENT_20261212/study/birth.md). Keep its $n=3$ single-helicity, single Abelian field, trial Dirac mass and charge, classical seed, duration and radius hypotheses. Additionally assume $|A|=|au|\le1$ and $0<B\le5.202\times10^9$ for the coupling. The magnetic field is denoted by $\mathbf B$.

Let $c$ mark the first crossing of wave density $r_*=10^{-25}$ and $E_c$ be the root mean square (RMS) of the physical electric field there. All spatial norms use the volume average on the unit three-sphere. Write $\mathcal F=\sqrt6 M_4/L$. In a common comoving orthonormal frame $\mathbf E=\mathcal F Y/a^2$, interpreting the coefficients as the corresponding mode sum. The strong-field time scale we test is $s_c=1/\sqrt{qE_c}$. It is a dimensional comparison scale. Real formation times can depend on the mode, occupation, field shape and past evolution.

## Field variation before the crossing

For every earlier point, the first-hit condition and Faraday law give
$$
\frac{\|X\|}{a^2\sqrt{2r_*}}\le x=0.0071,\qquad
\frac{\|Y\|}{a^2\sqrt{2r_*}}\le 1 .
$$
At the hit the second ratio exceeds $y=0.9999$. Thus $E_c>1.05259\times10^{-5}$ GeV$^2$ and $s_c<560$ GeV$^{-1}$. Let $R=(4.71/4.69)^2$. Over a preceding physical time $\Delta$, integrate $Y'=(BA-3)X-\nu Y$ in conformal time. Use $\Delta\eta\le\Delta/(4.69L)$. This gives
$$
\frac{\|\mathbf E_s-\mathbf E_c\|}{E_c}
\le (R-1)+\frac{R[(5.202\times10^9+3)x+400000]\Delta}{y\,4.69L}.
$$
Here $s$ labels the earlier time. The first term bounds the change from $a^{-2}$ alone. The result is below 0.0264 for $\Delta\le s_c$ and below 0.0352 for $\Delta\le1.5s_c$. The full window fits between launch and the hit. Otherwise the launch field, below $3\times10^{-18} E_c$, would violate this inequality.

## A local check away from zeros

For the full real curl eigenspace of one helicity at $n=3$, the dimension is eight by [Bär, Theorem 5.2](https://arxiv.org/abs/1702.02044). At any point the evaluation map $T$ satisfies $TT^*=(8/3)I$. Rotational invariance forces a scalar on the tangent space and transitivity makes its trace equal to the spatial mean of eight. Hence each pointwise vector norm is at most $\sqrt{8/3}$ times its RMS norm. This also holds for a subspace.

Retain $G=\{x:|\mathbf E_c(x)|\ge E_c/2\}$. At every retained point the electric vector changes by less than $2(1.634)(0.0352)<0.116$ times its final local magnitude during the window. More precisely,
$$
\mathbf E_s=(a_c/a_s)^2\mathbf E_c+\mathbf e,\qquad
\|\mathbf e\|<0.0267 E_c .
$$
This gives $|\mathbf E_s(x)|>[0.5/R-1.634(0.0267)]E_c>0.452 E_c$. Everywhere $|\mathbf B_s(x)|<1.634(x_{\rm bound}/y)E_c<0.012 E_c$, with $x_{\rm bound}=0.0071$. The parallel-frame electric invariant $\mathcal E\ge\sqrt{(|\mathbf E|^2-|\mathbf B|^2)_+}$ exceeds $0.451 E_c$ on $G$ throughout. Therefore the comparison window covers $1/\sqrt{q\mathcal E}$ there.

The Hodge Laplacian on these divergence-free modes is curl squared. The Weitzenböck identity on the unit sphere with Ricci tensor $2g$ gives $\|\nabla Y\|^2=7\|Y\|^2$. The physical RMS gradient divided by $E_c/s_c$ at the hit is below $1.25\times10^{-9}$. By transitivity the squared Hilbert–Schmidt norm of derivative evaluation is $8\times7$. For an angular displacement up to $840/(4.69L)$, the earlier electric vectors compared by spatial parallel transport thus differ by at most $5.3\times10^{-9}E_c$. This also preserves the 0.451 lower bound for points within that displacement of $G$. All comparisons use shell observers.

## What the retained source would cost

At the hit the excluded set has mean electric square contribution at most $E_c^2/4$. Then
$$
D=\langle 1_G\mathcal E^2\rangle,\qquad D/E_c^2\ge0.75-(0.0071/0.9999)^2>0.7499 .
$$
Apply the convexity argument in the [rest-energy test](https://github.com/maldonado-research/HDblast/blob/b552c71e73582d6efbca295e23c7d3d3187a6662/research/HDBLAST_WAVE_CURRENT_20261212/study/birth.md) to the invariant electric square set to zero outside $G$. The convex function has value zero at zero. Require the same unsuppressed local pair law only inside $G$ at the crossing, and require the instantaneous current to pay at least the pairs' rest energy. Then
$$
\nu>899040(0.7499)\exp[-0.25722/\sqrt{0.7499}]>500000 .
$$
The estimate deliberately keeps the full electric work available over the whole sphere. It concerns the instantaneous trial law. It gives no lower bound on the true microscopic pair rate, no solution for the current, and no conclusion about delayed payment. The earlier estimate above 695,000 assumes the formula everywhere.

## Numerical check

We ran all 30 instantaneous current cases at two launch resolutions using the verified Cloud 5 inputs. We located the first **sampled upward bracket** of the test density by interpolating the shell equations. For the 8,192-step grid the crossings occurred at model times 0.0031632 to 0.0075614. The largest time change from 4,096 steps was below $1.05\times10^{-9}$. These tests cannot exclude an unresolved crossing between knots.

The dimensionless instantaneous slope $s_c\|\partial_{\rm phys}\mathbf E\|/E_c$ ranges from $5.60\times10^{-6}$ to $2.26\times10^{-5}$. We evaluated the right side of the field equation at the interpolated state. The largest relative change in that slope was below $3.8\times10^{-7}$. The fine-grid bracket spans about 688 to 1,025 comparison times. A slope derived from the differential equation is distinct from a resolved particle-production history. The analytical bound does not rely on interpolation.

## Reproduction

Use the field group in [the reproduction guide](../REPRODUCE.md) to check the bounds and repeat all [60 stored runs](field_check.json). The script uses the earlier study bundled here. The new quantum window comparison is in [window.md](../window.md).
