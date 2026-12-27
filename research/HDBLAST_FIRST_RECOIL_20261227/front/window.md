# Minimum duration for the reference normal impulse

[Study](../README.md) · [Energy at a finite section](README.md) · [Checks](window.py)

How soon can **any** boundary drive in the initially empty straight guide achieve the prescribed ratio of normal impulse to emitted energy? For the radius $e=1.8$, indices $2\le n\le1300000$ and the [reference deficit](../../HDBLAST_RETURN_PATHS_20261227/selective/check.py) at age 0.10001, the infimum of allowed durations satisfies
$$
 6.779030\times10^{-8}<T_{\mathrm{inf}}\le6.779040\times10^{-8}.
$$
The numbers bracket a mathematical threshold given the assumed inputs. They do not measure a physical timescale. The lower exclusion holds even with unrestricted boundary velocities, including the ones produced by passive filters. The upper construction allows independent control of two harmonics. It imposes only the two integrated moments at a single endpoint. It does not establish thermal feasibility, compliance with a storage budget or agreement at earlier instants.

## Required impulse

In one mode use $v=\psi_t$, $F=-\psi_z$ at the source, with $V$ integration from zero and norms on $[0,T]$. The scalar stress tensor gives energy $E$, outward normal impulse $P$ and their difference $D$ after angular integration,
$$
 E=\operatorname{Re}\langle v,F\rangle,\quad
 P=\tfrac12(\|v\|^2+\|F\|^2-\mu^2\|Vv\|^2),\quad
 D=\tfrac12(\mu^2\|Vv\|^2-\|F-v\|^2),\qquad
 \mu=\sqrt{n^2-1}/e .
$$
Here the initially zero field gives $\psi=Vv$. The test asks for $D=dE$ at positive energy after summation, with $0.000485626\le d\le0.000485627$. The cutoff on angular momentum limits how quickly the field can build up the angular gradient supplying the positive term of $D$. Completing the square gives
$$
 2(dE-D)=\|F-(1-d)v\|^2+d(2-d)\|v\|^2-\mu^2\|Vv\|^2.
$$
Since $\|V\|=2T/\pi$, even a free choice of traction cannot reach a deficit of 0.000265 by $T=5\times10^{-8}$. Next impose the retarded guide equation to narrow the bound.

## Retarded response on the unit interval

Map each signal $v(t)$ to $\sqrt{T}\,v(Tu)$, $0\le u\le1$, and similarly for $F$. Keep $v,F$ for these rescaled signals. Now $V$ integrates over the unit interval and $z=(\mu T)^2$ replaces $\mu^2$ in the expressions for $P$ and $D$. Use $0<z<0.0024$, which covers both endpoints and all smaller windows.

In physical time the [guide kernel](README.md) satisfies
$$
 |g(t)-\mu^2/2|\le \frac{\mu^4 t^2}{16}
$$
by $1-\cos x\le x^2/2$ and $\int_0^\mu\xi^2\sqrt{\mu^2-\xi^2}\,d\xi=\pi\mu^4/16$. The impedance excess is convolution with the time integral of $g$. Integrating the bound once for that kernel and once more for its $L^1$ norm gives on the unit interval
$$
 F-v=(z/2)V^2v+Rv,\qquad \|R\|\le\rho=z^2/192 .
$$
In particular $E>0$ for nonzero $v$ since $\|V^2\|\le1/\sqrt{12}$ by its squared kernel integral.

Normalize $\|v\|=1$ in a nonzero mode. Write
$$
 A=V^\dagger V,\quad B=V^2+(V^2)^\dagger,\quad C=(V^2)^\dagger V^2 .
$$
The kernel of $B$ is $|u-u'|$. Thus $E$ differs from $1+(z/4)\langle v,Bv\rangle$ by at most $\rho$. For the term $\|F-v\|^2$ the error from dropping $R$ is at most $\rho(0.289z+\rho)$ since $1/\sqrt{12}<0.289$. Combining these estimates,
$$
 \left|D-dE-\left[\frac z2\langle v,(A-H)v\rangle-d\right]\right|
 \le \epsilon,\qquad
 H=\frac z4 C+\frac d2 B,\qquad
 \epsilon=d\rho+\rho(0.289z+\rho)/2 .
$$

## A cosine nearly attains the upper bound

The kernel of $A$ is $1-\max(u,u')$. It inverts $-d^2/du^2$ with zero derivative at zero and zero value at one. Hence for $k=2/\pi$ its largest eigenvalue is $\lambda=k^2$, its second is $\lambda/9$, and a unit top eigenfunction is $v_0=\sqrt2\cos(u/k)$. This also gives the integration norm above. Since $V^2v_0=\sqrt2\,k^2(1-\cos(u/k))$, direct integration gives
$$
 b=\langle v_0,Bv_0\rangle=4k^2(k-1/2),\quad
 c=\langle v_0,Cv_0\rangle=2k^4(3/2-2k),\qquad
 g_0=\langle v_0,(A-H)v_0\rangle=\lambda-zc/4-db/2.
$$
Use $\|C\|\le1/12$, $\|B\|\le1/\sqrt6<1$ from the kernel integral, so $\|H\|\le h=z/48+d/2$. Decompose $v=a v_0+w$ with $w$ orthogonal to $v_0$ and $p=\|w\|$. The off-diagonal part has size at most $2hp$. Since $g_0\ge\lambda-h$,
$$
 \langle v,(A-H)v\rangle
 \le (1-p^2)g_0+2hp+(\lambda/9+h)p^2
 \le g_0+\frac{h^2}{8\lambda/9-2h}.
$$
The denominator exceeds 0.35. Consequently the maximum possible normalized $D-dE$ is bounded below by $zg_0/2-d-\epsilon$ from the cosine and above by
$$
 \frac z2\left(g_0+\frac{h^2}{8\lambda/9-2h}\right)-d+\epsilon .
$$
Equivalently one may take the supremum throughout. The upper bound increases with $z$ since $d(zg_0)/dz=\lambda-zc/2-db/2>0.40$ and the remaining corrections increase. For each history $D-dE$ decreases with $d$ because $E>0$.

## Endpoint checks

* At $T=6.779030\times10^{-8}$ use the smallest target deficit and the highest index. The upper bound is below $-8.1\times10^{-11}$. This excludes equality in any nonzero sum, including ensemble means, for this duration and all shorter durations. Strict negativity and continuity extend the exclusion slightly past that endpoint.
* At $T=6.779040\times10^{-8}$ use the largest target deficit. The cosine at the highest index gives a lower bound above $1.5\times10^{-11}$. The index $n=2$ still gives a strictly negative difference even for the smallest deficit. The two contributions scale with the squares of their amplitudes and add by orthogonality. Adjust their ratio for exact equality, then scale both for any desired positive total energy. Equal ensemble weights among copies of each degree preserve rotational symmetry in the mean. A later endpoint allows a delayed copy of this drive.

Run **python3 -IB window.py**. The signs follow from rational inequalities. A separate floating-point check expands the exact impedance $\sqrt{1+z/s^2}$ in unit-time Laplace frequency through the sixth power of $z/s^2$ and applies each integration power to the cosine. Composite Simpson sums with 64 and 128 subintervals give the same deficits to within $10^{-13}$, about 0.000485625613 and 0.000485627046 respectively for the two durations at the highest index. This checks one test signal. The rational estimate controls all admissible waveforms in the short interval.

The kinematic threshold lies inside the [energy overshoot interval](README.md) for $\beta\ge0.80$, $r\ge0.039$ and the stated common thermal gate. Thus even when the impulse ratio first becomes attainable with independent controls, that common gate still sends too much energy. Neither conclusion is a bound on the total mismatch of a much longer pulse.
