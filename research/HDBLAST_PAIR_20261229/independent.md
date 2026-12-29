# Can a Gaussian state describe the field?

[Independent calculation](independent.py) · [Checks and bounds](independent.csv) · [Schmidt weights](schmidt.csv) · [Pulse samples](pulses.csv) · [Joint evolution](results.csv)

Even an arbitrarily squeezed, displaced and correlated Gaussian state has a minimum mismatch with this reduced field. The reason is observable in principle. In the coupled examples the field is mixed, yet an odd total number of quanta has zero probability. A Gaussian can reproduce either feature separately.

## A sharp bound from parity and one eigenvalue

Let $\rho$ be any state of finitely many canonical bosonic modes. Define $\lambda=\|\rho\|_\infty$ as its largest eigenvalue, $p$ as its total odd probability and $D(\rho,\sigma)=\|\rho-\sigma\|_1/2$. For **every** Gaussian state $\sigma$ of those modes,

$$
 D(\rho,\sigma)\ \ge\ \max\left(0,\frac{1-\lambda}{2-\lambda}-p\right).
$$

In the joint evolution, field inversion is a symmetry of the generator including the drive. The ground is even, so tracing out the pump leaves $p=0$. This statement requires support in the even sector. A state commuting with parity can still give odd outcomes. Global purity lets us read $\lambda$ from the largest **squared** Schmidt coefficient, equivalently the leading eigenvalue of the pump density matrix. The parity test concerns the field. A displaced pump need not stay even.

**Proof.** Apply the same centered Gaussian unitary to both states to put the covariance of $\sigma$ in Williamson form. This preserves trace distance, spectrum and total parity since the generator is quadratic. In that frame $\sigma$ factors into displaced thermal modes. For a mode with thermal mean number $N$ and displacement $\alpha$ write $\mu=(1+2N)^{-1}$. Its parity expectation $t$ and vacuum probability $q$ are

$$
 t=\mu e^{-2\mu|\alpha|^2},\qquad
 q=\frac{2\mu}{1+\mu}\left(\frac{t}{\mu}\right)^{1/(1+\mu)} .
$$

Indeed, average the coherent state's Poisson parity $e^{-2|z|^2}$ and zero-count probability $e^{-|z|^2}$ over the circular complex Gaussian with mean $\alpha$ and $\mathbb E|z-\alpha|^2=N$. At $N=0$ use the point mass. At fixed $0<t\le\mu$,

$$
 \partial_\mu\log q=-\frac{\log(t/\mu)}{(1+\mu)^2}\ge 0,
 \qquad q\ge\frac{2t}{1+t}.
$$

The same inequality holds for the products $q,t$ over all modes, by $2(1+xy)-(1+x)(1+y)=(1-x)(1-y)\ge0$ for $x,y\in[0,1]$.

Now $d=(1-t)/2$ is the odd probability of $\sigma$. Every event probability difference is bounded by $D$. First use the odd event to get $d\le D+p$. Then use the even event excluding this frame's joint vacuum. Its probability in $\rho$ is at least $1-p-\lambda$, and in $\sigma$ it equals $1-d-q$. Hence

$$
 D+p\ge d+q-\lambda\ge 1-\lambda-\frac{d^2}{1-d}.
$$

If $x=D+p\ge1/2$ the bound holds immediately. Otherwise use $d\le x$ to get $x/(1-x)\ge 1-\lambda$, as claimed.

**Sharpness for $p=0$.** Set $z=1-\lambda$. Take $\sigma$ thermal with probabilities $(1-z)z^k$ in one mode and vacuum in any others. Keep its vacuum and even probabilities, moving the entire odd mass to positive even levels of that mode. Distribute this mass across sufficiently many levels that no entry exceeds $\lambda$, possible since $\lambda>0$ and the tail decays. The resulting diagonal $\rho$ is even with top weight $\lambda$. The trace distance is exactly the moved mass $z/(1+z)$. Thus evenness and the top weight alone cannot guarantee more. Additional information about the field may give stronger bounds.

This excludes an exact description by a single Gaussian whenever $p=0$ and $\lambda<1$. It allows mixtures of Gaussians. For instance mixing two distinct squeezed vacua can give an even, mixed state. A prescribed classical pump history evolving a Gaussian field by a quadratic Hamiltonian stays Gaussian. Randomizing histories can evade that restriction. The theorem also allows one to quantify how much odd population would be needed to erase this particular test. It gives no scattering or relaxation rate.

## A separate calculation on two spatial grids

For one field oscillator, take $q$ as its coordinate and use $\eta$ as time. With $\omega^2=1+g^2Y^2$ the Hamiltonian is

$$
 -\frac{\partial_Y^2+\partial_q^2}{2}
 +\frac{Y^2-1}{2}+\frac{\omega^2 q^2-\omega}{2}
 +\frac{R^2F}{2}(Y-bR)^2.
$$

The script uses only $\eta,R,F$ from each selected history, with cubic interpolation and negative spline excursions of $F$ clipped at zero. This checks the quantum solution **conditional on the supplied pulse**. It does not independently evolve the wall or test the bulk initial data. Each case uses its own history.

* Use midpoint cosine grids with Neumann boundaries on $-L<Y<L$, $0<q<T$. Reflection at zero in $q$ restricts to even parity. The wave array includes the constant quadrature weight and has Euclidean norm one.
* Compute the interacting ground at zero drive by preconditioned LOBPCG. Check the residual and pump reflection symmetry. Split the kinetic energy of both coordinates from the entire potential and use a fourth-order symmetric composition. The composition coefficients and eigenvalue solver family are shared with [the primary method](state.py). The basis, preconditioner, boundaries, kinetic split and pulse interpolation differ. A separate compact-grid DOP853 run evolves the unsplit Schrödinger equation directly.
* Trace over $Y$ by matrix contraction. Compute the largest eigenvalue and purity of the field marginal. Ground and final values in the file have suffix 0 and no suffix, respectively. **Gaussian** is the lower bound evaluated at the numerical $\lambda$.
* With $m=\langle Y\rangle$ and $s=\langle Y^2\rangle$, obtain the work terms from the reconstructed moments. Integrate by parts using zero drive at both endpoints. Use eight-point Gauss quadrature on each interval of the combined moment and pulse knots.

$$
 W_r=\int RF R'(s-3Rbm+2R^2 b^2)\,d\eta,\qquad
 W_{\rm trace}=-W_r-\frac12\int R^2 F(s'-2Rbm')\,d\eta.
$$

Their sum must reproduce the final excess energy **H** computed directly from the wave function. This is a cancellation test. For source B with $g=10,b=1$, $W_r\simeq18.618720$ and $W_{\rm trace}\simeq-15.027563$ leave $H\simeq3.591158$.

## Numerical evidence at radius four

Source B, one level. The entries are estimated lower bounds on trace distance, evaluated on the main cosine grid. The two right columns compare drives that keep the spring centered ($b=0$) or displace it ($b=1$).

| Coupling $g$ | Ground | Centered | Displaced |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 0 |
| 1 | 0.001336 | 0.000745 | 0.002020 |
| 3 | 0.010168 | 0.002997 | 0.024490 |
| 6 | 0.019973 | 0.006096 | 0.057192 |
| 10 | 0.027740 | 0.014726 | 0.069274 |

A positive bound was already present in the interacting ground. The centered drive raises total energy while the bound falls. At $g=10$ its field purity rises from 0.944510 to 0.970547 and $H$ reaches 0.273906. For the displaced drive the field purity falls to 0.861775. Changes in bounds need not be changes in the optimized distance.

For two levels there are five real field oscillators. Applying the formula to the joint field using the leading rows of [schmidt.csv](schmidt.csv) for B10b1_wide and B10b0_wide gives 0.103460 in the ground and 0.196056 and 0.063085 at the respective endpoints. For instance $\lambda=0.756131788$ gives $0.243868212/1.243868212$. With the smaller B10b1_two basis this endpoint bound is 0.194908. These are applications to the primary solver's spectra. The two-coordinate computation covers one level only.

## Reproduction and checks

From this directory run **python3 -IB independent.py** with NumPy and SciPy installed. Add **--write** to regenerate the CSV. Leave assertions enabled.

* In the ten main comparisons ($256\times72$, $L=T=6$, 768 steps), the largest absolute discrepancy across ground energy, excess energy, both subtracted field shares, both purities, ground return, final pump moments and both work terms is below $1.5\times10^{-6}$. The largest eigenvalues agree within $1.6\times10^{-8}$. The work residual stays below $1.4\times10^{-9}$.
* For the displaced $g=10$ case, coarsening to $192\times64$ changes those outputs by less than $2\times10^{-7}$. Enlarging both domains by a quarter at fixed spacing changes them by less than $10^{-9}$. Halving the number of time steps changes them by less than $2\times10^{-8}$. **edge** measures the larger endpoint probability in the outer 15% of either coordinate.
* On a compact $120\times32$ grid ($L=4.5,T=3$) the split and direct integrations agree to $2\times10^{-8}$. For the direct run **steps** counts output intervals. DOP853 chooses its internal steps adaptively.

These discrepancies are numerical checks. They do not rigorously enclose discretization errors. The inequalities hold for the underlying finite set of oscillators and presume the specified symmetry. No inference to an infinite tower, thermal plasma or observed universe follows.
