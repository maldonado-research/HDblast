# Independent transport with a mixed residence distribution

[Study](../README.md) · [Fixed exposures](grid.csv) · [Shifted exposures](scan.csv) · [Retarded transport equations](../../HDBLAST_CAUSAL_STEERING_20261226/grid.md)

The second calculation evolves a grid in outgoing null time and inverse radius. It carries the launch age and energy shift of each beam through a common, evolving gravitational field. The main calculation follows source labels. The implementations differ in their evolution variables, interpolation, angular quadrature, history sampling and treatment of the steering command. Both use the same boundary model and radiation equations, so agreement cannot test these physical assumptions.

## Sampling both memories in one step

Let $s$ be the outlet age, $r$ the age when a packet entered storage, $J$ the prescribed total emitted power per area and $t>0$ the shorter storage time. Each of the two channels has half the power at the outlet and residence time $t_i$ equal to $t$ or $2t$. Use an empty initial store and a common angular profile at each injection age. Provided $J+t_iJ'$ is nonnegative, the fraction of power at $s$ injected up to age $r$ is
$$
 F_s(r)=\frac{J(r)}{J(s)}H\!\left(\frac{s-r}{t}\right),
 \qquad H(d)=\frac{e^{-d}+e^{-d/2}}{2},\quad 0\le r\le s.
$$
Indeed, differentiating in $r$ gives the sum of the two input powers $(J+t_iJ')/2$ multiplied by the release densities $e^{-(s-r)/t_i}/t_i$ and divided by $J(s)$. The endpoints are zero and one for $s>0$. A common, time-independent angular profile would pass unchanged. As a check on the role of the power history, integration by parts gives the outlet mean of any differentiable input angular moment $\Phi$ as
$$
 \Phi(s)-\int_0^s F_s(r)\Phi'(r)\,dr.
$$
Thus for fixed $s>0$ away from joins, with smooth inputs near $s$ and bounded first derivatives on the earlier interval, the small-$t$ expansion is
$$
 \Phi(s)-\tfrac32 t\Phi'(s)+\tfrac52 t^2
 \left[\Phi''(s)+\frac{J'(s)}{J(s)}\Phi'(s)\right]+O(t^3).
$$
The coefficients follow from the zeroth and first integrals of $H(d)$ on the positive half-line. The leading shift alone misses a spreading term and a term driven by the changing luminosity. This expansion is not uniform at launch and is unused by the numerical evolution.

A uniform bound instead follows from the power law in [the instantaneous source](../../HDBLAST_CAUSAL_STEERING_20261226/source.md). The nondecreasing ramp $w$ gives $J'/J=w'/w+w(16\Sigma-g)\ge -2.56$ for $s>0$. Thus $J(r)/J(s)\le e^{2.56(s-r)}$. For $0<t\le0.00016$ the mean age of the packets at release satisfies
$$
 E_s[s-r]=\int_0^s F_s(r)\,dr
 \le\frac12\left(\frac{t}{1-2.56t}+\frac{2t}{1-5.12t}\right)<0.000241 .
$$
At every outlet age through 0.8, a moment with Lipschitz constant $L$ therefore changes by at most $0.000241 L$, including the limit at launch. For the input mean cosine deficit the inherited bound $L=0.172$ gives a change below $4.146\times10^{-5}$. This local stress diagnostic gives no bound on the flux seen after propagation to the moving wall.

[delay.cpp](delay.cpp) uses a positive Gaussian quadrature for the mixture density $-H'(d)$. The moments of order $p$ are $p!(1+2^p)/2$. To construct the $m$ points, form Hankel matrices $A_{ij}=\mu_{i+j}$ and $B_{ij}=\mu_{i+j+1}$ for $0\le i,j<m$. With $A=LL^T$, diagonalize $L^{-1}BL^{-T}$. The eigenvalues give nodes and the squared first components of normalized eigenvectors give weights. The code checks all moments through $2m-1$. For each node $d_j$ solve $F_s(r_j)=H(d_j)$ by bisection. This uses one age rule for the full mixture, unlike the separate branch integrals in the source-label method.

[sample.cpp](sample.cpp) evaluates the input angle at $r_j$ and the launch lapse at $s$. Its table contains squared impact parameters before energy exchange. It uses cubic interpolation on a uniform grid of outlet ages. The angular nodes use the inherited smooth endpoint map. At launch each history of a given angular node has the same limiting angle, so the wall activates that group together. Escaping power, mass balance and propagation use the actual outlet time. The solver assumes storage preserves each angle. It does not implement phase-coherent electromagnetic filtering.

## Fixed exposures

The time and angle entries below give the null-time count and the number of angular nodes before multiplication by the history order. The last column gives subdivisions per unit age in the impact-parameter table.

| Mesh | Times | Angles | Radial | History | Table |
|---|---:|---:|---:|---:|---:|
| Coarse | 900 | 8 | 240 | 3 | 5,000 |
| Fine | 1,800 | 12 | 480 | 5 | 10,000 |

At each residence setting we normalize to its own unsteered control. The changes in the late mean flux below are percentages from the fine grid. The last two rows are transport diagnostics outside the adopted source budget.

| Shorter residence | A | B | Short A | Short B |
|---:|---:|---:|---:|---:|
| 0.00010 | +0.556733 | −3.484853 | −0.093655 | +0.029119 |
| 0.00016 | +0.556796 | −3.490865 | −0.113187 | +0.019918 |
| 0.00028 | | | | +0.001800 |
| 0.00032 | | | | −0.004155 |

The largest mesh change in fractional contrast is below $1.049\times10^{-6}$ over the two means, closing surface density, energy received, expansion work, inverse radius and stored energy. Across both meshes the maximum sampled residuals in mass, speed and energy are below $1.727\times10^{-5}$, $4.897\times10^{-9}$ and $3.480\times10^{-7}$. The largest sampled absolute logarithmic energy shift reaches $7.638\times10^{-7}$. This is a physical diagnostic. The extended histories exceed the earlier sanity threshold of $6\times10^{-7}$ for this diagnostic. Here the check is $10^{-6}$. Conservation tests are separate.

## Shifted exposures

We sum 100 consecutive integrals of length 0.01 at each of 126 start times from one unit earlier to 0.25 later than the nominal late exposure. The first subtotal through the earliest start is discarded. For both shorter residence times 0.00010 and 0.00016, the wider pair gives opposite signs at 76 sampled starts from −0.50 to +0.25. The shorter pair gives opposite signs only at the nominal late start. The intervals overlap. The counts summarize sensitivity to timing within the scan and have no probability interpretation.

Changing the stop times changes numerical step sizes. At the two original windows the maximum fractional change in the raw means was below $1.154\times10^{-6}$ on the coarse grid and $7.412\times10^{-8}$ on the fine grid. Across the scan the largest mesh discrepancy in dimensionless contrasts was below $7.780\times10^{-6}$. All sampled signs agreed and the smallest absolute contrast exceeded $5.26\times10^{-5}$.

## Replay

From this directory use Python 3.12 with assertions and g++ supporting C++17. The scripts apply checked changes to temporary copies of the [previous code](../../HDBLAST_CAUSAL_STEERING_20261226/grid.cpp), leaving tracked files untouched.

    python3 -IB retarded.py --tables
    python3 -IB scan.py --tables
    python3 -IB retarded.py
    python3 -IB scan.py

The first two commands check saved results. The next two recompile the evolution code and rerun the coarse mesh. Append **--full** to either replay command for both meshes. The checks establish empirical reproducibility and numerical agreement at the tested resolutions. They supply no certified global error bound.
